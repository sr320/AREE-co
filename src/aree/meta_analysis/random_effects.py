import math
from functools import lru_cache
from pathlib import Path

import pandas as pd

from aree.groups import column_groups, dependence_groups, is_missing
from aree.io import read_evidence
from aree.paths import root_path


RESULT_COLUMNS = [
    "n_effects",
    "n_studies",
    "n_independent_groups",
    "pooled_effect",
    "pooled_standard_error",
    "pooled_ci_low",
    "pooled_ci_high",
    "p_value",
    "inference_test",
    "inference_df",
    "replication_p_value",
    "q",
    "i2_percent",
    "tau2",
    "direction_consistency",
    "study_ids",
    "pooling_status",
    "n_effects_excluded",
    "excluded_study_ids",
]
VALID_METHODS = ("dl", "reml")


def _two_sided_p(z):
    # erfc keeps precision for large |z| (1 - cdf underflows to 0). Rounding to 12 significant
    # digits absorbs last-ulp differences between platform libm implementations, so written
    # outputs are identical on macOS and Linux.
    return float("{:.12g}".format(math.erfc(abs(z) / math.sqrt(2.0))))


def _beta_continued_fraction(a, b, x):
    """Continued fraction for the incomplete beta function (modified Lentz)."""
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 1000):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) > tiny else tiny)
        c = 1.0 + aa / c
        c = c if abs(c) > tiny else tiny
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) > tiny else tiny)
        c = 1.0 + aa / c
        c = c if abs(c) > tiny else tiny
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    return h


def _regularized_incomplete_beta(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    log_front = (math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                 + a * math.log(x) + b * math.log1p(-x))
    if x < (a + 1.0) / (a + b + 2.0):
        return math.exp(log_front) * _beta_continued_fraction(a, b, x) / a
    return 1.0 - math.exp(log_front) * _beta_continued_fraction(b, a, 1.0 - x) / b


def _t_sf_two_sided(t, df):
    """Unrounded two-sided tail probability of Student's t: I_{df/(df+t^2)}(df/2, 1/2)."""
    return _regularized_incomplete_beta(df / 2.0, 0.5, df / (df + t * t))


def _two_sided_t_p(t, df):
    return float("{:.12g}".format(_t_sf_two_sided(t, df)))


@lru_cache(maxsize=None)
def _t_critical(df, alpha=0.05):
    """Two-sided critical value of Student's t by bisection (12.706 for 1 df, 4.303 for 2)."""
    lo, hi = 0.0, 1e7
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _t_sf_two_sided(mid, df) > alpha:
            lo = mid
        else:
            hi = mid
    return float("{:.10g}".format(0.5 * (lo + hi)))


Z_CRITICAL = 1.959963984540054
VALID_TESTS = ("knha", "z")


def _replication_p(group_y, group_v):
    """Max-p conjunction test: the largest two-sided normal p-value among the independent groups.

    It is a valid p-value for the null that at least one group has no effect, so a small value
    means every independent group shows the association on its own. Direction is checked
    separately (``direction_consistency``).
    """
    return max(_two_sided_p(y / math.sqrt(v)) for y, v in zip(group_y, group_v))


EXPLORATORY_FLAG = "exploratory_tank_clustering_unmodeled"


def inference_eligible(evidence):
    if "quality_flags" not in evidence:
        return pd.Series(True, index=evidence.index)
    return ~evidence["quality_flags"].fillna("").str.split(";").map(
        lambda flags: EXPLORATORY_FLAG in flags
    ).astype(bool)


def poolable(evidence):
    """Effects with usable uncertainty and eligible study-level inference."""
    return (evidence["effect_size"].notna() & evidence["standard_error"].notna()
            & (evidence["standard_error"] > 0) & inference_eligible(evidence))


def _validate_pooling_options(method, shared_control_rho):
    if method not in VALID_METHODS:
        raise ValueError("Unsupported meta-analysis method {!r}; expected one of {}".format(method, VALID_METHODS))
    if shared_control_rho is not None:
        rho = float(shared_control_rho)
        if not (0.0 <= rho < 1.0) or math.isnan(rho):
            raise ValueError("shared_control_rho must be in [0.0, 1.0), got {!r}".format(shared_control_rho))
        return rho
    return None


def _solve_linear_system(matrix, rhs):
    """Solve ``matrix @ x = rhs`` for a small SPD covariance block via Gaussian elimination."""
    n = len(rhs)
    aug = [list(map(float, matrix[i])) + [float(rhs[i])] for i in range(n)]
    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(aug[r][col]))
        if abs(aug[pivot][col]) <= 0.0:
            raise ValueError("Singular sampling covariance matrix")
        aug[col], aug[pivot] = aug[pivot], aug[col]
        diag = aug[col][col]
        for row in range(col + 1, n):
            factor = aug[row][col] / diag
            if factor != 0.0:
                for k in range(col, n + 1):
                    aug[row][k] -= factor * aug[col][k]
    sol = [0.0] * n
    for i in range(n - 1, -1, -1):
        rem = aug[i][n] - sum(aug[i][j] * sol[j] for j in range(i + 1, n))
        sol[i] = rem / aug[i][i]
    return sol


def _gls_weights(standard_errors, rho, nonnegative=True):
    """GLS weights ``V^-1 1`` for contrasts that share controls: ``(retained indices, weights)``.

    ``V_aa = SE_a^2`` and ``V_ab = rho * SE_a * SE_b``. Unconstrained GLS gives a contrast a
    negative weight when its standard error exceeds another's by more than ``1 / rho``, which puts
    the group summary outside the range of its own contrasts and can reverse its sign. ``rho`` is
    assumed, not estimated, so that extrapolation is not trusted: with ``nonnegative`` the contrast
    with the most negative weight is dropped and the rest refitted until no weight is negative.
    """
    retained = list(range(len(standard_errors)))
    while True:
        ses = [standard_errors[i] for i in retained]
        r = len(ses)
        if r == 1:
            return retained, [1.0 / (ses[0] * ses[0])]
        cov = [[(ses[i] * ses[i]) if i == j else (rho * ses[i] * ses[j]) for j in range(r)] for i in range(r)]
        weights = _solve_linear_system(cov, [1.0] * r)
        lowest = min(range(r), key=weights.__getitem__)
        if not nonnegative or weights[lowest] >= 0:
            return retained, weights
        del retained[lowest]


def _collapse_dependent_groups(effects, standard_errors, groups, rho, nonnegative=True):
    """Reduce each dependence group to its GLS summary ``(y_bar_g, v_tilde_g)``.

    Under ``Sigma(tau^2) = V + tau^2 Z Z^T``, GLS and REML over all ``k`` contrasts are
    mathematically equivalent to univariate random-effects synthesis over these ``m`` independent
    group summaries. Each summary is the GLS estimate over the contrasts ``_gls_weights`` retains,
    with that estimate's variance; ``group_sizes`` counts every contrast, retained or not.
    """
    grouped = {}
    for effect, se, group in zip(effects, standard_errors, groups):
        grouped.setdefault(group, []).append((effect, se))
    summary_y, summary_v, group_sizes = [], [], []
    for group in sorted(grouped):
        items = grouped[group]
        group_sizes.append(len(items))
        retained, weights = _gls_weights([se for _, se in items], rho, nonnegative)
        if len(retained) == 1:
            effect, se = items[retained[0]]
            summary_y.append(effect)
            summary_v.append(se * se)
        else:
            ses = [items[i][1] for i in retained]
            r = len(ses)
            cov = [[(ses[i] * ses[i]) if i == j else (rho * ses[i] * ses[j]) for j in range(r)] for i in range(r)]
            precision = sum(weights)
            summary_y.append(sum(_solve_linear_system(cov, [items[i][0] for i in retained])) / precision)
            summary_v.append(1.0 / precision)
    return summary_y, summary_v, group_sizes


def _reml_loglik(yi, vi, tau2):
    wi = [1.0 / (v + tau2) for v in vi]
    s0 = sum(wi)
    mu = sum(w * y for w, y in zip(wi, yi)) / s0
    rss = sum(w * (y - mu) * (y - mu) for w, y in zip(wi, yi))
    logdet = sum(math.log(v + tau2) for v in vi) + math.log(s0)
    return -0.5 * (logdet + rss)


def _reml_tau2(yi, vi, tau2_init):
    """Exact REML heterogeneity variance via safeguarded Fisher scoring."""
    tau2 = max(0.0, float(tau2_init))
    ll_cur = _reml_loglik(yi, vi, tau2)
    for _ in range(200):
        wi = [1.0 / (v + tau2) for v in vi]
        s0 = sum(wi)
        mu = sum(w * y for w, y in zip(wi, yi)) / s0
        w2 = [w * w for w in wi]
        sum_w2 = sum(w2)
        sum_w3 = sum(w * w2_i for w, w2_i in zip(wi, w2))
        tr_p = s0 - sum_w2 / s0
        tr_p2 = sum_w2 - 2.0 * sum_w3 / s0 + (sum_w2 * sum_w2) / (s0 * s0)
        yp2y = sum(w2_i * (y - mu) * (y - mu) for w2_i, y in zip(w2, yi))
        score = 0.5 * (yp2y - tr_p)
        info = 0.5 * tr_p2
        if tau2 == 0.0 and score <= 0.0:
            break
        if info <= 0.0:
            break
        step = score / info
        if abs(step) <= 1e-12 * (1.0 + tau2):
            break
        alpha = 1.0
        accepted = False
        while alpha > 1e-6:
            cand = max(0.0, tau2 + alpha * step)
            ll_cand = _reml_loglik(yi, vi, cand)
            if ll_cand >= ll_cur - 1e-14:
                tau2 = cand
                ll_cur = ll_cand
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            break
    if _reml_loglik(yi, vi, 0.0) > ll_cur:
        return 0.0
    return tau2


def _pool(effects, standard_errors, study_ids, eligible=None, replication_groups=None, method="dl",
          shared_control_rho=None, test="knha"):
    """Random-effects pooling (DL or REML), with optional shared-control covariance modeling.

    With ``test="knha"`` (default) the pooled effect is tested against Student's t on ``m - 1``
    degrees of freedom with the Knapp-Hartung standard error, never smaller than the model-based
    one (the "ad hoc" modification, ``metafor`` ``test="adhoc"``). A normal test treats the
    heterogeneity variance as known, which is anti-conservative with the two or three independent
    groups real strata have. ``test="z"`` keeps the normal test for comparison.

    When ``shared_control_rho`` is ``None`` and multiple usable effects share a dependence group,
    pooling fails closed with ``dependent_effects_require_covariance``. When ``shared_control_rho``
    is provided in ``[0, 1)``, contrasts sharing a dependence group are collapsed via exact
    block-covariance GLS before random-effects synthesis across independent groups.
    """
    rho = _validate_pooling_options(method, shared_control_rho)
    if test not in VALID_TESTS:
        raise ValueError("Unsupported test {!r}; expected one of {}".format(test, VALID_TESTS))
    usable = [
        not is_missing(effect) and not is_missing(se) and se > 0
        for effect, se in zip(effects, standard_errors)
    ]
    if eligible is not None:
        usable = [ok and bool(allowed) for ok, allowed in zip(usable, eligible)]
    if replication_groups is not None:
        included_groups = [group for group, ok in zip(replication_groups, usable) if ok]
        if rho is None and len(set(included_groups)) < len(included_groups):
            # Shared samples require covariances that the evidence table does not supply.
            # Retain the whole context for review rather than choose an arbitrary contrast.
            result = {column: float("nan") for column in RESULT_COLUMNS}
            result.update(n_effects=0, n_studies=0, n_independent_groups=0, study_ids="",
                          pooling_status="dependent_effects_require_covariance",
                          n_effects_excluded=len(effects), excluded_study_ids=";".join(sorted(set(study_ids))))
            return result
    excluded = sorted({study for study, ok in zip(study_ids, usable) if not ok})
    exclusion = {
        "n_effects_excluded": usable.count(False),
        "excluded_study_ids": ";".join(excluded),
    }
    yi = [float(effect) for effect, ok in zip(effects, usable) if ok]
    sei = [float(se) for se, ok in zip(standard_errors, usable) if ok]
    # x * x, not x ** 2: pow() is not exactly rounded on every platform, multiplication is.
    vi = [se * se for se in sei]
    studies = sorted({study for study, ok in zip(study_ids, usable) if ok})
    k = len(yi)
    if k == 0:
        # Keep the group visible: silently dropping it hides studies that lack standard errors.
        result = {column: float("nan") for column in RESULT_COLUMNS}
        status = "no_inference_eligible_effects" if eligible is not None and not all(eligible) else "no_standard_errors"
        result.update(n_effects=0, n_studies=0, n_independent_groups=0, study_ids="", pooling_status=status, **exclusion)
        return result

    if replication_groups is not None and rho is not None:
        usable_groups = [group for group, ok in zip(replication_groups, usable) if ok]
        group_y, group_v, group_sizes = _collapse_dependent_groups(yi, sei, usable_groups, rho)
    else:
        usable_groups = studies if replication_groups is None else [
            group for group, ok in zip(replication_groups, usable) if ok
        ]
        group_y, group_v, group_sizes = yi, vi, [1] * k

    m = len(group_y)
    has_shared_group = any(size > 1 for size in group_sizes)
    if m == 1:
        pooled = group_y[0]
        se = math.sqrt(group_v[0])
        z = pooled / se if se > 0 else 0.0
        # One independent group: its own sampling error is all there is, so the test is normal
        # and nothing is replicated.
        single = {
            "pooled_effect": pooled,
            "pooled_standard_error": se,
            "pooled_ci_low": pooled - Z_CRITICAL * se,
            "pooled_ci_high": pooled + Z_CRITICAL * se,
            "p_value": _two_sided_p(z),
            "inference_test": "z",
            "inference_df": float("nan"),
            "replication_p_value": float("nan"),
        }
        if has_shared_group:
            # Correlated contrasts within a single replication group cannot establish
            # between-study heterogeneity or independent directional replication.
            return {
                "n_effects": k,
                "n_studies": len(studies),
                "n_independent_groups": 1,
                **single,
                "q": float("nan"),
                "i2_percent": float("nan"),
                "tau2": float("nan"),
                "direction_consistency": float("nan"),
                "study_ids": ";".join(studies),
                "pooling_status": "single_independent_group",
                **exclusion,
            }
        return {
            "n_effects": 1,
            "n_studies": len(studies),
            "n_independent_groups": 1,
            **single,
            "q": 0.0,
            "i2_percent": 0.0,
            "tau2": 0.0,
            "direction_consistency": 1.0,
            "study_ids": ";".join(studies),
            "pooling_status": "single_effect",
            **exclusion,
        }

    wi = [1.0 / v for v in group_v]
    sum_w = sum(wi)
    fixed = sum(w * y for w, y in zip(wi, group_y)) / sum_w
    q = sum(w * (y - fixed) * (y - fixed) for w, y in zip(wi, group_y))
    c = sum_w - sum(w * w for w in wi) / sum_w
    tau2_dl = max(0.0, (q - (m - 1)) / c) if c > 0 else 0.0
    if method == "reml":
        tau2 = _reml_tau2(group_y, group_v, tau2_dl)
        v_typ = (m - 1) / c if c > 0 else 0.0
        i2 = (tau2 / (tau2 + v_typ)) * 100.0 if tau2 > 0 and v_typ > 0 else 0.0
    else:
        tau2 = tau2_dl
        i2 = max(0.0, (q - (m - 1)) / q) * 100.0 if q > 0 else 0.0
    rei = [1.0 / (v + tau2) for v in group_v]
    sum_re = sum(rei)
    pooled = sum(r * y for r, y in zip(rei, group_y)) / sum_re
    se = math.sqrt(1.0 / sum_re)
    if test == "knha":
        # Knapp-Hartung: scale the variance by the weighted residual mean square, floored at 1 so
        # groups that happen to agree closely cannot make the interval narrower than the model's.
        df = m - 1
        residual_ms = sum(r * (y - pooled) * (y - pooled) for r, y in zip(rei, group_y)) / df
        se = se * math.sqrt(max(1.0, residual_ms))
        critical = _t_critical(df)
        p_value = _two_sided_t_p(pooled / se, df) if se > 0 else 1.0
    else:
        df = float("nan")
        critical = Z_CRITICAL
        p_value = _two_sided_p(pooled / se if se > 0 else 0.0)
    return {
        "n_effects": k,
        "n_studies": len(studies),
        "n_independent_groups": m,
        "pooled_effect": pooled,
        "pooled_standard_error": se,
        "pooled_ci_low": pooled - critical * se,
        "pooled_ci_high": pooled + critical * se,
        "p_value": p_value,
        "inference_test": test,
        "inference_df": df,
        "replication_p_value": _replication_p(group_y, group_v),
        "q": q,
        "i2_percent": i2,
        "tau2": tau2,
        "direction_consistency": max(sum(y > 0 for y in group_y), sum(y < 0 for y in group_y)) / m,
        "study_ids": ";".join(studies),
        "pooling_status": "pooled_covariance_adjusted" if has_shared_group else "pooled",
        **exclusion,
    }


def random_effects(group, method="dl", shared_control_rho=None, test="knha"):
    """Random-effects pooling of one group, reporting any effects that could not be pooled."""
    return _pool(
        group["effect_size"].to_numpy(), group["standard_error"].to_numpy(), group["study_id"].to_numpy(),
        inference_eligible(group).to_numpy(),
        dependence_groups(group),
        method=method,
        shared_control_rho=shared_control_rho,
        test=test,
    )


GROUP_COLUMNS = ["feature_id_standardized", "feature_type", "effect_size_type", "phenotype", "stressor"]


def meta_analysis_table(evidence, method="dl", shared_control_rho=None):
    """Pool effects per feature and context; only effects on the same scale (effect_size_type) are pooled."""
    _validate_pooling_options(method, shared_control_rho)
    rows = []
    evidence = evidence.assign(_inference_eligible=inference_eligible(evidence),
                               _replication_group=dependence_groups(evidence))
    groups = column_groups(evidence, GROUP_COLUMNS, ["effect_size", "standard_error", "study_id", "_inference_eligible", "_replication_group"])
    for keys, columns in groups:
        row = dict(zip(GROUP_COLUMNS, keys))
        row.update(_pool(
            columns["effect_size"], columns["standard_error"], columns["study_id"],
            columns["_inference_eligible"], columns["_replication_group"],
            method=method, shared_control_rho=shared_control_rho,
        ))
        rows.append(row)
    return pd.DataFrame(rows, columns=GROUP_COLUMNS + RESULT_COLUMNS)


def run_meta_analysis(
    phenotype=None, feature_type=None, evidence_path=None, output_path=None,
    method="dl", shared_control_rho=None,
):
    evidence_path = evidence_path or root_path("data", "demo", "harmonized_evidence.tsv")
    evidence = read_evidence(evidence_path)
    if phenotype:
        evidence = evidence[evidence["phenotype"] == phenotype]
    if feature_type:
        evidence = evidence[evidence["feature_type"] == feature_type]
    output_path = Path(output_path) if output_path else root_path("data", "demo", "meta_analysis.tsv")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    meta_analysis_table(evidence, method=method, shared_control_rho=shared_control_rho).to_csv(output_path, sep="\t", index=False)
    return output_path
