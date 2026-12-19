"""Tests for validate-processed and Nextflow multi-assay workflows (methylation, proteomics, metabolomics)."""

import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from aree.raw.assay_evidence import validate_processed_table

ROOT = Path(__file__).resolve().parents[1]
NEXTFLOW = os.environ.get("AREE_NEXTFLOW", "nextflow")


def _works(command):
    try:
        return subprocess.run(command, capture_output=True, timeout=300).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


REQUIRED = os.environ.get("AREE_REQUIRE_PIPELINE") == "1"


def _requires(available, reason):
    if REQUIRED and not available:
        pytest.fail("AREE_REQUIRE_PIPELINE=1 but " + reason, pytrace=False)
    return pytest.mark.skipif(not available, reason=reason)


needs_nextflow = _requires(_works([NEXTFLOW, "-version"]), "usable Nextflow not found")
needs_limma = _requires(
    _works(["Rscript", "-e", "stopifnot(requireNamespace('limma', quietly=TRUE))"]),
    "R with limma is required for multi-assay differential runs",
)


def test_validate_processed_rejects_invalid_rows(tmp_path):
    bad = tmp_path / "bad.tsv"
    bad.write_text(
        "sample_comparison\tfeature_id_original\tfeature_type\tmolecular_direction\t"
        "effect_size\teffect_size_type\tstandard_error\tp_value\tadjusted_p_value\tanalysis_method\n"
        "heat_vs_ctrl\tCPG_1\tcpg_site\tsideways\t1.2\tm_value_diff\t0.2\t0.01\t0.04\tlimma\n"
    )
    with pytest.raises(ValueError, match="invalid molecular_direction"):
        validate_processed_table(bad)


@needs_nextflow
@needs_limma
def test_methylation_workflow_end_to_end(tmp_path):
    data_dir = tmp_path / "data"
    subprocess.run(
        [sys.executable, str(ROOT / "workflows/methylation/tests/make_test_data.py"), "--output", str(data_dir)],
        check=True,
    )
    res = subprocess.run(
        [
            NEXTFLOW, "-q", "run", str(ROOT / "workflows/methylation/main.nf"), "-profile", "test",
            "--study_id", "SYNTH_METH",
            "--coverage_table", str(data_dir / "methylation_coverage.tsv"),
            "--design", str(data_dir / "design.csv"),
            "--test_level", "heat",
            "--reference_release", "synthetic_test_release",
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=600,
    )
    assert res.returncode == 0, res.stdout + res.stderr
    ev_dir = tmp_path / "results/methylation/SYNTH_METH/evidence"
    proc = pd.read_csv(ev_dir / "SYNTH_METH_methylation.tsv", sep="\t")
    assert set(proc["molecular_direction"]).issubset({"hypermethylated", "hypomethylated", "unknown"})
    sig = proc[proc["adjusted_p_value"] < 0.05]
    assert len(sig) >= 30
    report = json.loads((ev_dir / "validation_report.json").read_text())
    assert report["status"] == "valid"


@needs_nextflow
@needs_limma
def test_proteomics_workflow_end_to_end(tmp_path):
    data_dir = tmp_path / "data"
    subprocess.run(
        [sys.executable, str(ROOT / "workflows/proteomics/tests/make_test_data.py"), "--output", str(data_dir)],
        check=True,
    )
    res = subprocess.run(
        [
            NEXTFLOW, "-q", "run", str(ROOT / "workflows/proteomics/main.nf"), "-profile", "test",
            "--study_id", "SYNTH_PROT",
            "--abundance_table", str(data_dir / "proteomics_abundance.tsv"),
            "--design", str(data_dir / "design.csv"),
            "--test_level", "heat",
            "--reference_release", "synthetic_test_release",
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=600,
    )
    assert res.returncode == 0, res.stdout + res.stderr
    ev_dir = tmp_path / "results/proteomics/SYNTH_PROT/evidence"
    proc = pd.read_csv(ev_dir / "SYNTH_PROT_proteomics.tsv", sep="\t")
    assert set(proc["feature_type"]) == {"protein"}
    assert set(proc["molecular_direction"]).issubset({"higher", "lower", "unknown"})
    assert (proc["adjusted_p_value"] < 0.05).sum() >= 25
    assert json.loads((ev_dir / "validation_report.json").read_text())["status"] == "valid"


@needs_nextflow
@needs_limma
def test_metabolomics_workflow_end_to_end(tmp_path):
    data_dir = tmp_path / "data"
    subprocess.run(
        [sys.executable, str(ROOT / "workflows/metabolomics/tests/make_test_data.py"), "--output", str(data_dir)],
        check=True,
    )
    res = subprocess.run(
        [
            NEXTFLOW, "-q", "run", str(ROOT / "workflows/metabolomics/main.nf"), "-profile", "test",
            "--study_id", "SYNTH_METAB",
            "--abundance_table", str(data_dir / "metabolomics_abundance.tsv"),
            "--design", str(data_dir / "design.csv"),
            "--test_level", "heat",
            "--reference_release", "synthetic_test_release",
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=600,
    )
    assert res.returncode == 0, res.stdout + res.stderr
    ev_dir = tmp_path / "results/metabolomics/SYNTH_METAB/evidence"
    proc = pd.read_csv(ev_dir / "SYNTH_METAB_metabolomics.tsv", sep="\t")
    assert set(proc["feature_type"]) == {"metabolite"}
    assert (proc["adjusted_p_value"] < 0.05).sum() >= 16
    assert json.loads((ev_dir / "validation_report.json").read_text())["status"] == "valid"


@needs_limma
def test_methylation_fit_treats_uncovered_samples_as_missing(tmp_path):
    samples = [(f"{cond}_{rep}", cond) for cond in ("control", "heat") for rep in "ABCD"]
    (tmp_path / "design.csv").write_text(
        "sample,condition\n" + "".join(f"{name},{cond}\n" for name, cond in samples)
    )

    def site(feature_id, counts):
        return [feature_id] + [str(value) for name, _ in samples for value in counts(name)]

    rows = []
    for idx in range(24):
        # Filler sites: evenly methylated, fully covered, no condition effect.
        rows.append(site(f"FILL:{idx}", lambda name, idx=idx: (
            18 + (idx + len(name) + ord(name[-1])) % 5, 20 + (idx * 3 + ord(name[-1])) % 4)))
    # Heavily methylated in every covered sample; two heat samples have no reads.
    rows.append(site("GAP:1", lambda name: (0, 0) if name in ("heat_C", "heat_D")
                     else (38 + ord(name[-1]) % 2, 2)))
    # Only one control sample reaches the coverage threshold.
    rows.append(site("THIN:1", lambda name: (30, 10) if name == "control_A" or name.startswith("heat")
                     else (1, 1)))
    header = ["feature_id"] + [f"{name}_{suffix}" for name, _ in samples for suffix in ("M", "U")]
    (tmp_path / "coverage.tsv").write_text(
        "\n".join("\t".join(row) for row in [header] + rows) + "\n"
    )

    res = subprocess.run(
        ["Rscript", str(ROOT / "workflows/methylation/scripts/run_methylation_limma.R"),
         str(tmp_path / "coverage.tsv"), str(tmp_path / "design.csv"), str(tmp_path / "dm"),
         "--test=heat"],
        capture_output=True, text=True, timeout=300,
    )
    assert res.returncode == 0, res.stdout + res.stderr
    out = pd.read_csv(tmp_path / "dm/heat_vs_control_differential_methylation.tsv", sep="\t")
    out = out.set_index("feature_id")

    # Scored as 50% methylated, the two empty heat samples would make this site
    # look strongly hypomethylated (delta beta near -0.2).
    gap = out.loc["GAP:1"]
    assert (gap["n_reference"], gap["n_test"]) == (4, 2)
    assert abs(gap["delta_beta"]) < 0.02
    assert abs(gap["effect_size"]) < 0.5
    assert gap["p_value"] > 0.05
    # One covered control sample is not a group to compare against.
    assert "THIN:1" not in out.index
    assert len(out) == 25


def _run_proteomics_fit(tmp_path, values, *extra):
    return _run_abundance_fit(
        tmp_path, "workflows/proteomics/scripts/run_proteomics_limma.R",
        "heat_vs_control_differential_proteins.tsv", values, *extra)


def _run_abundance_fit(tmp_path, script, result_name, values, *extra):
    """Fit 8 samples (4 control, 4 heat); values(feature, sample_index) gives each abundance."""
    samples = [(f"{cond}_{rep}", cond) for cond in ("control", "heat") for rep in "ABCD"]
    (tmp_path / "design.csv").write_text(
        "sample,condition\n" + "".join(f"{name},{cond}\n" for name, cond in samples)
    )
    features = [f"FILL:{idx}" for idx in range(24)] + ["GAP:1", "THIN:1"]
    lines = ["\t".join(["feature_id"] + [name for name, _ in samples])]
    for feature in features:
        lines.append("\t".join([feature] + [str(values(feature, i)) for i in range(len(samples))]))
    (tmp_path / "abundance.tsv").write_text("\n".join(lines) + "\n")
    res = subprocess.run(
        ["Rscript", str(ROOT / script),
         str(tmp_path / "abundance.tsv"), str(tmp_path / "design.csv"), str(tmp_path / "dp"),
         "--test=heat", *extra],
        capture_output=True, text=True, timeout=300,
    )
    assert res.returncode == 0, res.stdout + res.stderr
    out = pd.read_csv(tmp_path / "dp" / result_name, sep="\t")
    return out.set_index("feature_id")


@needs_limma
def test_proteomics_fit_treats_undetected_proteins_as_missing(tmp_path):
    def values(feature, i):
        if feature == "GAP:1":
            # Same abundance wherever detected; undetected in two heat samples.
            return 0 if i in (6, 7) else 5000 + 40 * (i % 3)
        if feature == "THIN:1":
            # Detected in only one control sample.
            return 0 if i in (1, 2, 3) else 5000
        return 4000 + 150 * ((int(feature.split(":")[1]) * 7 + i * 3) % 9)

    out = _run_proteomics_fit(tmp_path, values)
    # Fitted as real zeros, the two undetected heat samples would give a log2
    # fold change near -6.
    gap = out.loc["GAP:1"]
    assert (gap["n_reference"], gap["n_test"]) == (4, 2)
    assert abs(gap["effect_size"]) < 0.2
    assert gap["p_value"] > 0.05
    assert "THIN:1" not in out.index
    assert len(out) == 25


@needs_limma
def test_proteomics_fit_keeps_negative_log2_abundances(tmp_path):
    def values(feature, i):
        base = {"GAP:1": -2.0, "THIN:1": -3.0}.get(feature, 0.4)
        return round(base + 0.05 * ((len(feature) * 5 + i * 3) % 7), 3)

    out = _run_proteomics_fit(tmp_path, values, "--log2-transformed=yes")
    # Negative log2 values are measurements, not missing data.
    assert {"GAP:1", "THIN:1"} <= set(out.index)
    assert len(out) == 26
    assert (out["n_reference"] == 4).all() and (out["n_test"] == 4).all()


@needs_limma
def test_metabolomics_fit_treats_undetected_metabolites_as_missing(tmp_path):
    def values(feature, i):
        if feature == "GAP:1":
            return 0 if i in (6, 7) else 5000 + 40 * (i % 3)
        if feature == "THIN:1":
            return 0 if i in (1, 2, 3) else 5000
        return 4000 + 150 * ((int(feature.split(":")[1]) * 7 + i * 3) % 9)

    out = _run_abundance_fit(
        tmp_path, "workflows/metabolomics/scripts/run_metabolomics_diff.R",
        "heat_vs_control_differential_metabolites.tsv", values)
    gap = out.loc["GAP:1"]
    assert (gap["n_reference"], gap["n_test"]) == (4, 2)
    assert abs(gap["effect_size"]) < 0.2
    assert gap["p_value"] > 0.05
    assert "THIN:1" not in out.index
    assert len(out) == 25


@needs_nextflow
@pytest.mark.parametrize("workflow", ["methylation", "proteomics", "metabolomics"])
def test_assay_workflows_require_a_reference_release(workflow, tmp_path):
    res = subprocess.run(
        [NEXTFLOW, "-q", "run", str(ROOT / "workflows" / workflow / "main.nf"), "-profile", "test",
         "--study_id", "SYNTH", "--test_level", "heat"],
        cwd=tmp_path, capture_output=True, text=True, timeout=600,
    )
    assert res.returncode != 0
    assert "--reference_release" in res.stdout + res.stderr
