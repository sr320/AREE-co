# R `metafor` Cross-Check Report

Verified Python `aree.meta_analysis.random_effects` (DL, REML, block-covariance shared-control GLS, and Knapp-Hartung t-based inference) against R `metafor` (`rma.uni(test = "adhoc")` and `rma.mv`).

- Cases tested: 154 (14 synthetic edge/covariance cases + 140 real-study gene groups from `data/harmonized/`).
- Max absolute difference in `pooled_effect`: `9.846e-11`
- Max absolute difference in `pooled_standard_error` (Knapp-Hartung): `1.566e-10`
- Max absolute difference in 95% interval bounds: `3.029e-09`
- Max absolute difference in `tau2`: `1.163e-10`
- Max absolute difference in `q`: `5.684e-14`
- Max absolute difference in `i2_percent`: `1.030e-07`
- Max relative difference in `p_value` (t on independent groups - 1 df): `1.258e-09`
- Max absolute difference vs `metafor::rma.mv(yi, V, random = ~ 1 | group, method = 'REML')`: `6.736e-07`
- Cases where the engine dropped a negative-weight shared-control contrast (R was given the retained contrasts): 2

All checks passed within tolerance.
