import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_heat_shock_secondary import all_relabelings, exact_permutation  # noqa: E402


def test_all_relabelings_cover_every_split_once_with_the_truth_first():
    truth = [False] * 5 + [True] * 5
    labels = all_relabelings(truth)
    assert labels.shape == (252, 10)
    assert labels[0].tolist() == truth
    assert (labels.sum(1) == 5).all() and len({tuple(row) for row in labels}) == 252


def test_exact_permutation_finds_a_planted_signal_and_reaches_the_smallest_p():
    rng = np.random.default_rng(1)
    genes = ["g{}".format(i) for i in range(400)]
    signal = pd.Series(rng.normal(size=400), index=genes)
    noise = rng.normal(0, 0.3, size=(400, 10))
    logs = 8 + noise + np.outer(signal, [0] * 5 + [1] * 5)
    counts = pd.DataFrame(2 ** logs - 1, index=genes, columns=list("abcdefghij"))
    result = exact_permutation(counts, signal, [False] * 5 + [True] * 5)
    assert result["permutation_spearman"] > 0.8
    # The mirror-image labeling is always as extreme, so 2/252 is the smallest possible p.
    assert result["permutation_p"] == pytest.approx(2 / 252)
