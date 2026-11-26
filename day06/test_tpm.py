"""Tests for the "business logic" in tpm.py.

Run from the repository root with:
    python -m pytest day06
"""

import os

import pytest

from tpm import compare_groups, compute_tpm, group_samples, log2_fold_change, parse_counts, read_counts


# ---------- compute_tpm ----------

def test_example_by_hand():
    # Same reads, but gene B is twice as long -> A is twice as expressed
    # rates: A = 100 / 1 = 100, B = 100 / 2 = 50, total = 150
    assert compute_tpm([100, 100], [1000, 2000]) == pytest.approx([666_666.67, 333_333.33])


def test_sum_is_one_million():
    tpm = compute_tpm([15, 300, 7, 1200], [500, 2500, 1000, 3000])
    assert sum(tpm) == pytest.approx(1_000_000)


def test_same_length_is_proportional_to_counts():
    # When all genes have the same length, TPM only depends on the counts
    assert compute_tpm([10, 30, 60], [1500, 1500, 1500]) == pytest.approx([100_000, 300_000, 600_000])


def test_sequencing_depth_does_not_matter():
    # A sample sequenced 10 times deeper must give the same TPM
    lengths = [1000, 2000, 1500]
    assert compute_tpm([10, 20, 30], lengths) == pytest.approx(compute_tpm([100, 200, 300], lengths))


def test_single_gene_gets_everything():
    assert compute_tpm([42], [1234]) == pytest.approx([1_000_000])


def test_zero_count_gives_zero_tpm():
    tpm = compute_tpm([0, 50], [1000, 1000])
    assert tpm[0] == 0
    assert tpm[1] == pytest.approx(1_000_000)


def test_all_zero_counts_raises():
    # Nothing to normalize: dividing by a total of 0 is an error
    with pytest.raises(ZeroDivisionError):
        compute_tpm([0, 0], [1000, 2000])


# ---------- parse_counts / read_counts ----------

def test_parse_counts():
    lines = [
        "gene,length,ctrl,treated",
        "A,1000,10,20",
        "B,2000,30,40",
    ]
    genes, lengths, counts = parse_counts(lines)
    assert genes == ["A", "B"]
    assert lengths == [1000, 2000]
    assert counts == {"ctrl": [10, 30], "treated": [20, 40]}


def test_parse_counts_keeps_sample_order():
    genes, lengths, counts = parse_counts(["gene,length,z,a,m", "A,1000,1,2,3"])
    assert list(counts) == ["z", "a", "m"]


def test_parse_counts_bad_number():
    with pytest.raises(ValueError):
        parse_counts(["gene,length,s1", "A,abc,10"])


def test_read_example_file():
    filename = os.path.join(os.path.dirname(__file__), "counts.csv")
    genes, lengths, counts = read_counts(filename)
    assert len(genes) == 8
    assert genes[0] == "GAPDH"
    assert lengths[0] == 1875
    assert list(counts) == ["control_1", "control_2", "treated_1", "treated_2"]
    assert counts["treated_1"][genes.index("IL6")] == 690


def test_example_file_results():
    # The same numbers the command line and the web page show
    genes, lengths, counts = read_counts(os.path.join(os.path.dirname(__file__), "counts.csv"))
    tpm = compute_tpm(counts["treated_1"], lengths)
    assert tpm[genes.index("IL6")] == pytest.approx(23341.7, abs=0.1)


# ---------- group_samples (day 6) ----------

def test_group_samples():
    groups = group_samples(["control_1", "control_2", "treated_1", "treated_2"])
    assert groups == {"control": ["control_1", "control_2"], "treated": ["treated_1", "treated_2"]}


def test_group_samples_uses_last_underscore():
    assert group_samples(["heat_shock_1", "heat_shock_2"]) == {"heat_shock": ["heat_shock_1", "heat_shock_2"]}


def test_group_samples_without_underscore():
    assert group_samples(["A", "B"]) == {"A": ["A"], "B": ["B"]}


# ---------- log2_fold_change (day 6) ----------

def test_fold_change_twice_as_high():
    # means: 9 and 19 -> (19 + 1) / (9 + 1) = 2 -> log2 = 1
    assert log2_fold_change([8, 10], [18, 20]) == pytest.approx(1)


def test_fold_change_half():
    assert log2_fold_change([19], [9]) == pytest.approx(-1)


def test_fold_change_no_change():
    assert log2_fold_change([5, 7], [6, 6]) == 0


def test_fold_change_zero_does_not_crash():
    # thanks to the pseudocount: (3 + 1) / (0 + 1) = 4 -> log2 = 2
    assert log2_fold_change([0, 0], [3, 3]) == pytest.approx(2)


# ---------- compare_groups (day 6) ----------

def test_compare_groups_up_down_and_sorting():
    genes = ["A", "B", "C"]
    tpm = {"c_1": [9, 99, 19], "t_1": [39, 100, 4]}
    results = compare_groups(genes, tpm, ["c_1"], ["t_1"])
    assert [r["gene"] for r in results] == ["A", "B", "C"]  # sorted from most up to most down
    assert [r["change"] for r in results] == ["up", "-", "down"]
    assert results[0]["log2fc"] == pytest.approx(2)    # (39+1)/(9+1) = 4
    assert results[2]["log2fc"] == pytest.approx(-2)   # (4+1)/(19+1) = 1/4
    assert results[0]["mean_reference"] == 9
    assert results[0]["mean_compare"] == 39


def test_compare_groups_threshold():
    tpm = {"c_1": [9], "t_1": [14]}  # (14+1)/(9+1) = 1.5 -> log2 = 0.58
    assert compare_groups(["A"], tpm, ["c_1"], ["t_1"])[0]["change"] == "-"
    assert compare_groups(["A"], tpm, ["c_1"], ["t_1"], threshold=0.5)[0]["change"] == "up"


def test_compare_groups_example_file():
    genes, lengths, counts = read_counts(os.path.join(os.path.dirname(__file__), "counts.csv"))
    tpm = {sample: compute_tpm(values, lengths) for sample, values in counts.items()}
    results = compare_groups(genes, tpm, ["control_1", "control_2"], ["treated_1", "treated_2"])
    change = {r["gene"]: r["change"] for r in results}
    assert change["IL6"] == "up"
    assert change["MYC"] == "down"
    assert change["GAPDH"] == "-"
    assert results[0]["gene"] == "IL6"
