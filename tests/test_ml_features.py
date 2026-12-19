from src.ml.features import FEATURES, features_from_sequence


def test_features_for_simple_amplicon():
    #      0         1         2         3
    #      0123456789012345678901234567890123456
    seq = "GCGCATAAAAAAGCTTTGCCCGATGGGGGACTAGCAT"
    f = features_from_sequence(seq, 2, len(seq) - 2)
    runs = {(r.start, r.end, r.length) for r in f.itertuples()}
    assert runs == {(6, 12, 6), (24, 29, 5)}  # A6 and G5; TTT and CCC (3 bp) are only neighbours
    a6 = f[f.length == 6].iloc[0]
    assert a6.base == 0 and a6.l1 == 3 and a6.r1 == 2  # A; preceded by T, followed by G
    assert a6.dist_to_edge == 4
    assert a6.nearest_hp_dist == 2  # TTT 2 bases away
    assert list(f.columns[2:]) == FEATURES


def test_flanks_outside_sequence_are_n():
    f = features_from_sequence("AAAAC", 0, 5)
    assert f.iloc[0].l1 == 4 and f.iloc[0].r1 == 1 and f.iloc[0].r2 == 4


def test_flow_simulation_and_strand_orientation():
    from src.ml.features import revcomp, simulate_flows, strand_features

    # order TACG: T on flow 0, A 1, C 2, G 3; GG -> 3; then T -> 4; AAA -> 5
    assert simulate_flows("TACGGTAAA", "TACG") == [0, 1, 2, 3, 4, 5]
    assert simulate_flows("GA", "TACG") == [3, 5]
    assert revcomp("AACGT") == "ACGTT"

    seq = "CCGTAAAAAGCTC"  # A5 in [4, 9)
    f = strand_features(seq, 0, len(seq), 4, "TACG").set_index("strand")
    assert (f.loc["fwd", "start"], f.loc["fwd", "end"]) == (4, 9) == (f.loc["rev", "start"], f.loc["rev", "end"])
    assert f.loc["fwd", "base"] == 0 and f.loc["rev", "base"] == 3  # A on forward, T on reverse
    assert f.loc["fwd", "up1"] == 3 and f.loc["rev", "up1"] == 1  # before the run: T (fwd); complement G -> C (rev)
    assert f.loc["fwd", "pos_in_read"] == 4 and f.loc["rev", "pos_in_read"] == 4
