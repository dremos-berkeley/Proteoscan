"""Tests for proteoscan.depth (depth summary: sequences, >= 2-sequence groups, 1% protein-group FDR)."""
import json

import pandas as pd
import pytest

from proteoscan import depth
from proteoscan.proteins import protein_score


def _write_export(d, groups):
    """groups: list of (group, [(acc, gene, top, score)], [peptides])"""
    ex = d / "export"
    ex.mkdir(parents=True)
    prot, pp, peps = [], [], []
    for g, members, peptides in groups:
        for acc, gene, top, score in members:
            prot.append({"Protein Group": g, "Top": "true" if top else "false", "Accession": f"{acc}|{acc}_HUMAN",
                         "Gene": gene, "-10LgP": score})
        for p in peptides:
            pp.append({"Protein Group": g, "Accession": f"{members[0][0]}|x", "Peptide": p})
            peps.append({"Peptide": p})
    pd.DataFrame(prot).to_csv(ex / "db.proteins.csv", index=False)
    pd.DataFrame(pp).to_csv(ex / "db.protein-peptides.csv", index=False)
    pd.DataFrame(peps).drop_duplicates().to_csv(ex / "db.peptides.csv", index=False)


def _psms(rows):
    cols = ["source_file", "scan", "peptide_sage", "charge", "stripped", "proteins", "is_decoy", "minus10lgp"]
    return pd.DataFrame(rows, columns=cols)


def _sample(tmp_path, n_decoy_prot, target_scores, decoy_score=30.0, thr=25.0):
    """Targets: one group per score, 2 sequences each; decoys: n_decoy_prot decoy proteins,
    each with one accepted decoy PSM at decoy_score."""
    enc = lambda i: "".join("ACDEFGHMNQ"[int(c)] for c in f"{i:05d}")  # noqa: E731  unique, no I/L
    groups = [(i + 1, [(f"P{i:05d}", f"G{i}", True, s)], [f"PEPT{enc(i)}K", f"SEQ{enc(i)}R"])
              for i, s in enumerate(target_scores)]
    _write_export(tmp_path, groups)
    rows, scan = [], 0
    for g, m, ps in groups:
        for p in ps:
            scan += 1
            rows.append(["f.raw", scan, p, 2, p, m[0][0], False, 60.0])
    for k in range(n_decoy_prot):
        scan += 1
        seq = "DECQYSEQ" + "A" * k
        rows.append(["f.raw", scan, seq, 2, seq, f"#DECOY#D{k}", True, decoy_score])
    top = _psms(rows)
    top.to_parquet(tmp_path / "psms_scored.parquet")
    n_seqs = len({depth.seq_key(p) for _, _, ps in groups for p in ps})
    st = dict(peptide_threshold=thr, psm_floor=min(thr, 20.0), n_target_psms=int((~top.is_decoy).sum()),
              n_decoy_psms=int(top.is_decoy.sum()), n_target_seqs_at_threshold=n_seqs,
              n_decoy_seqs_at_threshold=n_decoy_prot, sequence_fdr=0.01, sequence_fdr_conservative=0.011,
              fdr_estimable=True, n_protein_groups=len(groups))
    (tmp_path / "run_stats.json").write_text(json.dumps(st))
    return st


def _m(summary, name):
    return {r["metric"]: r for r in summary["metrics"]}[name]


def test_seq_key_collapses_il_and_mods():
    assert depth.seq_key("PEPTIDE(+15.99)K") == "PEPTLDEK"
    assert depth.seq_key("(+42.01)SC[+57.0215]LK") == "SCLK"
    assert depth.seq_key("PEPTLDEK") == depth.seq_key("PEPTIDEK")


def test_sequence_split_ge2_and_one(tmp_path):
    _write_export(tmp_path, [
        (1, [("A1", "GA", True, 80.0), ("A2", "GA2", False, 40.0)], ["PEPTIDEK", "PEPTLDEK", "SEQ(+15.99)R"]),
        (2, [("B1", "GB", True, 50.0)], ["AAAK", "AAAK", "AAA(+0.98)K"]),   # one sequence after collapsing
        (3, [("C1", "KRT1", True, 45.0)], ["CCCK", "DDDK"]),
    ])
    s, g = depth.summarize(tmp_path, contaminants={"ZZZ"}, contaminant_gene_regex=r"^KRT\d")
    assert _m(s, "groups_ge2_sequences")["value"] == 2
    assert _m(s, "groups_ge2_sequences")["value_minus_contaminants"] == 1
    assert _m(s, "groups_one_sequence")["value"] == 1
    assert _m(s, "groups_one_sequence")["for_depth_claims"] is False
    assert _m(s, "peaks_style_groups_compat")["value"] == 3
    assert "NOT A DEPTH CLAIM" in _m(s, "peaks_style_groups_compat")["definition"]
    assert _m(s, "sequences_exported")["value"] == 5   # PEPTLDEK, SEQR, AAAK, CCCK, DDDK
    # export only: group FDR and the sequence count of record are null, with a reason
    assert _m(s, "groups_pgfdr1")["value"] is None and "psms_scored" in _m(s, "groups_pgfdr1")["note"]
    assert _m(s, "sequences_seqfdr1")["value"] is None
    assert dict(zip(g.group, g.n_seq)) == {1: 2, 2: 1, 3: 2}


def test_contaminants_lead_vs_any_member(tmp_path):
    _write_export(tmp_path, [
        (1, [("A1", "GA", True, 80.0), ("CON1", "X", False, 40.0)], ["PEPTIDEK", "SEQR"]),
        (2, [("CON1", "X", True, 50.0)], ["AAAK", "BBBK"]),
    ])
    s, _ = depth.summarize(tmp_path, contaminants={"CON1"})
    assert _m(s, "groups_ge2_sequences")["value_minus_contaminants"] == 1
    assert s["checks"]["contaminant_groups_any_member"] == 2
    assert s["checks"]["groups_minus_contaminants_any_member"]["groups_ge2_sequences"] == 0
    s2, _ = depth.summarize(tmp_path)
    assert _m(s2, "groups_ge2_sequences")["value_minus_contaminants"] is None
    assert s2["contaminants"].startswith("not removed")


def test_read_contaminants_formats(tmp_path):
    (tmp_path / "c.tsv").write_text("accession\tcontaminant_class\nP1\tk\nP2\tk\n")
    (tmp_path / "c.txt").write_text("# list\nP3\n\nP4\n")
    assert depth.read_contaminants(tmp_path / "c.tsv") == {"P1", "P2"}
    assert depth.read_contaminants(tmp_path / "c.txt") == {"P3", "P4"}


def test_group_fdr_estimable(tmp_path):
    st = _sample(tmp_path, n_decoy_prot=12, target_scores=[100.0] * 2000, decoy_score=40.0)
    s, g = depth.summarize(tmp_path)
    pg = s["protein_group_fdr"]
    # 12 decoys at 40 against 2000 targets at 100: 12/2000 = 0.6% <= 1% -> threshold at 40, D = 12
    assert pg["n_decoy"] == 12 and pg["n_target"] == 2000 and pg["estimable"] is True
    assert pg["threshold"] == pytest.approx(40.0)
    assert _m(s, "groups_pgfdr1")["value"] == 2000
    assert s["checks"]["psm_rebuild_matches_run_stats"] is True
    assert s["checks"]["group_count_matches_run_stats"] is True
    assert _m(s, "sequences_seqfdr1")["value"] == st["n_target_seqs_at_threshold"]


def test_group_fdr_not_estimable(tmp_path):
    _sample(tmp_path, n_decoy_prot=5, target_scores=[100.0] * 1000, decoy_score=40.0)
    s, _ = depth.summarize(tmp_path)
    pg = s["protein_group_fdr"]
    assert pg["n_decoy"] == 5 and pg["estimable"] is False
    assert pg["fdr_conservative"] == pytest.approx(6 / 1000)
    assert "not an estimate" in _m(s, "groups_pgfdr1")["note"]


def test_group_fdr_no_threshold(tmp_path):
    _sample(tmp_path, n_decoy_prot=20, target_scores=[30.0] * 10, decoy_score=90.0)
    s, _ = depth.summarize(tmp_path)
    assert s["protein_group_fdr"]["threshold"] is None
    assert _m(s, "groups_pgfdr1")["value"] == 0


def test_decoy_protein_score_rule():
    acc = _psms([["f", 1, "AAK", 2, "AAK", "#DECOY#D1;#DECOY#D2", True, 40.0],
                 ["f", 2, "AAK", 2, "AAK", "#DECOY#D1;#DECOY#D2", True, 35.0],
                 ["f", 3, "CCK", 2, "CCK", "#DECOY#D1", True, 30.0],
                 ["f", 4, "EEK", 2, "EEK", "P1", False, 90.0]])
    sc = depth.decoy_protein_scores(acc)
    assert sc["#DECOY#D1"] == pytest.approx(protein_score([40.0, 30.0]))
    assert sc["#DECOY#D2"] == pytest.approx(40.0)
    assert set(sc) == {"#DECOY#D1", "#DECOY#D2"}


def test_psm_rebuild_mismatch_is_flagged(tmp_path):
    _sample(tmp_path, n_decoy_prot=12, target_scores=[100.0] * 2000, decoy_score=40.0)
    st = json.loads((tmp_path / "run_stats.json").read_text())
    st["n_target_psms"] += 1
    s, _ = depth.summarize(tmp_path, run_stats=st)
    assert s["checks"]["psm_rebuild_matches_run_stats"] is False
    assert s["notes"]


def test_accepted_rule_matches_peaks_filter_floor():
    top = _psms([["f", 1, "AAK", 2, "AAK", "P", False, 50.0],   # accepted sequence (best >= 30)
                 ["f", 2, "AAK", 2, "AAK", "P", False, 21.0],   # same sequence, above the floor 20
                 ["f", 3, "AAK", 2, "AAK", "P", False, 19.0],   # below the floor
                 ["f", 4, "CCK", 2, "CCK", "P", False, 29.0],   # sequence below threshold
                 ["f", 1, "AAK", 2, "AAK", "P", False, 49.0]])  # duplicate file/scan/peptide/charge
    acc = depth.accepted_with_decoys(top, 30.0)
    assert sorted(acc["scan"]) == [1, 2]


def test_write_and_cli(tmp_path):
    _sample(tmp_path, n_decoy_prot=12, target_scores=[100.0] * 2000, decoy_score=40.0)
    out = tmp_path / "o"
    depth.main([str(tmp_path), "--out", str(out)])
    js = json.loads((out / "depth_summary.json").read_text())
    tsv = pd.read_csv(out / "depth_summary.tsv", sep="\t")
    assert set(tsv["metric"]) >= {"sequences_seqfdr1", "groups_ge2_sequences", "groups_pgfdr1",
                                  "groups_one_sequence", "peaks_style_groups_compat"}
    assert tsv["definition"].notna().all()
    assert (out / "depth_groups.tsv").exists()
    f = depth.depth_fields(js)
    assert f["groups_pgfdr1"] == 2000 and f["groups_pgfdr1_estimable"] is True
    assert not (tmp_path / "export" / "depth_summary.json").exists()
