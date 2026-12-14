"""Identification depth summary of one Proteoscan sample (docs/PROTEIN_INFERENCE.md "Reporting depth").

Usage::

    python -m proteoscan.depth <sample dir> [--contaminants FILE] [--contaminant-gene-regex REGEX] [--out DIR]

``<sample dir>`` is a pipeline output directory: ``export/db.proteins.csv`` and
``export/db.protein-peptides.csv`` are required; ``psms_scored.parquet`` and ``run_stats.json``
are needed for the protein-group FDR count and the sequence count of record (without them those
metrics are reported as null, with the reason).

Writes ``depth_summary.json``, ``depth_summary.tsv`` (one row per metric, each with its definition)
and ``depth_groups.tsv`` (one row per protein group) into ``--out`` (default: the sample dir).

Depth metrics for claims (each carries its definition string):

* ``sequences_seqfdr1``: target sequences at the 1% sequence-FDR threshold (I = L, modifications
  ignored; = run_stats ``n_target_seqs_at_threshold``).
* ``groups_ge2_sequences``: protein groups with >= 2 distinct sequences (I = L, modifications
  ignored, any row of the group in db.protein-peptides.csv).
* ``groups_pgfdr1``: protein groups at 1% protein-group FDR.  Decoy protein groups are rebuilt
  from the accepted PSMs including decoys (the ``pipeline.peaks_filter`` rule: sequence threshold
  from run_stats, PSM floor min(threshold, 20), one row per file/scan/peptide/charge); every
  ``#DECOY#`` protein is scored with ``proteins.protein_score`` over the best score of each of its
  distinct sequences, kept if >= the protein filter (15), one group per decoy protein (no
  parsimony: conservative).  Target groups score as their best Top protein.  Threshold by
  ``fdr.protein_group_fdr``; estimable only with >= 10 decoy groups at the threshold.

Reported but not for depth claims: ``groups_one_sequence`` and ``peaks_style_groups_compat``
(= run_stats ``n_protein_groups``, the PEAKS-export group count: groups from peptides at 1%
sequence FDR with protein -10lgP >= 15, which in practice means >= 1 accepted peptide).

Contaminants are removed only when a list is given (leading accession, i.e. the first Top row of
the group; an any-member variant is reported alongside).  Blank subtraction is experiment design
and belongs to the analysis, not here.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from .fdr import protein_group_fdr
from .proteins import protein_score

__all__ = ["summarize", "write_summary", "group_table", "accepted_with_decoys", "decoy_protein_scores",
           "read_contaminants", "main"]

MIN_DECOY_GROUPS = 10      # fewer decoy groups at the threshold: the group FDR is not an estimate
PSM_FLOOR = 20.0           # pipeline.peaks_filter default
PROTEIN_SCORE_MIN = 15.0   # PEAKS protein -10lgP filter (config protein_score_min default)
GROUP_FDR = 0.01

DEF = {
    "sequences_seqfdr1": "target peptide sequences at the 1% sequence-FDR threshold (distinct residue sequences, "
                         "I = L, modifications ignored; run_stats n_target_seqs_at_threshold)",
    "sequences_exported": "distinct sequences (I = L, modifications ignored) in export/db.peptides.csv; cross-check "
                          "only",
    "groups_ge2_sequences": "protein groups (PEAKS-style export) with >= 2 distinct sequences (I = L, modifications "
                            "ignored) over all rows of the group in db.protein-peptides.csv",
    "groups_pgfdr1": "protein groups at 1% protein-group FDR (target-decoy on group scores; decoy proteins scored "
                     "with the PEAKS rule from accepted decoy PSMs, one group per decoy protein); estimable only "
                     "with >= 10 decoy groups at the threshold",
    "groups_pgfdr1_ge2_sequences": "groups at 1% protein-group FDR that also have >= 2 distinct sequences",
    "groups_one_sequence": "PEAKS-style groups with exactly 1 distinct sequence. NOT FOR DEPTH CLAIMS",
    "peaks_style_groups_compat": "PEAKS-export group count (groups from peptides at 1% sequence FDR, protein -10lgP "
                                 ">= 15; = run_stats n_protein_groups). PEAKS compatibility only, NOT A DEPTH CLAIM",
}
FOR_CLAIMS = {"sequences_seqfdr1", "groups_ge2_sequences", "groups_pgfdr1", "groups_pgfdr1_ge2_sequences"}

_MOD = re.compile(r"\([^)]*\)|\[[^\]]*\]")
_NONAA = re.compile(r"[^A-Z]")


def seq_key(peptide) -> str:
    """Residue sequence with modifications removed and I -> L (the PEAKS "#Sequences" key)."""
    return _NONAA.sub("", _MOD.sub("", str(peptide))).replace("I", "L")


def read_contaminants(path):
    """Accessions from a TSV with an ``accession`` column, or one accession per line."""
    if path is None:
        return set()
    p = Path(path)
    first = p.read_text().splitlines()[:1]
    if first and "accession" in first[0].split("\t"):
        return set(pd.read_csv(p, sep="\t")["accession"].astype(str))
    return {ln.strip() for ln in p.read_text().splitlines() if ln.strip() and not ln.startswith("#")}


def _is_true(s):
    return s.astype(str).str.lower().eq("true")


def group_table(export_dir) -> pd.DataFrame:
    """One row per protein group of a PEAKS-format export: lead accession (first Top row), members,
    their genes, group score (best Top -10LgP) and number of distinct sequences."""
    export_dir = Path(export_dir)
    prot = pd.read_csv(export_dir / "db.proteins.csv")
    pp = pd.read_csv(export_dir / "db.protein-peptides.csv", usecols=["Protein Group", "Peptide"], low_memory=False)
    prot["acc"] = prot["Accession"].astype(str).str.split("|").str[0]
    prot["Top"] = _is_true(prot["Top"])
    prot["Gene"] = prot["Gene"].where(prot["Gene"].notna(), "").astype(str)
    pp["seq"] = pp["Peptide"].map(seq_key)
    nseq = pp.groupby("Protein Group")["seq"].nunique()
    rows = []
    for g, sub in prot.groupby("Protein Group", sort=False):
        top = sub[sub["Top"]]
        lead = top.iloc[0] if len(top) else sub.iloc[0]
        rows.append(dict(group=g, lead_acc=lead["acc"], lead_gene=lead["Gene"],
                         score=float(top["-10LgP"].max() if len(top) else sub["-10LgP"].max()),
                         members=";".join(sub["acc"]), member_genes=";".join(sub["Gene"]),
                         n_seq=int(nseq.get(g, 0))))
    return pd.DataFrame(rows, columns=["group", "lead_acc", "lead_gene", "score", "members", "member_genes", "n_seq"])


def accepted_with_decoys(top: pd.DataFrame, threshold: float, psm_floor: float = PSM_FLOOR) -> pd.DataFrame:
    """Accepted PSMs, targets and decoys, by the rule of pipeline.peaks_filter."""
    t = top.copy()
    t["seqkey"] = t["stripped"].astype(str).str.replace("I", "L")
    best = t.sort_values("minus10lgp", ascending=False).drop_duplicates("seqkey")
    ok = set(best.loc[best["minus10lgp"] >= threshold, "seqkey"])
    acc = t[t["seqkey"].isin(ok) & (t["minus10lgp"] >= min(threshold, psm_floor))]
    return acc.sort_values("minus10lgp", ascending=False).drop_duplicates(["source_file", "scan", "peptide_sage",
                                                                           "charge"])


def decoy_protein_scores(acc: pd.DataFrame, scorer=protein_score) -> dict:
    """PEAKS protein score of every #DECOY# protein from the accepted decoy PSMs (best score per
    distinct stripped sequence)."""
    d = acc[acc["is_decoy"].astype(bool)]
    seqbest = d.groupby("stripped").agg(score=("minus10lgp", "max"), proteins=("proteins", "first"))
    per: dict = {}
    for score, prots in zip(seqbest["score"], seqbest["proteins"]):
        for p in str(prots).split(";"):
            if p.startswith("#DECOY#"):
                per.setdefault(p, []).append(float(score))
    return {p: scorer(ss) for p, ss in per.items()}


def _metric(name, raw, minus_contam=None, **extra):
    return dict(metric=name, value=raw, value_minus_contaminants=minus_contam, for_depth_claims=name in FOR_CLAIMS,
                definition=DEF[name], **extra)


def summarize(sample_dir, *, contaminants=None, contaminant_gene_regex=None, run_stats=None,
              psms_scored=None, scorer=protein_score):
    """Depth summary of one sample directory.  Returns (summary dict, per-group DataFrame).

    ``contaminants``: set of accessions (or a path, see read_contaminants); ``run_stats``: dict
    overriding <sample_dir>/run_stats.json (the pipeline passes its in-memory stats);
    ``psms_scored``: path overriding <sample_dir>/psms_scored.parquet."""
    d = Path(sample_dir)
    export = d / "export"
    cset = read_contaminants(contaminants) if isinstance(contaminants, (str, Path)) else set(contaminants or ())
    krx = re.compile(contaminant_gene_regex) if contaminant_gene_regex else None
    contam_on = bool(cset or krx)

    def is_contam(acc, gene):
        return acc in cset or bool(krx and krx.match(gene or ""))

    gt = group_table(export)
    gt["contam_lead"] = [is_contam(a, g) for a, g in zip(gt["lead_acc"], gt["lead_gene"])]
    gt["contam_any"] = [any(is_contam(a, g) for a, g in zip(m.split(";"), mg.split(";")))
                        for m, mg in zip(gt["members"], gt["member_genes"])]
    st = run_stats
    if st is None and (d / "run_stats.json").exists():
        st = json.loads((d / "run_stats.json").read_text())
    pq = Path(psms_scored) if psms_scored else d / "psms_scored.parquet"
    notes, checks = [], {}

    def cnt(mask):
        raw = int(mask.sum())
        return raw, (int((mask & ~gt["contam_lead"]).sum()) if contam_on else None)

    # sequences
    peps = pd.read_csv(export / "db.peptides.csv", usecols=["Peptide"]) if (export / "db.peptides.csv").exists() else None
    n_seq_exp = int(peps["Peptide"].map(seq_key).nunique()) if peps is not None else None
    metrics = []
    if st is not None and st.get("n_target_seqs_at_threshold") is not None:
        metrics.append(_metric("sequences_seqfdr1", int(st["n_target_seqs_at_threshold"]),
                               decoys_at_threshold=st.get("n_decoy_seqs_at_threshold"),
                               fdr=st.get("sequence_fdr"), fdr_conservative=st.get("sequence_fdr_conservative"),
                               estimable=st.get("fdr_estimable")))
    else:
        metrics.append(_metric("sequences_seqfdr1", None, note="run_stats.json absent; see sequences_exported"))
    metrics.append(_metric("sequences_exported", n_seq_exp))

    # group-FDR
    gt["pass_pgfdr1"] = pd.array([pd.NA] * len(gt), dtype="boolean")
    pg = dict(threshold=None, n_target=None, n_decoy=None, fdr=None, fdr_conservative=None, estimable=None,
              decoy_groups_scored=None, note=None)
    if st is None or not pq.exists():
        pg["note"] = "needs run_stats.json and psms_scored.parquet"
    elif st.get("peptide_threshold") is None:
        pg["note"] = "no peptide threshold in run_stats (nothing accepted)"
    else:
        top = pd.read_parquet(pq, columns=["source_file", "scan", "peptide_sage", "charge", "stripped", "proteins",
                                           "is_decoy", "minus10lgp"])
        acc = accepted_with_decoys(top, float(st["peptide_threshold"]))  # floor min(thr, 20) as peaks_filter
        isd = acc["is_decoy"].astype(bool)
        n_t, n_d = int((~isd).sum()), int(isd.sum())
        checks["accepted_psms_rebuilt"] = [n_t, n_d]
        checks["accepted_psms_run_stats"] = [st.get("n_target_psms"), st.get("n_decoy_psms")]
        checks["psm_rebuild_matches_run_stats"] = (n_t, n_d) == (st.get("n_target_psms"), st.get("n_decoy_psms"))
        if not checks["psm_rebuild_matches_run_stats"]:
            notes.append("accepted PSMs rebuilt from psms_scored differ from run_stats; group FDR may be off")
        dsc = {p: v for p, v in decoy_protein_scores(acc, scorer).items() if v >= PROTEIN_SCORE_MIN}
        scores = np.r_[gt["score"].to_numpy(float), np.array(list(dsc.values()), dtype=float)]
        isdec = np.r_[np.zeros(len(gt), bool), np.ones(len(dsc), bool)]
        r = protein_group_fdr((scores, isdec), alpha=GROUP_FDR)
        thr = r["threshold"]
        finite = thr is not None and np.isfinite(thr)
        T, D = (int(r["n_target"]), int(r["n_decoy"])) if finite else (0, 0)
        pg.update(threshold=float(thr) if finite else None, n_target=T, n_decoy=D,
                  fdr=(D / T) if T else None, fdr_conservative=((D + 1) / T) if T else None,
                  estimable=bool(D >= MIN_DECOY_GROUPS), decoy_groups_scored=len(dsc))
        gt["pass_pgfdr1"] = (gt["score"] >= thr) if finite else False
        if not finite:
            pg["note"] = "no threshold reaches 1% group FDR"
        elif D < MIN_DECOY_GROUPS:
            pg["note"] = f"only {D} decoy groups at the threshold: not an estimate; quote (D+1)/T"
    one = gt["n_seq"] == 1
    ge2 = gt["n_seq"] >= 2
    raw, mc = cnt(ge2)
    metrics.append(_metric("groups_ge2_sequences", raw, mc))
    if pg["threshold"] is not None or pg["n_target"] is not None:
        p1 = gt["pass_pgfdr1"].fillna(False).astype(bool)
        raw, mc = cnt(p1)
        metrics.append(_metric("groups_pgfdr1", raw, mc, threshold=pg["threshold"], decoys_at_threshold=pg["n_decoy"],
                               fdr=pg["fdr"], fdr_conservative=pg["fdr_conservative"], estimable=pg["estimable"],
                               note=pg["note"]))
        raw, mc = cnt(p1 & ge2)
        metrics.append(_metric("groups_pgfdr1_ge2_sequences", raw, mc))
    else:
        metrics.append(_metric("groups_pgfdr1", None, note=pg["note"]))
        metrics.append(_metric("groups_pgfdr1_ge2_sequences", None, note=pg["note"]))
    raw, mc = cnt(one)
    metrics.append(_metric("groups_one_sequence", raw, mc))
    raw, mc = cnt(pd.Series(True, index=gt.index))
    metrics.append(_metric("peaks_style_groups_compat", raw, mc))
    if st is not None and st.get("n_protein_groups") is not None:
        checks["group_count_matches_run_stats"] = int(st["n_protein_groups"]) == len(gt)
    if contam_on:
        checks["contaminant_groups_lead"] = int(gt["contam_lead"].sum())
        checks["contaminant_groups_any_member"] = int(gt["contam_any"].sum())
        checks["groups_minus_contaminants_any_member"] = {
            "groups_ge2_sequences": int((ge2 & ~gt["contam_any"]).sum()),
            "groups_pgfdr1": (int((gt["pass_pgfdr1"].fillna(False).astype(bool) & ~gt["contam_any"]).sum())
                              if pg["n_target"] is not None else None)}
    summary = dict(
        sample_dir=str(d),
        contaminants=("removed by leading accession: %d accessions%s" % (
            len(cset), f", gene regex {contaminant_gene_regex!r}" if krx else "")) if contam_on
        else "not removed (no contaminant list given)",
        rule="Quote depth as sequences_seqfdr1, groups_ge2_sequences or groups_pgfdr1, naming the definition. "
             "groups_one_sequence and peaks_style_groups_compat are not depth claims.",
        metrics=metrics, protein_group_fdr=pg, checks=checks, notes=notes)
    return summary, gt


def write_summary(summary, groups, out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "depth_summary.json").write_text(json.dumps(summary, indent=2, default=_json_default))
    cols = ["metric", "value", "value_minus_contaminants", "for_depth_claims", "estimable", "threshold",
            "decoys_at_threshold", "fdr", "fdr_conservative", "definition", "note"]
    pd.DataFrame(summary["metrics"]).reindex(columns=cols).to_csv(out / "depth_summary.tsv", sep="\t", index=False)
    groups.to_csv(out / "depth_groups.tsv", sep="\t", index=False)


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if o is pd.NA:
        return None
    raise TypeError(type(o))


def depth_fields(summary) -> dict:
    """Compact dict for run_stats.json."""
    m = {r["metric"]: r for r in summary["metrics"]}
    out = {k: m[k]["value"] for k in ("sequences_seqfdr1", "groups_ge2_sequences", "groups_pgfdr1",
                                      "groups_one_sequence") if k in m}
    out["groups_pgfdr1_estimable"] = summary["protein_group_fdr"]["estimable"]
    out["contaminants"] = summary["contaminants"]
    out["note"] = ("depth for claims: sequences_seqfdr1, groups_ge2_sequences, groups_pgfdr1 (definitions in "
                   "depth_summary.json); groups_one_sequence and n_protein_groups are not depth claims")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sample_dir")
    ap.add_argument("--contaminants", help="TSV with an 'accession' column, or one accession per line")
    ap.add_argument("--contaminant-gene-regex", help="also treat groups whose leading gene matches as contaminants")
    ap.add_argument("--out", help="output directory (default: the sample directory)")
    a = ap.parse_args(argv)
    s, g = summarize(a.sample_dir, contaminants=a.contaminants, contaminant_gene_regex=a.contaminant_gene_regex)
    write_summary(s, g, a.out or a.sample_dir)
    print(pd.DataFrame(s["metrics"])[["metric", "value", "value_minus_contaminants", "for_depth_claims"]]
          .to_string(index=False))


if __name__ == "__main__":
    main()
