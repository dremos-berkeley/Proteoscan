# proteoscan

Open-source (MIT) DDA proteomics identification pipeline that imitates PEAKS Studio's
exports. See docs/ARCHITECTURE.md. Python package `proteoscan/`, CLI entry points via
`python -m proteoscan.<module>`.

Rules
- Never inspect, decompile or copy the PEAKS binary. Only its published papers and its
  exported results are used.
- Reference exports live under /drive_a/drew/vendor-exports (read-only) and
  /drive_a/drew/public-data (PXD downloads). Heavy intermediates go to
  /drive_a/drew/proteoscan-work/<stage>/, never into the repo.
- Conda env: `conda activate proteoscan` (see env/environment.yml). Until it exists,
  `conda activate openms` has pyopenms/pyteomics/sage/comet/percolator.
- Concordance is measured with `python -m proteoscan.concordance`; PSM key is
  (source file, raw scan, exact modified sequence, charge). Report recall and precision,
  never "concordance" alone.
- Shared server (128 threads): use <= 32 threads per job, and never more than 2 GPUs.
- Depth: quote sequences (1% sequence FDR), groups with >= 2 sequences, or groups at 1% protein-group FDR,
  definition named (depth_summary.json); never `n_protein_groups` / PEAKS-style group totals as sensitivity.
  Entrapment checks use `--single-pass`. docs/PROTEIN_INFERENCE.md "Reporting depth".
- Tests: `pytest tests/` (reference-dependent tests skip when data is absent).
