# Analysis and publication

1. pdxmodel.data verifies the source SHA-256 and writes tagged quartets, selection funnels and available alteration records under analysis/data/processed. The four-point sensitivity cohorts have separate tags. ALL-52 is a pooled data extract.
2. ModelConfig supplies model assumptions. Cohort.from_frame aligns measurements to one vectorized LSODA integration. The browser uses RK4 and a Python reference fixture for parity.
3. checkpoint exports tagged fits to web/public/data/cohorts. validation, diagnostics and simulation update individual sections. pipeline checks processed hashes, source, recorded settings and start count before reusing fits. It resumes missing sections. Use --refit for code changes or changes to analysis grids. Avoid concurrent writers to the same tag.
4. publication reads the completed tags, generates report/results_macros.tex, tables and figures and mirrors the three complete results under analysis/outputs/cohorts. Run make compare after section updates and before make web-data, which copies the publication snapshot to the site. Section provenance records the producing environment. A Git revision identifies HEAD at generation time and does not include pending edits.
5. page.tsx imports only results_summary.json. lazy-story.tsx loads one cohort on demand. The archived results.json remains available separately. The report uses Tectonic with BibTeX. deliverables packages an explicit list of source and output folders, excluding plans, caches and the raw workbook.

CI uses committed fixtures and skips the full simulation jobs. Local simulation workers use independent SeedSequence children. The BRCA-29 power grid is shared as a reference across views. See analysis/MODEL.md for interpretation.
