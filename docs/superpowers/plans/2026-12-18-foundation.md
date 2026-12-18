# NIRS foundation Implementation Plan
> **For agentic workers:** Use executing-plans task-by-task.

**Goal:** Audit the interaction and reproduce eligible cohorts before downstream inference.

**Architecture:** Keep one vectorized LSODA solve per objective. Isolate tagged exports from the legacy path.

**Tech Stack:** Python 3.13, pandas, SciPy, TypeScript, Node.

**Spec:** ../specs/nirs.md and approved NIRS v2 A/B.

## Global Constraints
ModelConfig owns assumptions. No XLSX in CI. No raw data committed. Preserve the original BRCA-10. Seed runs and record provenance. Keep a single checkpoint commit per iteration.

## Review Focus
- Saturated effects must agree across languages.
- Exponential has no capacity parameter.
- Rescaling residuals must preserve MLE LRT.
- Sequential exclusions count each rejected series once.
- Missing biomarker calls stay unknown.

### Task 1: dynamics and inference
- [x] In analysis/tests/test_foundation.py assert clipped effect equals 1 for extreme psi and exponential control equals V0 exp(rt). Check nested_tests(10,12,100,4) under common scaling.
- [x] Run pytest analysis/tests/test_foundation.py and confirm new assertions fail.
- [x] Extend analysis/src/pdxmodel/{config,model,fit}.py and web/lib/model.ts. Add growth-aware packing, effect decomposition, nested_tests(sse,null_sse,n,p,config), seeded Latin hypercube starts and bound labels. Keep legacy exports separate.
- [x] Compare solve_cohort to simulate with npm run test:parity (maximum log error <0.02). Run pytest again.
### Task 2: selection and audit
- [x] Add synthetic duplicate and missing-call tests in analysis/tests/test_foundation.py. Run pytest analysis/tests/test_foundation.py before implementing.
- [x] Extend data.py with prepare_data(data,cancer,max_lines,combination), tagged CLI, sequential funnel, relaxed rules, day-zero and censoring checks, highlight status and gene coverage.
- [x] Generate tagged CSV and selection JSON. Verify baseline equality, quartets, missingness and actual counts offline with pytest.
### Task 3: reproducible checkpoint
- [x] Add analysis/tests/test_results.py checks for finite cohort diagnostics, provenance and three joint fits. Verify failure before export.
- [x] Add export.py --cohort TAG --fit-only --multistart 5, isolate cached results in web/public/data/cohorts. Run original BRCA-10 before larger cohorts. Compare clipped, uncapped and wider bounds. Document in analysis/MODEL.md and report.
- [x] Run ruff check analysis/src analysis/tests, pytest -q analysis/tests, npm run typecheck, npm run test:parity and npm run build. Check original artifacts unchanged.
- [x] Commit with git commit -m "Audit PDX cohorts, growth models and interaction inference". Stop for user review.
