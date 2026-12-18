# NIRS validation Implementation Plan
> **For agentic workers:** Use executing-plans in this session.

**Goal:** Quantify sensitivity, validate predictions and package reproducible results.
**Architecture:** Tagged sections extend existing checkpoints. Shared warm refits and ordered process jobs use the cohort LSODA solver.
**Tech Stack:** Python 3.12+, SciPy, pandas, Next, Tectonic.
**Spec:** ../specs/nirs.md plus approved iteration 2-4 refinements.

## Global Constraints
Keep archived BRCA-10 intact. Tag relaxed cohorts separately. Five benchmark jobs before LOLO, bootstrap and power. No missing-call imputation. CI offline. One commit per iteration.
## Review Focus
Zero volumes, endpoint crossings, absent shared days, leakage and failed optimizations.

### 2. Prediction and sensitivity
- [ ] Test duplicate-free relaxed cohorts, zero vs negative, synthetic baselines and crossing functions in analysis/tests/test_validation.py via pytest before implementing.
- [ ] Extend data.py, add baselines.py and validation.py. Use matched comparisons at exact shared times and trapezoids, FDR and seeded line resampling.
- [ ] Run tagged export for both laws, LOLO, temporal and line CV, assumptions. Verify counts, thresholds and exclusions, commit and report.
### 3. Diagnostics
- [ ] Test deterministic bootstrap, power and constrained parameters on synthetic data.
- [ ] Add diagnostics.py and simulation.py for K structures, profiles, residuals and simulations. Benchmark then run tagged exports.
- [ ] Verify finite outputs, rerun pytest and commit.
### 4. Delivery
- [ ] Test summary, macros and archive against tagged outputs.
- [ ] Update plots, report and references, docs, notebook, web lazy components and Make targets.
- [ ] Verify Ruff, pytest, typecheck, parity, build, PDF and ZIP. Commit.
