# Model and parameterization

For each PDX line and arm, observed tumor volume is `V(t) = S(t) + R(t)` in mm³. `S` and `R` are treatment-sensitive and relatively resistant tumor volumes. For the logistic reference fit,

```text
g_i(V) = r_i (1 - V / K_i)
dS/dt = [g_i(V) - κ E_t - μ] S
dR/dt = [g_i(V) - η κ E_t] R + μ S
E_control = 0; E_A = e_A; E_B = e_B
q_A = e_A / (1 - e_A); e_A,combo = (0.6 q_A) / (1 + 0.6 q_A)
E_A+B = e_A,combo + e_B - e_A,combo e_B + ψ e_A,combo e_B
```

The ten-line parameter count below describes the original fit. The tagged analysis uses two local parameters per line for logistic and Gompertz growth, plus three common effects. Gompertz uses r_i log(K_i/V). Exponential uses r_i only. The joint AICc winner is Gompertz across cohorts. Logistic remains the reference for comparisons to the original analysis.

The requested Bliss expression is applied at **matched combination doses**. `ψ=0` is the Bliss independent-action null, `ψ>0` enhances combination killing, and `ψ<0` reduces it. `e_A` and `e_B` are dimensionless effective Emax occupancies at constant exposure, each of the form `C/(EC50+C)` with the drug-specific concentration ratio absorbed into the fitted effect. A published reanalysis of the Gao PDX trials reports BYL719 at **50 mg/kg daily alone versus 30 mg/kg daily in the combination**, while LJM716 is **25 mg/kg every other day** in both arms ([study and dosing table](https://www.sciencedirect.com/science/article/pii/S0928098724002136)). The source workbook itself does not contain dose columns. We use the 0.6 BYL719 dose ratio as a **dose-proportional concentration assumption**, then apply Emax at that scaled exposure. Their conversion to kill rate is `κE` in day⁻¹. The model does not identify actual `C`, `EC50`, or a PK time course from tumor volume alone. An equal-dose counterfactual is refitted as a structural sensitivity check.

The fitted parameters are ten line-specific `r_i` (day⁻¹) and `K_i` (mm³), shared `e_A`, `e_B`, and `ψ`. Each trajectory starts at its own **observed** day-zero volume. Fixed assumptions are `κ=0.25 day⁻¹`, `μ=0.001 day⁻¹`, `η=0.05`, and an initial resistant fraction of 0.02. The fit bounds for ψ are `[-1, 50]`: the large positive range avoids artificially truncating an interaction parameter multiplied by two small Emax occupancies, while the lower bound keeps the combined effect nonnegative. These fixed values constrain a model that cannot identify separate exposure, resistance, and maximal-killing parameters from one mouse per line and arm; they are assumptions, not direct measurements. Identical growth kinetics are assumed for S and R, with no fitness cost of resistance. Tumors are homogeneous, mice are immunodeficient, exposure is constant, and spatial/immune effects are omitted.

Tagged fits compare logistic, Gompertz and exponential growth by control AICc with the variance counted. Exponential growth uses only r per line. Each law also gets a joint fit and an independent ranking. Fit comparisons use the control winner as specified before looking at outcomes. The selected growth law is then jointly fitted to all ten lines and four arms. A global differential-evolution search (`popsize=8`, `maxiter=30`, `tol=0.01`, `seed=42`, `workers=1`, `polish=False`) finds shared effect starting values with control-derived growth parameters. Bounded trust-region `least_squares` (`method='trf'`, `x_scale='jac'`) then jointly refits all 23 parameters. The Bliss-null fit fixes `ψ=0` and refits the other 22.

The original model allowed unbounded combination effects. The tagged fit clips the raw combination effect to [0,1] before multiplying by the kill ceiling. The unclipped refit is a local sensitivity check. On BRCA-10, e_Ac times e_B is 0.0012444. The interaction adds 0.03326 to Bliss 0.07341, giving 0.10667. The capped and uncapped estimates of psi agree to three decimal places. This compensation can make psi large even at modest total effect. The original values remain in the archived results.

For raw log SSE, the fixed-scale LR is (SSE_null - SSE_full)/sigma². The archived LR already used N log(SSE_null/SSE_full), profiling sigma. The F reference divides the SSE difference by SSE_full/(N-p). All three use the same fit. Positive information criterion differences favor the free model. Repeated observations and boundary estimates limit nominal p-value interpretation.

Run `python -m pdxmodel.data --standard-cohorts` then `python -m pdxmodel.export --cohort brca29 --fit-only --multistart 5` (also brca10 and gc23). The original BRCA-10 CSV and JSON remain separate. Selection counts attribute the first failed rule to each series and then to each candidate with an observed combination arm. Common windows end at the last exact shared measurement day. The selection file also records the minimum arm end time. The alteration sheet cannot establish a wild-type comparison group.

The [Yavuz et al. cases](https://www.nature.com/articles/s43856-025-01150-9) reuse Gao observations. X-3078 shows renewed combination-arm growth after day 40 (ordinary least squares slope +11.36 mm³/day for days strictly above 40). This agrees with the qualitative description. The published main text describes direction only. Our regression uses nine A+B measurements on days 41 through 72. A value of +5.7 was not verified for this window. X-3077 and X-1828 fail the volume and length rules, respectively.

## Sampling uncertainty and predictive checks

The trajectory bootstrap and power simulations use deterministic child seeds. The power grid resamples BRCA-29 growth parameters and observation schedules. It conditions on the recorded follow-up and uses simulated noise at the fitted scale. Each cell contains 20 trials, so a single outcome moves the estimate by five percentage points. The empirical log-volume Bliss index may have a nonzero center even under an ODE interaction parameter of zero. Its rejection fraction in that experiment measures disagreement with the mechanistic null. It cannot calibrate a separate empirical null.

The full model and the null share the same held-out lines and time windows. The line split uses only test controls to estimate growth. The temporal split fits early observations and scores later observations. The uncertainty diagnostics compare free, shared and fixed capacities with exponential growth. A large condition number and strong local parameter correlations limit the interpretation of individual growth and kill parameters.

## Validation and selection

All 134 nonpositive series contain zeros. The seven excluded BRCA or GC quartets have zero volumes in A (three), B (one) or A+B (three, including X-3077). A zero could represent regression or a recording convention. Removing such series can distort estimated treatment effects. We keep the primary positivity rule and report the separate four-point sensitivity check.

The criterion difference is null minus full for both AICc and BIC. Positive values favor interaction. On BRCA-29, widening K changes the growth contribution and the kill needed to compensate. The refitted Bliss term rises from 0.1072 to 0.1655. Excess rises from 0.01269 to 0.05841, faster than the occupancy product (0.00304 to 0.00737). Their ratio explains the change in psi from 4.18 to 7.93. This is sensitivity to the model constraints.

Use tagged --sweep-only, --baselines-only, --assumptions-only, --lolo-only and --cv-only with --workers 3. Crossings use linear interpolation of the specified statistic, including the two stress scenarios. A second p crossing can occur at negative psi. Profile limits use refitted nuisance parameters and signed-root interpolation with explicit null knots and root solving for boundary optima. Wald intervals are unconstrained.

For each arm use L = log(V/V0). The log HSA excess is min(LA, LB) - LAB. Bliss excess is LA + LB - LC - LAB. Repeat with time-averaged L by trapezoids. TGI is 1 - change in treated volume / change in control volume. Undefined ratios and missing positive shared days are excluded. An additional interpolated endpoint uses the earliest arm end. Loewe additivity needs multiple doses per arm. All mRECIST calls use observed follow-up per arm. No wild-type calls were inferred.

The objective is `sum[(log(V_model) - log(V_observed))/0.15]^2`. The 0.15 log-scale error is an approximate measurement-error weighting assumption based on the reported ~15% mean interobserver difference in caliper-derived xenograft volumes [Euhus et al., 1986](https://pubmed.ncbi.nlm.nih.gov/3724177/). It is **not** an independently estimated CV for this PDX study. Relative rather than absolute errors are appropriate for caliper volumes, but the model residual variance is estimated again for inference; model mismatch can greatly exceed 15%.

The Jacobian CI uses a scaled pseudoinverse of `JᵀJ`. The 200-replicate trajectory-block wild bootstrap flips the sign of whole-trajectory log residuals, retains measured baselines, and refits the model; it preserves within-trajectory error patterns but cannot replace biological replicates. Profile likelihood fixes each of `e_A`, `e_B`, and `ψ` on a grid and **refits all other parameters**. Its 95% cutoff is a one-degree-of-freedom χ² likelihood-ratio threshold. Correlation and ±10% sensitivity diagnostics report practical identifiability.

Drug mechanisms: BYL719 (alpelisib) inhibits PI3Kα; LJM716 is an anti-HER3 antibody that locks HER3 in an inactive conformation. See [Garrett et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3790862/) and [Garner et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3924863/). These mechanisms make the combination biologically motivated but do not establish synergy in this PDX cohort.


## Independent starting-point check at revision 6691b04

The published leave-one-line-out (LOLO) table uses the full fit as its starting point. To check sensitivity to this choice, we reconstructed each cohort from the observed volumes in its published trajectories. For each excluded line, we repeated the original warm fit and independently estimated growth from the remaining controls, ran differential evolution for the common effects with the configured seed, and refined the joint logistic fit. Each solution had its own refitted Bliss null. This check used the nominal exposure and the original parameter bounds.

| Cohort | Exclusions | Largest absolute difference in psi between starts | Largest raw combination effect at the independent solution |
|---|---:|---:|---:|
| BRCA-29 | 29 | 0.57529 | 0.14342 |
| GC-23 | 23 | 0.00156 | 0.18720 |
| BRCA-10 | 10 | 0.00065 | 0.14443 |

All 62 warm fits reproduced the stored estimates. Switching starts changed neither the sign of psi nor the nominal decision at p = 0.05 in any comparison. Removing X-3873 still reversed the BRCA-29 estimate (independent fit psi = -0.766, profiled p = 0.394). The 62 comparisons include overlapping lines across the two breast cohorts.

The largest discrepancy occurred when excluding X-3450 from BRCA-29. The stored warm fit gave psi = 3.1583, log SSE = 279.7490 and profiled p = 0.4509. Five starts around the independent initialization gave psi between 2.58298 and 2.58332, with best log SSE = 279.5991 and profiled p = 0.2209. The null log SSE was 279.8406 for both approaches. Both raw combination effects were near 0.096, well below the upper clipping threshold. A fixed starting point can therefore miss a better fit even away from saturation. These comparisons do not certify global optimality. The original LOLO artifacts remain unchanged.

### Interpreting the uncertainty measures

For the full BRCA-29 logistic fit the profile interval for psi is [1.02, 8.62]. The trajectory-block bootstrap interval spans [-1, 50]. Only the latter includes zero. These procedures make different assumptions about the residual series.

For the BRCA-29 null experiment with one mouse per arm, the original grid had 20 trials. The extended estimate in power_analysis.fpr_high_precision includes those trials in a total of 200. The fixed-scale test rejected in 100/200 trials and the profiled and F tests each rejected in 6/200. The factor of ten compares the observed fixed-scale rejection rate with the nominal 5% level. It is not a multiplier for any individual p-value. The empirical Bliss test addresses a different null.
