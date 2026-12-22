export type Arm = "control" | "A" | "B" | "A+B";

export interface Point {
  pdx_id: string;
  treatment: Arm;
  day: number;
  observed_mm3: number;
  predicted_mm3: number;
  weighted_log_residual: number;
}

export interface Profile {
  fixed_values: number[];
  likelihood_ratio: number[];
  ci95: number[];
  threshold_chi2_95: number;
  ci_touches_grid_edge: boolean;
}

export type Growth = "logistic" | "gompertz" | "exponential";

export interface CohortFit {
  parameters: Record<string, number>;
  metrics: Record<string, number>;
  effects: Record<"e_A" | "e_B" | "e_Ac" | "eAc_eB" | "bliss_term" | "psi_eAc_eB" | "psi" | "E_AB" | "raw_E_AB" | "kill_per_day", number>;
  bounds: Record<string, "lower" | "upper" | "interior">;
  starts: { success: boolean; status: number; cost: number; nfev: number; gradient_norm: number; psi: number }[];
  psi_range: number;
  converged: boolean;
}

export interface FitCheckpoint {
  growth_model: Growth;
  joint_winner: Growth;
  joint_growth_comparison: Record<Growth, CohortFit>;
  identifiability_diagnostics: {structures:Record<string,Structure>;wide_K:CohortFit;unclipped:CohortFit};
  provenance: { git_commit: string | null; cohort_tag: string; source_sha256: string; seed: number;
    python_version: string; timestamp_utc: string; package_versions: Record<string,string>; wall_time_sec: number };
}

export type DoseRow = {
  alpha:number; psi:number; lrt_fixed_sigma_p:number; lrt_mle_sigma_p:number;
  delta_aicc_mle:number; ci_low:number; ci_high:number; profile_at_bound:boolean[];
};
type Sweep={rows:DoseRow[];tipping_points:Record<"lrt_fixed_sigma_p"|"lrt_mle_sigma_p"|"delta_aicc_mle",number[]>};
type Structure={psi:number;aicc:number;bic:number;rmse_log:number};
type Endpoint={positive:number;q_bh:number;median:number};
type WindowSummary={n:number;common_day:Record<"HSA"|"Bliss",Endpoint>;norm_auc:Record<"HSA"|"Bliss",Endpoint>};
export type Refined={completed:number;includes_original:number;counts:Record<"fixed"|"mle"|"f"|"empirical",number>};
export type Power={requested_per_cell:number;fpr_high_precision?:Refined;rows:{M:number;n:number;psi_true:number;completed:number;fixed:number;mle:number;f:number;empirical:number}[]};
export type Comparison={tag:string;label:string;psi:number;equal:number;p_mle:number;rmse:number};

export interface ResultData extends FitCheckpoint {
  dose_sweep: Record<"logistic"|"gompertz",Sweep>;
  fixed_assumption_sensitivity:{kind:string;options:Record<string,number>;psi:number;kill_per_day:number;p_mle:number}[];
  residual_diagnostics:{lag1:{median:number};durbin_watson:{median:number}};
  lolo_influence:{top3:{line:string;delta_psi:number;p_mle:number}[]};
  cv_metrics:Record<"temporal"|"cohort",Record<"free"|"null",{rmse_log:number;mae_mm3:number}>>;
  baseline_comparison:{exact:WindowSummary;interpolated:WindowSummary;mrecist:Record<Arm,Record<string,number>>};
  power_analysis?:Power;
  validation_gc:Comparison;
  n_lines:number;
  effects:{interaction_share:number;E_AB:number};
  parameters: Record<string, number>;
  trajectories: Point[];
  treatment_colors: Record<Arm, string>;
  metrics: Record<string, number>;
  summary: {
    conclusion: string;
    psi_point: number;
    psi_bootstrap_ci95: number[];
    psi_profile_ci95: number[];
    lrt_p_value: number;
    e_a: number;
    e_a_at_combo_dose: number;
    e_b: number;
    bliss_effect: number;
    fitted_combo_effect: number;
    rmse_log_volume: number;
    capacity_parameters_at_bound: number;
  };
  dose_assumption_sensitivity: {
    equal_dose_psi_point: number;
    equal_dose_lrt_p_value: number;
    equal_dose_delta_aic_bliss_minus_full: number;
    equal_dose_delta_bic_bliss_minus_full: number;
  };
  fixed_assumptions: {
    clip_combo?: boolean;
    sigma_log: number;
    kill_ceiling_per_day: number;
    mutation_per_day: number;
    initial_resistant_fraction: number;
    resistant_kill_fraction: number;
    combo_a_dose_ratio: number;
  };
  bootstrap_uncertainty: { lower_percent:number; completed_replicates: number; ci95: Record<string, number[]> };
  jacobian_uncertainty: { condition_jtj:number; ci95: Record<string, number[]>; correlation_matrix: number[][] };
  control_growth_comparison: Record<string, { aicc: number }>;
}

type State = [number, number];

export function simulate(
  initialVolume: number,
  r: number,
  capacity: number,
  effects: { a: number; b: number; psi: number },
  fixed: ResultData["fixed_assumptions"],
  arm: Arm,
  horizon = 84,
  law: Growth = "logistic",
): { day: number; volume: number }[] {
  const odds = effects.a / Math.max(1e-6, 1 - effects.a);
  const aCombo = (fixed.combo_a_dose_ratio * odds) / (1 + fixed.combo_a_dose_ratio * odds);
  const raw = arm === "control" ? 0 : arm === "A" ? effects.a : arm === "B" ? effects.b
    : aCombo + effects.b - aCombo * effects.b + effects.psi * aCombo * effects.b;
  const exposure = arm === "A+B" && fixed.clip_combo !== false ? Math.min(1, Math.max(0, raw)) : raw;
  const deriv = ([s, resistant]: State): State => {
    const total = Math.max(1e-12, s + resistant);
    const growth = law === "exponential" ? r : law === "gompertz"
      ? r * Math.log(capacity / total) : r * (1 - total / capacity);
    return [
      (growth - fixed.kill_ceiling_per_day * exposure - fixed.mutation_per_day) * s,
      (growth - fixed.resistant_kill_fraction * fixed.kill_ceiling_per_day * exposure) * resistant
        + fixed.mutation_per_day * s,
    ];
  };
  const add = (x: State, y: State, scale: number): State => [x[0] + y[0] * scale, x[1] + y[1] * scale];
  const step = 0.25;
  let state: State = [initialVolume * (1 - fixed.initial_resistant_fraction), initialVolume * fixed.initial_resistant_fraction];
  const output = [{ day: 0, volume: initialVolume }];
  for (let i = 1; i <= horizon / step; i++) {
    const k1 = deriv(state);
    const k2 = deriv(add(state, k1, step / 2));
    const k3 = deriv(add(state, k2, step / 2));
    const k4 = deriv(add(state, k3, step));
    state = [
      Math.max(0, state[0] + step * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6),
      Math.max(0, state[1] + step * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6),
    ];
    if (i % 4 === 0) output.push({ day: i * step, volume: state[0] + state[1] });
  }
  return output;
}
