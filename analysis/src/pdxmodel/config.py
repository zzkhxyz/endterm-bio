"""Fixed modeling assumptions and numerical settings in one place."""

from dataclasses import dataclass


@dataclass(frozen=True)
class ModelConfig:
    """Assumptions fixed because one mouse per PDX-treatment arm limits identification."""

    clip_combo: bool = True
    wide_capacity: tuple[float, float] = (0.5, 50.0)
    wide_interaction: tuple[float, float] = (-1.0, 200.0)
    bound_tolerance: float = 1e-5
    start_radius: float = 0.25
    alpha_grid: tuple[float, ...] = (0.30, *(i / 100 for i in range(40, 101, 5)), 1.20)
    oat: tuple[tuple[str, tuple[float, ...]], ...] = (
        ("kill_ceiling_per_day", (0.125, 0.25, 0.50)),
        ("mutation_per_day", (0.0001, 0.001, 0.01)),
        ("resistant_kill_fraction", (0.01, 0.05, 0.20)),
        ("initial_resistant_fraction", (0.005, 0.02, 0.10)),
        ("sigma_log", (0.10, 0.15, 0.25)),
    )
    horizon_fraction: float = 0.65
    folds: int = 5
    alpha_level: float = 0.05
    growth_laws: tuple[str, ...] = ("gompertz", "logistic", "exponential")
    seed: int = 42
    sigma_log: float = 0.15
    kill_ceiling_per_day: float = 0.25
    mutation_per_day: float = 0.001
    initial_resistant_fraction: float = 0.02
    resistant_kill_fraction: float = 0.05
    combo_a_dose_ratio: float = 0.6
    rtol: float = 1e-7
    atol: float = 1e-9
    growth_rate_bounds: tuple[float, float] = (0.001, 0.25)
    carrying_capacity_1000_bounds: tuple[float, float] = (1.5, 10.0)
    drug_effect_bounds: tuple[float, float] = (0.001, 0.999)
    interaction_bounds: tuple[float, float] = (-1.0, 50.0)
    de_popsize: int = 8
    de_maxiter: int = 30
    de_tol: float = 0.01
    power_lines: tuple[int, ...] = (10, 20, 29, 40)
    power_mice: tuple[int, ...] = (1, 3, 5)
    power_psi: tuple[float, ...] = (0.0, 2.0, 5.0, 10.0)
    power_replicates: int = 20
    bootstrap_replicates: int = 200
    profile_grid_points: int = 17


CONFIG = ModelConfig()
