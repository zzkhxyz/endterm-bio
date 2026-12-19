"""Check the independently extended null without executing simulations in CI."""

import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest
from pdxmodel.config import CONFIG
from pdxmodel.simulation import grid


def test_null_precision():
    path = Path(__file__).resolve().parents[1] / "outputs/cohorts/brca29.json"
    result = json.loads(path.read_text(encoding="utf8"))
    power = result["power_analysis"]
    high = power["fpr_high_precision"]
    cells = grid(result["effects"]["psi"])
    assert len(power["rows"]) == len(cells) == high["stride"]
    assert all(x["completed"] == CONFIG.power_replicates for x in power["rows"])
    assert cells[high["first_id"]] == (result["n_lines"], 1, 0)
    assert high["completed"] == 200
    assert high["includes_original"] == CONFIG.power_replicates
    for k, successes in high["counts"].items():
        assert successes / high["completed"] == high[k]
        expected = binomtest(successes, high["completed"]).proportion_ci(method="wilson")
        assert np.allclose(expected, high["ci95"][k])
    i = high["first_id"] + high["stride"] * (high["completed"] - 1)
    direct = np.random.SeedSequence(CONFIG.seed, spawn_key=(i,))
    original = np.random.SeedSequence(CONFIG.seed).spawn(i + 1)[i]
    assert np.array_equal(direct.generate_state(4), original.generate_state(4))
