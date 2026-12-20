"""Reproduce Theorems 3–4, Table 2 and the capacity thresholds.

Run python policy.py for JSON on stdout. A positive floor applies from time
zero, so the initial stock must already be at or above it. A zero floor
denotes the unconstrained case. No external data or packages are required.
"""

import json
from math import isclose, sqrt
from pathlib import Path
from random import Random


def policy(r, w, low, high, floor=0.0):
    """Optimal constant effort and long-run flows, or None if infeasible."""
    if not (0 < r < 1 and 0 < w < 1 - r and 0 <= low <= high <= 1 and 0 <= floor < 1):
        raise ValueError("Invalid regeneration, fishing, effort or stock bounds")
    q = sqrt(r * (1 - w))
    target = 1 - r / q
    cap = 1 - r / (1 - floor)
    if floor > 0 and low > cap and not isclose(low, cap, abs_tol=1e-14, rel_tol=0):
        return None
    upper = min(high, max(low, cap)) if floor > 0 else high
    effort = min(max(target, low), upper)
    stock = 1 - r / (1 - effort) if effort < 1 - r else 0.0
    flow = w + (stock - w) * effort
    loss = 1 + r - 2 * q - flow
    if effort < 1 - r:
        loss = (1 - w) * (effort - target) ** 2 / (1 - effort)
        assert isclose(flow + loss, 1 + r - 2 * q, abs_tol=1e-12)
    return dict(effort=effort, stock=stock, food=flow, loss=loss)


def separation_residual(x, r, w, eta=0.0):
    """Theorem 3 at gamma=v, with Appendix C's perturbation of S."""
    q = sqrt(r * (1 - w))
    target, effort, gamma = 1 - q, 1 - r / q, q / r
    share = 1 - r / (1 - x) + eta * (x - target) ** 2
    return (x - w - gamma * (x - target)) * (effort - share) - effort * (x - target)


def examples(config):
    """Table 2, the no-floor comparison and two binding capacity thresholds."""
    r, w = config["r"], config["w"]
    rare, next_low, *_, high = config["e"]
    floor = 0.55
    cases = [(rare, 0), (next_low, 0), (rare, floor), (next_low, floor), (rare, 0.7)]
    rows = [
        dict(low=low, high=high, floor=c, optimum=policy(r, w, low, high, c))
        for low, c in cases
    ]
    full, lost = (row["optimum"] for row in rows[:2])
    cap = 1 - r / (1 - floor)
    return {
        "table2": rows,
        "food_loss_fraction": 1 - lost["food"] / full["food"],
        "stock_loss_fraction": 1 - lost["stock"] / full["stock"],
        "capacity_for_floor": (next_low - cap) / (next_low - rare),
        "capacity_for_optimum": (next_low - full["effort"]) / (next_low - rare),
    }


def check(config, draws=2000, seed=5467):
    """Check the published calibration and compare stationary policies on grids."""
    values = examples(config)
    expected = [(0.5, 0.625), (0.6, 0.53125), (0.5, 0.625), None, (0.375, 0.7)]
    for row, target in zip(values["table2"], expected, strict=True):
        result = row["optimum"]
        if target is None:
            assert result is None
        else:
            assert isclose(result["effort"], target[0])
            assert isclose(result["stock"], target[1])
    assert isclose(values["food_loss_fraction"], 3 / 70)
    assert isclose(values["stock_loss_fraction"], 0.15)
    assert isclose(values["capacity_for_floor"], 1 / 30)
    assert isclose(values["capacity_for_optimum"], 1 / 5)
    assert policy(0.25, 0.2, 0.75, 1)["stock"] == 0
    assert policy(0.25, 0.2, 1, 1)["food"] == 0
    assert policy(0.25, 0.2, 0.5, 1, 0.5)["stock"] == 0.5
    rng = Random(seed)
    for _ in range(draws):
        r = rng.uniform(0.03, 0.8)
        w = rng.uniform(0.01, 0.99) * (1 - r)
        low, high = sorted([rng.random(), rng.random()])
        floor = rng.choice([0, rng.random()])
        result = policy(r, w, low, high, floor)
        if result is not None:
            assert result["stock"] >= floor - 1e-12
            assert low <= result["effort"] <= high
        for j in range(201):
            effort = low + (high - low) * j / 200
            stock = max(0, 1 - r / (1 - effort))
            if stock >= floor:
                assert result and w + (stock - w) * effort <= result["food"] + 1e-12
        x = rng.uniform(0.05, 0.95)
        q = sqrt(r * (1 - w))
        assert abs(separation_residual(x, r, w)) < 1e-12
        expected_error = -0.1 * (q / r - 1) * (1 - x) * (x - 1 + q) ** 2
        assert isclose(separation_residual(x, r, w, 0.1), expected_error, abs_tol=1e-12)
    return values


if __name__ == "__main__":
    parameters = json.loads(Path(__file__).with_name("parameters.json").read_text())
    print(json.dumps(check(parameters), indent=2))
