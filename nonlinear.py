"""Reproduce the two upper bounds and approximate the second with ordinary cycles."""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, linprog


def cycle(lo, hi, r):
    """Compare time-of-flight quadrature with a forward simulation of one cycle."""
    up = quad(lambda x: 1 / (x * (x * (1 - x) - r)), lo, hi, epsabs=1e-13)[0]
    down = np.log(hi / lo) / r
    rate = (hi - lo) / (r * (up + down))
    state = [lo, 0.0]
    durations = []
    for fraction, target in ((0, hi), (1, lo)):

        def drift(t, y, fraction=fraction):
            x = y[0]
            d = fraction * x
            return [(1 - x) * (x - d) ** 2 - r * x, d]

        def stop(t, y, target=target):
            return y[0] - target

        stop.terminal = True
        sol = solve_ivp(
            drift, (0, 100), state, events=stop, method="DOP853", rtol=1e-12, atol=1e-14
        )
        assert sol.status == 1
        durations.append(sol.t[-1])
        state = sol.y[:, -1]
    assert np.max(np.abs(np.array(durations) - [up, down])) < 1e-9
    assert abs(state[1] / sum(durations) - rate) < 1e-10
    return {
        "low": lo,
        "high": hi,
        "up": up,
        "down": down,
        "average": rate,
        "ode_average": state[1] / sum(durations),
    }


def local_mixture(x, power, r):
    """Zero-drift time allocations, solved as an LP without fixing support."""
    root = x - (r * x / (1 - x)) ** (1 / power)
    d = np.r_[np.linspace(0, x, 101), root]
    drift = (1 - x) * (x - d) ** power - r * x
    sol = linprog(
        -d, A_eq=np.vstack((np.ones_like(d), drift)), b_eq=[1.0, 0.0], method="highs"
    )
    assert sol.success
    return -sol.fun


def compare(r):
    """For the example in Appendix D, check the optimal mixture and shrinking cycles."""
    xc = brentq(lambda x: 4 * x * (1 - x) ** 3 - r, 1 / 3, 2 / 3)
    static = xc - np.sqrt(r * xc / (1 - xc))
    xm = 1 - np.sqrt(r)
    bound = xm - r / (1 - xm)
    for x in np.linspace(1 / 3, 2 / 3, 41):
        assert abs(local_mixture(x, 2, r) - x + r / (1 - x)) < 1e-8
    cycles = [cycle(xm - h, xm + h, r) for h in (0.05, 0.01, 0.001, 0.0001)]
    values = [static] + [c["average"] for c in cycles] + [bound]
    assert np.all(np.diff(values) > 0) and bound - values[-2] < 1e-7
    return {
        "x_static": xc,
        "static": static,
        "x_mixed": xm,
        "bound": bound,
        "cycles": cycles,
    }


if __name__ == "__main__":
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(compare(3 / 16), indent=2) + "\n"
    )
