"""Check the new formula in the original family coordinates, independently of figures.py."""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import softmax


def verify(p0, e, w, r, b, x0, speed, horizon):
    """Direct imitation with pairwise transfers. W is recovered separately by quadrature."""
    q = np.sqrt(r * (1 - w))
    a = w / (1 - q)
    E_target = 1 - r / q
    X = 1 - q
    v = q / r
    z = brentq(lambda s: e @ softmax(np.log(p0) + s * e) - E_target, -300, 300)
    pi = softmax(np.log(p0) + z * e)
    entropy = pi @ np.log(pi / p0)

    def equations(t, y):
        x, p = y[0], y[1:-1]
        E = e @ p
        c = w * (1 - e) + a * x * e + (1 - a) * x * E
        flow = b * np.outer(p, p) * np.maximum(c[:, None] - c[None, :], 0)
        dp = flow.sum(axis=1) - flow.sum(axis=0)
        return np.r_[
            speed(x) * ((1 - x) * (x - x * E) - r * x), dp, 1 + r - 2 * q - p @ c
        ]

    check = np.unique(np.r_[0, 0.1, 1, 5, 20, 80, horizon])
    sol = solve_ivp(
        equations,
        (0, horizon),
        np.r_[x0, p0, 0],
        t_eval=check,
        method="DOP853",
        rtol=2e-12,
        atol=1e-14,
    )
    assert sol.success
    x, p, L = sol.y[0], sol.y[1:-1], sol.y[-1]
    assert np.min(p) > 0 and np.max(abs(p.sum(axis=0) - 1)) < 1e-10

    def W(u):
        return (v - 1) * quad(lambda y: 1 / (y * speed(y)), x0, u, epsabs=1e-12)[0]

    D = pi @ np.log(pi[:, None] / p)
    rhs = np.array([W(u) for u in x]) + v * (entropy - D) / (b * a)
    err = np.max(abs(rhs - L))
    assert err < 2e-8
    return L[-1], err, W(X) + v * entropy / (b * a)


def audit(directory):
    ref = json.loads((directory / "results.json").read_text())
    e = np.array([0.1, 0.6, 0.7, 0.9])
    profiles = {
        "A": np.array([1, 410, 180, 409]) / 1000,
        "B": np.array([21, 90, 580, 309]) / 1000,
    }
    speeds = [
        lambda x: 1,
        lambda x: 1 - x,
        lambda x: 0.6 + 0.2 * np.cos(3 * x),
        lambda x: 0.75 * x + 0.1,
    ]
    rows = []
    for item in ref:
        n, i = item["community"], item["model"]
        L, err, limit = verify(
            profiles[n], e, 0.25, 3 / 16, 4, item["x0"], speeds[i - 1], 600
        )
        assert max(abs(limit - item["limit"]), abs(L - limit)) < 1e-8
        rows.append(
            {
                "name": n,
                "model": i,
                "x0": item["x0"],
                "direct": L,
                "limit": limit,
                "error": err,
            }
        )
    rng = np.random.default_rng(19122026)
    deviations = []
    for i in range(32):
        w = rng.uniform(0.15, 0.42)
        r = (1 - w) * rng.uniform(0.12, 0.7)
        _, err, _ = verify(
            rng.dirichlet(np.ones(5)),
            np.array([0, 0.25, 0.5, 0.75, 1]),
            w,
            r,
            rng.uniform(0.6, 5),
            rng.uniform(0.16, 0.89),
            speeds[i % 4],
            120,
        )
        deviations.append(err)
    # Two communities, four rates at a common baseline. No fitted constants.
    gap = []
    for speed in speeds:
        a, b = [
            verify(p, e, 0.25, 3 / 16, 4, 0.4, speed, 900)[0] for p in profiles.values()
        ]
        gap.append(a - b)
    assert np.ptp(gap) < 1e-8
    return {
        "examples": rows,
        "random_checks": len(deviations),
        "max_finite_error": max(deviations),
        "four_gaps": gap,
    }


if __name__ == "__main__":
    from policy import check

    base = Path(__file__).resolve().parent
    check(json.loads((base / "parameters.json").read_text()))
    (base / "audit.json").write_text(json.dumps(audit(base), indent=2) + "\n")
