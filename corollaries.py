"""Reproduce the six corollaries and Tables 3 and C1.

Run python corollaries.py > corollaries.json with the project dependencies.
Examples use the paper's calibration. The analytic functions accept other inputs.
All time quantities are in model days. Positive changes equal restricted minus
full consumption in the sharing experiment and A minus B in the horizon test.
"""

import json
from math import isclose, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import logsumexp, softmax

from policy import policy


def trajectory(counts, grove, horizon, max_step):
    """Direct frequency ODE and independent quadrature of food gaps."""
    efforts = np.array([0.1, 0.6, 0.7, 0.9])
    p0 = np.array(counts, dtype=float) / 1000
    r, w, b, a = 3 / 16, 0.25, 4.0, 0.4
    x0, target, output = 0.4, 0.625, 0.4375

    def rhs(t, y):
        x, p = y[0], y[1:]
        mean = p @ efforts
        h = 1 if grove == 1 else 1 - x
        drift = h * x * ((1 - x) * (1 - mean) - r)
        return np.r_[drift, b * p * (efforts - mean) * (a * x - w)]

    def gap(t, y):
        return output - (w + (y[0] - w) * (y[1:] @ efforts))

    sol = solve_ivp(
        rhs,
        [0, horizon],
        np.r_[x0, p0],
        dense_output=True,
        events=gap,
        method="DOP853",
        rtol=2e-13,
        atol=2e-15,
        max_step=max_step,
    )
    assert sol.success and np.min(sol.y[1:]) > 0
    assert np.max(abs(np.sum(sol.y[1:], axis=0) - 1)) < 1e-10

    def integral(stop, positive=False, discount=0):
        def integrand(t):
            f = gap(t, sol.sol(t))
            return np.exp(-discount * t) * (max(0.0, f) if positive else f)

        points = [
            t
            for t in sol.t_events[0]
            if t < stop and abs(sol.sol(t)[0] - target) > 1e-10
        ]
        return quad(
            integrand, 0, stop, points=points, epsabs=1e-10, epsrel=1e-10, limit=300
        )[0]

    z = brentq(lambda z: softmax(np.log(p0) + z * efforts) @ efforts - 0.5, -200, 200)
    entropy = 0.5 * z - logsumexp(np.log(p0) + z * efforts)
    stock_term = np.log(target / x0)
    if grove == 2:
        stock_term += np.log((1 - x0) / (1 - target))
    exact = stock_term + 1.25 * entropy
    assert abs(integral(horizon) - exact) < 1e-8
    return {
        "signed_T5": integral(5),
        "signed_T10": integral(10),
        "signed_T20": integral(20),
        "signed_T60": integral(60),
        "signed_infty": exact,
        "deficit_only": integral(horizon, True),
        "discounted_signed": integral(horizon, discount=0.05),
    }


def differences(horizon, max_step):
    """Compare the published schedules at alternative horizons."""
    gaps = {}
    for grove in (1, 2):
        A, B = [
            trajectory(counts, grove, horizon, max_step)
            for counts in [(1, 410, 180, 409), (21, 90, 580, 309)]
        ]
        gaps[str(grove)] = {k: float(A[k] - B[k]) for k in A}
    return gaps


def policy_checks():
    """Baseline and a relaxation allowing unused gathering time."""
    c, r, w, x0 = 0.55, 3 / 16, 0.25, 0.4
    limit = 1 - r / (1 - c)
    lo = 0.6
    restricted = (1 - r / (1 - lo)) * lo + w * (1 - lo)
    assert isclose(restricted, 0.41875) and lo > limit
    # Use at most 0.6 for gathering and keep fishing time at 0.4.
    idle = lo - limit
    flow = c * limit + w * (1 - lo)
    assert isclose(idle, 1 / 60) and flow > restricted
    x_best = 1 - sqrt(r)
    assert c < x_best < lo
    idle_best = x_best**2 + w * (1 - lo)
    out = {
        "restricted_food": restricted,
        "effort_at_floor": limit,
        "idle_fraction_at_floor": idle,
        "food_at_floor_with_idle": flow,
        "best_stock_with_idle": x_best,
        "best_food_with_idle": idle_best,
        "full_day_loss_pct": 100 * (1 - restricted / 0.4375),
        "idle_loss_pct": 100 * (1 - idle_best / 0.4375),
    }
    for name, h in [("I", lambda x: 1), ("II", lambda x: 1 - x)]:
        out["initial_drift_at_floor_" + name] = h(c) * c * ((1 - c) * (1 - 0.7402) - r)
        out["fastest_recovery_" + name] = recovery_time(r, 0.1, x0, c, h)
        assert recovery_time(r, 0.6 - 0.5 / 30, x0, c, h) is None
        assert recovery_time(r, 0.6, x0, c, h) is None
        assert recovery_time(r, 0.58, x0, c, h) > out["fastest_recovery_" + name]
    assert isclose(c * limit + w * 0.4, 101 / 240)
    assert isclose(1 - r / (1 - x_best), x_best)
    grid = np.linspace(0.55, 0.99, 10001)
    assert np.max(grid - r * grid / (1 - grid) + w * 0.4) <= idle_best + 1e-12
    return out


def check_criterion():
    """Test the scope of (9) with a negative coefficient."""
    x = np.linspace(0.55, 0.7, 401)
    X, w, e, gamma = 0.625, 0.25, 0.5, -1.0
    C = x - w - gamma * (x - X)
    S = e - e * (x - X) / C
    assert np.all((S > 0) & (S < 1)) and np.all(C > 0)
    assert np.max(abs(C * (e - S) - e * (x - X))) < 1e-14
    gap = (X - w) * e - (x - w) * S
    assert np.max(abs(gap - gamma * e * (x - X) ** 2 / C)) < 1e-14
    assert np.all(gap[x != X] < 0)
    return {"target": w + (X - w) * e, "other": float(w + (x[-1] - w) * S[-1])}


def adoption_time(eps, grove, threshold=0.10):
    """First time that the rare schedule reaches a fixed share in Table 1."""
    if not 0 < eps < min(threshold, 0.026625) or not threshold < 0.2:
        raise ValueError("Use the Table 1 family with eps < threshold < .2")
    effort = np.array([0.1, 0.6, 0.7, 0.9])
    initial = np.array([0.0, 0.426, 0.160, 0.414]) + eps * np.array([1.0, -16, 20, -5])
    logp = np.log(initial)

    def rhs(t, y):
        x, z, _ = y
        E = softmax(logp + z * effort) @ effort
        h = 1 if grove == 1 else 1 - x
        return [
            h * x * ((1 - x) * (1 - E) - 3 / 16),
            1.6 * (x - 0.625),
            0.4375 - 0.25 - (x - 0.25) * E,
        ]

    def hit(t, y):
        return softmax(logp + y[1] * effort)[0] - threshold

    hit.terminal = True
    sol = solve_ivp(
        rhs,
        (0, 5000),
        [0.4, 0.0, 0.0],
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
        events=hit,
        max_step=1.0,
    )
    assert sol.status == 1
    return {"days": float(sol.t[-1]), "signed_loss": float(sol.y[2, -1])}


def scaling():
    """As eps tends to zero, the slope per log unit approaches 40/3."""
    out = {}
    for grove in (1, 2):
        run = {
            eps: adoption_time(eps, grove)
            for eps in (0.021, 0.001, 1e-6, 1e-10, 1e-20, 1e-30, 1e-60, 1e-90)
        }
        slope = (run[1e-30]["days"] - run[1e-20]["days"]) / np.log(1e10)
        loss = (run[1e-30]["signed_loss"] - run[1e-20]["signed_loss"]) / np.log(1e10)
        early = {"time_slope": slope, "loss_slope": loss}
        slope = (run[1e-90]["days"] - run[1e-60]["days"]) / np.log(1e30)
        loss = (run[1e-90]["signed_loss"] - run[1e-60]["signed_loss"]) / np.log(1e30)
        assert isclose(slope, 40 / 3, rel_tol=1e-7)
        assert isclose(loss, 1 / 4, rel_tol=1e-7)
        out[grove] = {
            "observations": run,
            "slope_20_30": early,
            "slope_60_90": {"time_slope": slope, "loss_slope": loss},
        }
        target_days = (24.60, 6.56) if grove == 1 else (23.27, 6.73)
        assert (
            tuple(round(run[eps]["days"], 2) for eps in (0.001, 0.021)) == target_days
        )
    return out


def sharing_sensitivity():
    """Consumption under imitation with and without the rare schedule."""
    r, w = 3 / 16, 0.25
    efforts = np.array([0.1, 0.6, 0.7, 0.9])

    def simulate(a, eps, grove, expected_stock, expected_food):
        weights = np.array([0.0, 0.426, 0.160, 0.414]) + eps * np.array(
            [1.0, -16, 20, -5]
        )
        active = weights > 0
        logp = np.log(weights[active])
        e = efforts[active]

        def rhs(t, y):
            x, z, _total = y
            E = softmax(logp + z * e) @ e
            h = 1.0 if grove == 1 else 1 - x
            return [h * x * ((1 - x) * (1 - E) - r), 4 * (a * x - w), w + (x - w) * E]

        sol = solve_ivp(
            rhs,
            (0.0, 2000.0),
            [0.4, 0.0, 0.0],
            method="DOP853",
            rtol=2e-12,
            atol=1e-14,
            max_step=2.0,
        )
        assert sol.success
        x, z, total = sol.y[:, -1]
        terminal = rhs(2000.0, [x, z, total])[2]
        assert abs(x - expected_stock) < 1e-9 and abs(terminal - expected_food) < 1e-9
        return {"stock": x, "food": terminal, "mean_2000": total / 2000}

    data = {}
    for a in (1 / 3, 5 / 14, 0.38, 0.4, 0.42):
        analytic = sharing_change(r, w, 0.1, 0.6, a)
        X = w / a
        E = 1 - r / (1 - X)
        assert 0.1 < E < 0.6
        Y = w + (X - w) * E
        result = {
            "a": a,
            "cutoff": analytic["cutoff_retention"],
            "stock_full": X,
            "effort_full": E,
            "food_full": Y,
            "stock_restricted": 17 / 32,
            "food_restricted": 0.41875,
            "change_after_removal": 0.41875 - Y,
        }
        assert isclose(0.4375 - Y, (X - 0.625) ** 2 / (1 - X), abs_tol=1e-14)
        for grove in (1, 2):
            result["grove_" + str(grove)] = {
                "full": simulate(a, 0.001, grove, X, Y),
                "restricted": simulate(a, 0.0, grove, 17 / 32, 0.41875),
            }
        data[str(a)] = result
    return data


def diffusion_constants(r, w, b, e1, low):
    """Corollary 3. Return invasion rate, loss per day and logarithmic slopes."""
    q = sqrt(r * (1 - w))
    target_x, target_e = 1 - q, 1 - r / q
    if not (0 < r < 1 and 0 < w < 1 - r and b > 0 and 0 <= e1 < target_e < low < 1 - r):
        raise ValueError("Need e1 < optimal effort < surviving minimum < 1-r")
    a = w / target_x
    xb = 1 - r / (1 - low)
    g = b * a * (low - e1) * (target_x - xb)
    delta = (target_x - xb) ** 2 / (1 - xb)
    alpha = (low - target_e) / (low - e1)
    slope = q / r * alpha / (b * a)
    assert isclose(slope, delta / g, rel_tol=2e-10, abs_tol=1e-13)
    return {
        "growth": g,
        "daily_loss": delta,
        "min_share": alpha,
        "time_slope": 1 / g,
        "loss_slope": slope,
    }


def sharing_change(r, w, e1, low, a):
    """Corollary 4. Restricted minus full consumption under imitation."""
    if not (0 < r < 1 and 0 < w < 1 - r and w < a <= 1):
        raise ValueError("Need 0 < w < 1-r and w < a <= 1")
    X = w / a
    E = 1 - r / (1 - X)
    target = 1 - sqrt(r / (1 - w))
    if not (0 <= e1 < E < low < 1 - r and target < low):
        raise ValueError("Sharing comparison is outside its interior regime")
    xb = 1 - r / (1 - low)
    threshold = w + (1 - w) * low
    direct = (xb - w) * low - (X - w) * E
    predicted = (X - xb) * (X - threshold) / (1 - X)
    assert isclose(predicted, direct, abs_tol=1e-12)
    return {
        "stock_full": X,
        "stock_restricted": xb,
        "cutoff_stock": threshold,
        "cutoff_retention": w / threshold,
        "change": direct,
    }


def recovery_time(r, low, x0, floor, speed):
    """Corollary 5. Return None if no path reaches the target in finite time."""
    if not (0 < r < 1 and 0 <= low <= 1 and 0 < x0 < floor < 1):
        raise ValueError("Need 0 < initial stock < target < 1")
    cap = 1 - r / (1 - floor)
    if low >= cap or isclose(low, cap, rel_tol=0, abs_tol=1e-14):
        return None
    return quad(lambda x: 1 / (speed(x) * x * ((1 - x) * (1 - low) - r)), x0, floor)[0]


def additional_checks(draws=2000, seed=21012):
    """Test both signs of the institutional effect and the KL coefficient."""
    rng = np.random.default_rng(seed)
    positive = 0
    eligible = 0
    for _ in range(draws):
        r = rng.uniform(0.04, 0.6)
        w = rng.uniform(0.04, 0.9) * (1 - r)
        target = 1 - sqrt(r / (1 - w))
        low = target + (1 - r - target) * rng.uniform(0.01, 0.99)
        e1 = target * rng.uniform(0.01, 0.99)
        diffusion_constants(r, w, rng.uniform(0.15, 6), e1, low)
        E = rng.uniform(e1, low)
        a = w / (1 - r / (1 - E))
        if a <= 1:
            eligible += 1
            result = sharing_change(r, w, e1, low, a)
            assert (result["change"] > 0) == (a < result["cutoff_retention"])
            positive += int(result["change"] > 0)
        # The stationary gap in Corollary 1 for both signs, including zero.
        X = 1 - sqrt(r * (1 - w))
        gamma = rng.choice([-1.0, 0.0, 1.0, 3.0])
        P = X + rng.uniform(-0.1, 0.1) * (X - w)
        C = P - w - gamma * (P - X)
        S = target - target * (P - X) / C
        assert isclose(
            target * (X - w) - (P - w) * S,
            target * gamma * (P - X) ** 2 / C,
            abs_tol=1e-12,
        )
    assert 0 < positive < eligible
    return {
        "draws": draws,
        "seed": seed,
        "sharing_cases": eligible,
        "removal_raises_food": positive,
    }


def check_orbits():
    """Check derivative equivalence along a tilted path and a first integral."""
    efforts = np.array([0.1, 0.6, 0.7, 0.9])
    pi = np.array([0.3, 0.3, 0.25, 0.15])
    p0 = np.array([0.021, 0.09, 0.58, 0.309])
    e = pi @ efforts
    orthogonal = np.array([1.0, -16.0, 20.0, -5.0])
    for z in np.linspace(-12, 12, 101):
        p = softmax(np.log(p0) + z * efforts)
        field = p * (efforts - p @ efforts)
        assert abs(orthogonal @ (np.log(p) - np.log(p0))) < 1e-12
        for multiplier in [0.0, 0.5, 2.0]:
            gradient = (
                -multiplier * pi + 2 * (orthogonal @ np.log(p / pi)) * orthogonal
            ) / p
            assert abs(gradient @ field - multiplier * (p @ efforts - e)) < 1e-10


def survivor_checks():
    """Imitation with a positive limiting stock and in the depletion region."""
    outcomes = []
    for low in [0.6, 0.8125, 0.9]:
        e = np.array([low, 1.0])

        def rhs(t, y, e=e):
            x, z = y
            E = softmax(z * e) @ e
            return [x * ((1 - x) * (1 - E) - 3 / 16), 1.6 * (x - 0.625)]

        sol = solve_ivp(
            rhs,
            (0, 2000),
            [0.4, 0],
            method="DOP853",
            rtol=1e-11,
            atol=1e-14,
            max_step=1.0,
        )
        assert sol.success
        x, z = sol.y[:, -1]
        E = softmax(z * e) @ e
        assert abs(E - low) < 1e-10
        long_run = policy(3 / 16, 0.25, low, 1.0)
        assert abs(x - long_run["stock"]) < (0.003 if low == 0.8125 else 1e-9)
        outcomes.append(
            {
                "low": low,
                "stock_2000": x,
                "effort_2000": E,
                "food_2000": 0.25 + (x - 0.25) * E,
                "limit": long_run["food"],
            }
        )
    return outcomes


def main():
    config = json.loads(Path(__file__).with_name("parameters.json").read_text())
    assert [
        config[k] for k in ("r", "w", "b", "e", "boundary", "direction", "examples")
    ] == [
        3 / 16,
        0.25,
        4,
        [0.1, 0.6, 0.7, 0.9],
        [0, 0.426, 0.16, 0.414],
        [1, -16, 20, -5],
        {"A": 0.001, "B": 0.021},
    ]
    check_orbits()
    benchmark = diffusion_constants(3 / 16, 0.25, 4, 0.1, 0.6)
    assert isclose(benchmark["daily_loss"], 3 / 160)
    assert isclose(benchmark["time_slope"], 40 / 3)
    assert isclose(benchmark["loss_slope"], 0.25)
    assert isclose(
        sharing_change(3 / 16, 0.25, 0.1, 0.6, 5 / 14)["change"], 0, abs_tol=1e-14
    )
    short, long = differences(450, 0.5), differences(600, 0.25)
    error = max(abs(short[g][k] - long[g][k]) for g in short for k in short[g])
    assert error < 1e-8
    for g, targets in zip(
        ("1", "2"),
        [
            (0.000974, 0.349312, 0.835046, 0.840855, 0.823232, 0.288219),
            (-0.000389, 0.149150, 0.895667, 0.840855, 0.725992, 0.198322),
        ],
        strict=True,
    ):
        metrics = [
            "signed_T5",
            "signed_T20",
            "signed_T60",
            "signed_infty",
            "deficit_only",
            "discounted_signed",
        ]
        assert all(
            round(long[g][key], 6) == val
            for key, val in zip(metrics, targets, strict=True)
        )
    print(
        json.dumps(
            {
                "gaps": long,
                "horizon_and_step_sensitivity": error,
                "policy": policy_checks(),
                "gamma_minus_one": check_criterion(),
                "diffusion": benchmark,
                "survivors": survivor_checks(),
                "checks": additional_checks(),
                "adoption": scaling(),
                "sharing": sharing_sensitivity(),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
