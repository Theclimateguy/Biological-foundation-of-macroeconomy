"""Rebuild model examples, illustrations and tests. No inputs outside this directory."""

import json
from pathlib import Path

import numpy as np
from matplotlib.ticker import FuncFormatter
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import softmax

from cycle import COPPER, FONT, INK, PINE, cycle, plt, save


def simulate(config, x0, name, law):
    """Solve the three-dimensional tilted system including the signed food deficit."""
    e = np.array(config["e"])
    p = np.array(config["boundary"]) + config["examples"][name] * np.array(
        config["direction"]
    )
    r, w, b = (config[k] for k in ("r", "w", "b"))
    q = np.sqrt(r * (1 - w))
    v, xs, es, ys = q / r, 1 - q, 1 - r / q, 1 + r - 2 * q
    a = w / xs

    def weights(z):
        return softmax(np.log(p) + z * e)

    pi = weights(brentq(lambda z: weights(z) @ e - es, -200, 200))
    D = pi @ np.log(pi / p)

    def speed(x):
        return 1 if law == 1 else 1 - x

    def rhs(t, state):
        x, z, _ = state
        E = weights(z) @ e
        return [
            speed(x) * x * ((1 - x) * (1 - E) - r),
            b * a * (x - xs),
            ys - w - (x - w) * E,
        ]

    t = np.unique(np.r_[np.linspace(0, 80, 801), config["T"]])
    sol = solve_ivp(
        rhs,
        (0, t[-1]),
        [x0, 0.0, 0.0],
        t_eval=t,
        method="DOP853",
        rtol=2e-12,
        atol=5e-14,
    )
    assert sol.success
    x, _z, L = sol.y
    integral = quad(lambda u: 1 / (u * speed(u)), x0, xs)[0]
    prediction = (v - 1) * integral + v * D / (b * a)
    assert abs(L[-1] - prediction) < 1e-8 and abs(x[-1] - xs) < 1e-7
    return {
        "x0": x0,
        "community": name,
        "model": law,
        "mean": p @ e,
        "variance": p @ ((e - p @ e) ** 2),
        "D": D,
        "initial_stock_term": (v - 1) * integral,
        "composition_term": v * D / (b * a),
        "limit": prediction,
        "integrated": L[-1],
    }, (t, x, L)


def stylize(ax):
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0, pad=4)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dbe5e0", lw=0.7)
    for axis in [ax.yaxis, ax.xaxis]:
        axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))


def panels():
    fig, axes = plt.subplots(1, 2, figsize=(7.7, 2.96))
    fig.subplots_adjust(left=0.081, right=0.977, top=0.79, bottom=0.21, wspace=0.32)
    for ax in axes:
        stylize(ax)
    return fig, axes


def stocks(folder, r):
    fig, (a, b) = panels()
    x = np.linspace(0, 1 - r, 501)
    H = x - r * x / (1 - x)
    a.set_title(
        "A     Sustainable harvest", loc="left", fontsize=12, weight="bold", pad=12
    )
    a.fill_between(x, H, color="#deece6")
    a.plot(x, H, color=PINE, lw=2.2)
    xm = 1 - np.sqrt(r)
    a.scatter([xm], [xm * xm], s=27, color=PINE, zorder=4)
    a.text(xm, 0.346, "0.3215", ha="center", color=PINE, fontsize=10)
    a.text(0.42, 0.134, "Both groves", ha="center", color=INK, fontsize=10.8)
    a.set(
        xlim=(0, 0.83),
        ylim=(0, 0.39),
        yticks=[0, 0.1, 0.2, 0.3],
        xticks=np.arange(0, 0.81, 0.2),
        xlabel="Fraction of sites occupied",
    )
    b.set_title(
        "B     Change in R per unit of Z",
        loc="left",
        fontsize=12,
        weight="bold",
        pad=12,
    )
    b.plot(x, r / (1 - x), color=PINE, lw=2.3)
    b.axhline(r, ls=(0, (4, 2)), color=COPPER, lw=2.1)
    b.text(0.35, 0.56, "Grove I", color=PINE, weight="bold", fontsize=10.6)
    b.text(0.46, 0.045, "Grove II", color=COPPER, weight="bold", fontsize=10.6)
    b.set(
        xlim=(0, 0.83),
        ylim=(0, 1.05),
        xticks=np.arange(0, 0.81, 0.2),
        yticks=np.arange(0, 1.1, 0.25),
        xlabel="Fraction of sites occupied",
    )
    save(fig, folder, "stocks")


def paths(folder, runs):
    fig, (a, b) = panels()
    for ax, title in [
        (a, "A     Fraction of sites occupied"),
        (b, "B     Cumulative shortfall"),
    ]:
        ax.set_title(title, loc="left", fontsize=12, weight="bold", pad=14)
        ax.set(xlim=(0, 60), xticks=[0, 15, 30, 45, 60], xlabel="Calendar time")
    a.axhline(0.625, lw=1.1, color=INK, alpha=0.55)
    for law, color, style in [(1, PINE, "-"), (2, COPPER, (0, (4, 2)))]:
        t, x, L = runs[(0.4, "A", law)]
        a.plot(
            t,
            x,
            color=color,
            lw=1.9,
            ls=style,
            label=f"Grove {'I' if law == 1 else 'II'}",
        )
        b.plot(t, L, color=color, lw=1.9, ls=style)
        b.text(
            58,
            L[-1] + 0.115,
            f"{L[-1]:.3f}",
            ha="right",
            color=color,
            weight="bold",
            fontsize=10.8,
        )
    a.set(ylim=(0.22, 0.71), yticks=[0.25, 0.375, 0.5, 0.625])
    b.set(ylim=(0, 3.13), yticks=[0, 1, 2, 3])
    a.legend(ncol=2, loc="lower right", frameon=False, fontsize=9.8, columnspacing=0.9)
    save(fig, folder, "paths")


def main(base):
    config = json.loads((base / "parameters.json").read_text())
    folder = base / "figures"
    folder.mkdir(exist_ok=True)
    runs, rows = {}, []
    for x in (0.4, config["x0"]):
        for name in config["examples"]:
            for law in (1, 2):
                row, run = simulate(config, x, name, law)
                rows.append(row)
                runs[x, name, law] = run
    (base / "results.json").write_text(json.dumps(rows, indent=2) + "\n")
    cycle(folder)
    with plt.rc_context(FONT):
        stocks(folder, config["r"])
        paths(folder, runs)


if __name__ == "__main__":
    main(Path(__file__).resolve().parent)
