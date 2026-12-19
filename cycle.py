"""Vector figures for the article. The hazel branch is constructed from Bézier paths."""

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, PathPatch, Polygon
from matplotlib.path import Path
from matplotlib.transforms import Affine2D

INK = "#173536"
PINE = "#12685F"
COPPER = "#A44C27"
LIGHT = "#D2DEDA"
GRID = "#DCE5E0"
PALE = "#F3F5EC"
FONT = {
    "font.family": ["Arial", "DejaVu Sans"],
    "font.size": 11,
    "pdf.fonttype": 42,
    "text.color": INK,
    "axes.labelcolor": INK,
    "xtick.color": INK,
    "ytick.color": INK,
}


def save(fig, folder, name):
    fig.savefig(
        folder / (name + ".pdf"), metadata={"CreationDate": None, "ModDate": None}
    )
    fig.savefig(folder / (name + ".png"), dpi=240)
    plt.close(fig)


def branch(ax):
    """Engraved leaves and fruits within the central medallion."""

    def curve(points, col, lw=1, fill="none", tr=None):
        path = Path(points, [Path.MOVETO] + [Path.CURVE4] * (len(points) - 1))
        ax.add_patch(
            PathPatch(
                path,
                edgecolor=col,
                facecolor=fill,
                lw=lw,
                capstyle="round",
                joinstyle="round",
                transform=tr or ax.transData,
            )
        )

    def leaf(x, y, angle, length, width, fill, vein):
        tr = Affine2D().rotate_deg(angle).translate(x, y) + ax.transData

        def env(t):
            return width * (np.sin(np.pi * t) ** 0.78) * (1.19 - 0.45 * t)

        ts = np.linspace(0, 1, 55)
        edge = []
        for side in [1, -1]:
            for j in range(len(ts)):
                k = j if side == 1 else len(ts) - j - 1
                t = ts[k]
                edge.append(
                    (
                        length * t,
                        side * env(t) * ([0.955, 1.02, 0.97][k % 3])
                        + 2 * np.sin(np.pi * t),
                    )
                )
        ax.add_patch(
            Polygon(edge, closed=True, fc=fill, ec=vein, lw=0.72, transform=tr)
        )
        curve(
            [(-0.5, 0), (0.3 * length, 2), (0.62 * length, 3), (length, 0)],
            vein,
            0.9,
            tr=tr,
        )
        for t in np.linspace(0.03, 0.80, 10):
            for side in [1, -1]:
                u = t + 0.165 * (1 - t * 0.42)
                v = env(u) * side * 0.94 + 2 * np.sin(np.pi * u)
                a = t * length
                b = u * length
                y0 = 2 * np.sin(np.pi * t)
                curve(
                    [(a, y0), (a + 3, y0 + side * 2), (b - 5, 0.88 * v), (b, v)],
                    vein,
                    0.48,
                    tr=tr,
                )
                for f in np.linspace(0.31, 0.83, 4):
                    xx = a + (b - a) * f
                    yy = y0 + (v - y0) * f
                    curve(
                        [
                            (xx, yy),
                            (xx + 1, yy + side * 0.4),
                            (xx + 2, yy + side * 1),
                            (xx + 3.4, yy + side * 1.3),
                        ],
                        vein,
                        0.22,
                        tr=tr,
                    )

    def nut(x, y, angle, fill):
        tr = Affine2D().rotate_deg(angle).translate(x, y) + ax.transData
        brown = "#774625"
        curve(
            [
                (-11, 5),
                (-12, -5),
                (-9, -17),
                (0, -20),
                (10, -15),
                (13, -3),
                (10, 5),
                (6, 10),
                (-7, 10),
                (-11, 5),
            ],
            brown,
            0.9,
            fill,
            tr,
        )
        for i in range(-9, 10, 2):
            curve(
                [(i, 3), (i * 1.07, -6), (i * 0.82, -13), (i * 0.35, -17)],
                brown,
                0.34,
                tr=tr,
            )
        ax.add_patch(
            Polygon(
                [
                    (-1, 12),
                    (-8, 9),
                    (-14, 3),
                    (-15, -6),
                    (-10, -1),
                    (-8, -8),
                    (-5, -3),
                    (-1, -10),
                    (1, -5),
                    (6, -8),
                    (8, 0),
                    (12, -4),
                    (11, 6),
                    (5, 10),
                ],
                fc="#99A768",
                ec="#4B633D",
                lw=0.8,
                transform=tr,
            )
        )
        for i in [-10, -7, -4, -1, 2, 5, 8]:
            curve(
                [(-1, 11), (i * 0.9, 8), (i * 0.95, 3), (i, -3)], "#4B633D", 0.45, tr=tr
            )

    curve([(-56, -41), (-32, -15), (-12, 12), (42, 40)], "#775634", 3.7)
    curve([(-56, -40), (-32, -14), (-12, 13), (42, 41)], "#C09557", 1)
    for pts in [
        [(-19, -4), (-23, 0), (-26, 6), (-28, 11)],
        [(10, 19), (10, 13), (8, 8), (7, 2)],
        [(17, 24), (19, 19), (26, 18), (34, 17)],
        [(-4, 10), (-4, 17), (-5, 22), (-8, 28)],
    ]:
        curve(pts, "#596538", 1.9)
    leaf(-28, 11, 151, 45, 16, "#C0CFA1", "#436748")
    leaf(-8, 28, 105, 44, 17, "#8BAC80", "#315942")
    leaf(28, 33, 42, 46, 16, "#B8C995", "#406044")
    leaf(33, 17, -33, 43, 16, "#6F9879", "#244F40")
    leaf(-33, -16, -165, 35, 12, "#A3BC87", "#446646")
    nut(0, -7, -24, "#CE894B")
    nut(18, -11, 18, "#E8B870")
    nut(5, -22, -8, "#DFA257")
    for x, y, angle in [(-41, -22, 30), (-12, 5, 93), (22, 30, 74)]:
        ax.add_patch(
            Ellipse((x, y), 8, 4, angle=angle, fc="#A45F35", ec="#683D26", lw=0.7)
        )


def cycle(folder):
    stages = [
        ("Ecological limits", "How much room is left for new trees?"),
        ("Strategy diversity", "How is the day divided?"),
        ("Sharing the harvest", "Who gets the nuts?"),
        ("Strategy selection", "Whom do families imitate?"),
        ("Labor allocation", "How much time goes to gathering?"),
        ("Aggregate output", "How much food in all?"),
        ("Environmental change", "How does the grove regenerate?"),
    ]
    with plt.rc_context(FONT):
        fig = plt.figure(figsize=(7.9, 4.46))
        ax = fig.add_axes(
            [0, 0, 1, 1], xlim=(-284, 284), ylim=(-145, 176), aspect="equal"
        )
        ax.axis("off")
        radius = 112

        def xy(angle, r):
            a = np.deg2rad(angle)
            return np.array([np.cos(a) * r, np.sin(a) * r])

        ax.add_patch(Circle((0, 0), 93, facecolor=PALE, edgecolor="none"))
        ax.add_patch(Circle((0, 0), 98, facecolor="none", edgecolor="#BECDBE", lw=0.6))
        branch(ax)
        ax.text(
            0,
            -62,
            "People and trees",
            fontfamily=["Georgia", "DejaVu Serif"],
            style="italic",
            ha="center",
            fontsize=12.5,
            color=PINE,
        )
        for j, (label, sub) in enumerate(stages):
            a = 90 - j * 360 / 7
            x, y = xy(a, radius)
            color = PINE if j in [0, 1, 6] else COPPER if j in [2, 3, 4] else INK
            end = a - 360 / 7 + 8
            ts = np.linspace(a - 8, end + 4, 72)
            ax.plot(*xy(ts, radius), color=color, lw=1.75, solid_capstyle="round")
            ax.add_patch(
                Polygon(
                    [
                        xy(end + 4.5, radius - 3.4),
                        xy(end, radius),
                        xy(end + 4.5, radius + 3.4),
                    ],
                    color=color,
                    lw=0.25,
                )
            )
            ax.add_patch(Circle((x, y), 11.8, fc=color, ec="none"))
            ax.text(
                x,
                y - 0.2,
                str(j + 1),
                fontsize=12.7,
                weight="bold",
                ha="center",
                va="center",
                color="white",
            )
            if j == 0:
                x, y, align = 0, 148, "center"
            else:
                sign = 1 if x > 0 else -1
                align = "left" if x > 0 else "right"
                x += sign * (29 if j in [3, 4] else 20)
            ax.text(
                x, y + 4, label, ha=align, weight="bold", fontsize=12.05, color=color
            )
            ax.text(x, y - 11, sub, ha=align, fontsize=10.55, color=INK)
        save(fig, folder, "cycle")
