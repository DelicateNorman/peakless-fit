"""Squared error of the three-mode certificate (illustration only)."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

lam = np.array([1, 14, 100])
p = np.array([2, 69, 129]) / 200
m = -np.diff(np.diff(np.log(lam[:, None] + lam[None, :]), axis=0), axis=1)
true = np.log(300 / 299)
roots = [true, 0.03890236011858, 0.36377966296158, 0.42456404080379, 0.60769454668090]


def cdf(w):
    weights = p * (0.2 + np.exp(-np.array(w)[..., None] * lam))
    return np.cumsum(weights / weights.sum(axis=-1, keepdims=True), axis=-1)[..., :-1]


def E(w):
    v = cdf(w) - cdf(true)
    return ((v @ m) * v).sum(axis=-1)


navy, teal, rust, gray = "#162f4c", "#056457", "#ad4418", "#465f71"
fig = plt.figure(figsize=(10, 5.3))


def txt(x, y, s, fs=11, c=navy, b=False):
    fig.text(
        x, y, s, fontsize=fs, va="top", color=c, fontweight="bold" if b else "normal"
    )


txt(0.055, 0.95, "One true waiting time, two false minima", 19, navy, True)
txt(
    0.055,
    0.857,
    "Two forward strain steps   /   Relaxation rates: 1, 14, 100 per second   /   Exact response",
    11,
    gray,
)
for j in range(2):
    x = [0.085, 0.59][j]
    ax = fig.add_axes([x, 0.226, [0.40, 0.355][j], 0.475])
    if j == 0:
        txt(x, 0.762, "A    Full fit", 12, navy, True)
        w = np.geomspace(0.0005, 4, 1000)
        ax.set_xscale("log")
        ax.axvspan(0.335, 0.665, color="#feeadc")
        ax.set_ylim(-0.002, 0.065)
        ax.set_xlim(w[0], w[-1])
        ax.set_ylabel("Squared error", color=gray)
        ax.scatter(true, 0, s=44, c=teal, zorder=4)
        ax.text(0.00076, 0.009, "True wait\n0.00334 s", color=teal)
    else:
        txt(x, 0.762, "B    Magnified error × 1,000", 12, navy, True)
        w = np.linspace(0.335, 0.665, 1000)
        ax.set_xlim(w[0], w[-1])
        ax.set_ylim(1.083, 1.104)
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.text(0.344, 1.094, "0.364 s", color=rust)
        ax.text(0.573, 1.096, "0.608 s", color=rust)
    ax.plot(w, E(w) * 1000**j, c=navy, lw=2)
    ax.scatter(roots[2::2], E(roots[2::2]) * 1000**j, s=37, c=rust, zorder=4)
    ax.spines[:].set_visible(False)
    ax.grid(axis="y", alpha=0.2)
    ax.set_xlabel("Trial wait (seconds)", color=gray, labelpad=7)
    ax.tick_params(colors=gray)
txt(
    0.055,
    0.061,
    "Each decade of post-step time receives equal weight. Only the minimum marked in green has zero error.",
    10,
    gray,
)
fig.savefig("waits.png", dpi=190)
