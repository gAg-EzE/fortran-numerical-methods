"""Plot the output of the Fortran ODE program (reads results/*.dat, writes figures/*.png)."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RESULTS, FIGURES = Path("results"), Path("figures")
FIGURES.mkdir(exist_ok=True)
PROBLEMS = {1: r"$u' = 1 + 2tu,\ u(0)=0$", 2: r"$u' = -2tu^2,\ u(0)=1$"}
METHODS = {"euler": "Euler", "heun": "Heun"}


def plot_solutions():
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for ax, (p, title) in zip(axes, PROBLEMS.items()):
        for name, label in METHODS.items():
            t, u, exact = np.loadtxt(RESULTS / f"{name}_{p}.dat", unpack=True)
            ax.plot(t, u, "o-", markersize=4, label=f"{label}, h = 0.1")
        ax.plot(t, exact, "k--", label="exact")
        ax.set_title(title); ax.set_xlabel("t"); ax.set_ylabel("u")
        ax.grid(alpha=0.3); ax.legend()
    fig.tight_layout()
    fig.savefig(FIGURES / "ode_solutions.png", dpi=200)
    plt.close(fig)


def plot_convergence():
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for ax, (p, title) in zip(axes, PROBLEMS.items()):
        for name, label, order in (("euler", "Euler", 1), ("heun", "Heun", 2)):
            h, _, err = np.loadtxt(RESULTS / f"error_{name}_{p}.dat", unpack=True)
            ax.loglog(h, err, "o-", label=label)
            ax.loglog(h, err[-1] * (h / h[-1]) ** order, "k:", linewidth=1)
            ax.annotate(f"slope {order}", (h[3], err[-1] * (h[3] / h[-1]) ** order),
                        textcoords="offset points", xytext=(6, 4), fontsize=8)
        ax.set_title(title); ax.set_xlabel("h"); ax.set_ylabel("max |u - u_exact|")
        ax.grid(True, which="both", alpha=0.3); ax.legend()
    fig.tight_layout()
    fig.savefig(FIGURES / "ode_convergence.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    plot_solutions()
    plot_convergence()
    print("Wrote figures/ode_solutions.png and figures/ode_convergence.png")
