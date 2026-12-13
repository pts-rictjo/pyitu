"""Reproduce the two classic specific-attenuation plots in ITU-R P.676-13.

Outputs Figure 1 (1--1000 GHz, standard and dry) and Figure 2 (50--70 GHz
at 0, 5, 10, 15 and 20 km).  Frequencies are sampled at the 1 GHz and 10 MHz
intervals specified in P.676-13, respectively.
"""
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

# Permit running from a source checkout without an editable install.
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pyitu.p676 import gasattenuation
from pyitu.p835 import atmosphere_environment, dry_air_pressure

OUT = ROOT / "artifacts"
OUT.mkdir(exist_ok=True)


def profile_at(z_km, dry=False):
    P, e, T, _ = atmosphere_environment(Z=float(z_km))
    if dry:
        e = 0.0
    return dry_air_pressure(P, e), e, T


def figure_1():
    f = np.arange(1.0, 1001.0, 1.0)
    p, e, t = profile_at(0.0)
    standard = gasattenuation(f, p, e, t)
    p_dry, e_dry, t_dry = profile_at(0.0, dry=True)
    dry = gasattenuation(f, p_dry, e_dry, t_dry)

    fig, ax = plt.subplots(figsize=(11, 6.2))
    ax.semilogy(f, standard, label="Standard (ρ₀ = 7.5 g/m³)")
    ax.semilogy(f, dry, label="Dry (ρ₀ = 0 g/m³)")
    ax.set_xlim(0, 1000)
    ax.set_ylim(1e-3, 1e3)
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("Specific attenuation (dB/km)")
    ax.set_title("ITU-R P.676-13 Figure 1 — gaseous specific attenuation")
    ax.grid(True, which="both", alpha=0.28)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "p676-13-figure-1.png", dpi=180)
    plt.close(fig)


def figure_2():
    f = np.arange(50.0, 70.0 + 0.005, 0.01)
    fig, ax = plt.subplots(figsize=(11, 6.2))
    for z in (0, 5, 10, 15, 20):
        p, e, t = profile_at(float(z))
        ax.semilogy(f, gasattenuation(f, p, e, t), label=f"{z} km")
    ax.set_xlim(50, 70)
    ax.set_ylim(1e-3, 1e2)
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("Specific attenuation (dB/km)")
    ax.set_title("ITU-R P.676-13 Figure 2 — oxygen absorption band")
    ax.grid(True, which="both", alpha=0.28)
    ax.legend(title="Altitude")
    fig.tight_layout()
    fig.savefig(OUT / "p676-13-figure-2.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    figure_1()
    figure_2()
    print(f"Saved figures to {OUT}")
