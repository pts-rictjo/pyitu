"""Plot current and legacy reference antenna patterns for visual inspection."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from pyitu.antennas import f699_9, f699_8, s1528_1, s1528_1_orbit_class, s1528_0

out = Path(__file__).resolve().parents[1] / "artifacts"
out.mkdir(exist_ok=True)
phi = np.linspace(0.01, 180, 4000)

fig, ax = plt.subplots(figsize=(10, 6))
for diameter, label in ((0.3, "D=0.3 m"), (1.0, "D=1 m"), (3.0, "D=3 m")):
    ax.plot(phi, f699_9(80.0, phi, diameter), label=f"F.699-9, {label}")
ax.set(xlabel="Off-axis angle (degrees)", ylabel="Gain (dBi)",
       title="ITU-R F.699-9 reference patterns at 80 GHz", xlim=(0, 180), ylim=(-45, 55))
ax.grid(True, which="both", alpha=.3); ax.legend(); fig.tight_layout()
fig.savefig(out / "f699-9-patterns.png", dpi=180); plt.close(fig)

fig, ax = plt.subplots(figsize=(10, 6))
for ln in (-15, -20, -25, -30):
    ax.plot(phi, s1528_1(18.8, phi, 35.0, 1.6, LN=ln), label=f"S.1528-1 rec. 1.2, LN={ln} dB")
ax.plot(phi, s1528_1_orbit_class(18.8, phi, 35, 1.6, "LEO", far_sidelobe=5),
        "--", label="S.1528-1 rec. 1.3 LEO example")
ax.plot(phi, s1528_1_orbit_class(18.8, phi, 35, 1.6, "MEO", far_sidelobe=3),
        "--", label="S.1528-1 rec. 1.3 MEO example")
ax.set(xlabel="Off-axis angle (degrees)", ylabel="Gain (dBi)",
       title="ITU-R S.1528-1 NGSO reference patterns", xlim=(0, 90), ylim=(-30, 40))
ax.grid(True, which="both", alpha=.3); ax.legend(); fig.tight_layout()
fig.savefig(out / "s1528-1-patterns.png", dpi=180); plt.close(fig)
