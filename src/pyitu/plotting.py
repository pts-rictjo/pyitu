"""Reproducible SVG diagnostics for P.676 and tabulated antenna patterns.

Install ``pyitu[plots]``. The plotting layer is deliberately optional and is
not imported by the core package.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np


def _pyplot():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover - optional dependency
        raise ImportError("SVG plotting requires matplotlib; install pyitu[plots]") from exc
    return plt


def _atmosphere(height_km: float, *, dry: bool = False):
    from .p835 import atmosphere_environment, dry_air_pressure
    total_p, vapour_p, temperature, _ = atmosphere_environment(Z=float(height_km))
    if dry:
        vapour_p = 0.0
    return float(dry_air_pressure(total_p, vapour_p)), float(vapour_p), float(temperature)


def plot_p676_reference(output_dir="artifacts", *, height_km: float = 0.0,
                        include_reference_figures: bool = True) -> list[Path]:
    """Write SVG P.676 spectra for the P.835-7 Annex 1 atmosphere.

    Always writes a 1–1000 GHz spectrum and a 50–70 GHz oxygen-band spectrum
    at ``height_km``. Optionally also writes the classic surface reference
    comparison (standard vs dry) and the multi-altitude oxygen-band plot.
    """
    from .p676 import gasattenuation
    from .p835 import atmosphere_environment
    if not np.isfinite(height_km) or not 0.0 <= height_km <= 100.0:
        raise ValueError("height_km must be finite and in the P.835-7 Annex 1 range 0–100 km")
    plt = _pyplot()
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    p, e, t = _atmosphere(height_km)
    freq_full = np.arange(1.0, 1001.0, 1.0)
    freq_band = np.arange(50.0, 70.0001, 0.01)
    outputs: list[Path] = []

    fig, ax = plt.subplots(figsize=(11, 6.2))
    ax.semilogy(freq_full, gasattenuation(freq_full, p, e, t), label="P.835-7 Annex 1 reference atmosphere")
    ax.semilogy(freq_full, gasattenuation(freq_full, p, 0.0, t), label="Dry-air case")
    ax.set(xlim=(1, 1000), ylim=(1e-4, 1e3), xlabel="Frequency (GHz)",
           ylabel="Specific attenuation (dB/km)",
           title=f"ITU-R P.676-13 gaseous specific attenuation — altitude {height_km:g} km")
    ax.grid(True, which="both", alpha=.28); ax.legend()
    fig.tight_layout()
    path = out / f"p676-spectrum-{height_km:g}km.svg"
    fig.savefig(path, format="svg"); plt.close(fig); outputs.append(path)

    fig, ax = plt.subplots(figsize=(11, 6.2))
    ax.semilogy(freq_band, gasattenuation(freq_band, p, e, t),
                label=f"{height_km:g} km (P={p+e:.4g} hPa, e={e:.4g} hPa, T={t:.3f} K)")
    ax.set(xlim=(50, 70), ylim=(1e-4, 1e2), xlabel="Frequency (GHz)",
           ylabel="Specific attenuation (dB/km)",
           title="ITU-R P.676-13 oxygen absorption band")
    ax.grid(True, which="both", alpha=.28); ax.legend()
    fig.tight_layout()
    path = out / f"p676-oxygen-band-{height_km:g}km.svg"
    fig.savefig(path, format="svg"); plt.close(fig); outputs.append(path)

    if include_reference_figures:
        # Classic P.676-13 Figure 1 uses the 15 °C, 1013.25 hPa reference
        # atmosphere. P.835 Annex 1 sea-level values are used here.
        ps, es, ts = _atmosphere(0.0)
        fig, ax = plt.subplots(figsize=(11, 6.2))
        ax.semilogy(freq_full, gasattenuation(freq_full, ps, es, ts), label="Standard surface atmosphere")
        ax.semilogy(freq_full, gasattenuation(freq_full, ps, 0.0, ts), label="Dry surface atmosphere")
        ax.set(xlim=(1, 1000), ylim=(1e-4, 1e3), xlabel="Frequency (GHz)",
               ylabel="Specific attenuation (dB/km)", title="ITU-R P.676-13 — surface reference comparison")
        ax.grid(True, which="both", alpha=.28); ax.legend()
        fig.tight_layout()
        path = out / "p676-13-figure-1.svg"
        fig.savefig(path, format="svg"); plt.close(fig); outputs.append(path)

        fig, ax = plt.subplots(figsize=(11, 6.2))
        for z in (0, 5, 10, 15, 20):
            pp, ee, tt = _atmosphere(float(z))
            ax.semilogy(freq_band, gasattenuation(freq_band, pp, ee, tt), label=f"{z} km")
        ax.set(xlim=(50, 70), ylim=(1e-4, 1e2), xlabel="Frequency (GHz)",
               ylabel="Specific attenuation (dB/km)", title="ITU-R P.676-13 — oxygen band by altitude")
        ax.grid(True, which="both", alpha=.28); ax.legend(title="Altitude")
        fig.tight_layout()
        path = out / "p676-13-figure-2.svg"
        fig.savefig(path, format="svg"); plt.close(fig); outputs.append(path)
    return outputs


def plot_antenna_pattern_3d(pattern_file, output_file=None, *, polarization="co",
                            floor_db=-40.0, azimuth_samples=181,
                            elevation_samples=91) -> Path:
    """Render a selected NPZ tabulated pattern as a 3-D spherical SVG surface.

    Radius is linear field-amplitude magnitude relative to peak gain, clipped
    at ``floor_db``. The colorbar reports the actual gain in dBi. Angles are
    boresight-relative, exactly as stored in :class:`AntennaPattern`.
    """
    from .antenna_patterns import AntennaPattern
    if not np.isfinite(floor_db) or floor_db >= 0:
        raise ValueError("floor_db must be finite and below 0 dB")
    if azimuth_samples < 12 or elevation_samples < 7:
        raise ValueError("Use at least 12 azimuth and 7 elevation samples")
    pattern = AntennaPattern.from_npz(pattern_file)
    az = (np.linspace(-180.0, 180.0, azimuth_samples) if pattern.periodic_azimuth
          else np.linspace(pattern.azimuth_deg[0], pattern.azimuth_deg[-1], azimuth_samples))
    el = np.linspace(pattern.elevation_deg[0], pattern.elevation_deg[-1], elevation_samples)
    aa, ee = np.meshgrid(az, el)
    gain = np.asarray(pattern.evaluate(aa, ee, polarization=polarization), dtype=float)
    peak = float(np.nanmax(gain))
    radius = 10.0 ** (np.maximum(gain - peak, floor_db) / 20.0)
    ar, er = np.deg2rad(aa), np.deg2rad(ee)
    x = radius * np.cos(er) * np.cos(ar)
    y = radius * np.cos(er) * np.sin(ar)
    z = radius * np.sin(er)

    plt = _pyplot()
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection="3d")
    from matplotlib.colors import Normalize
    norm = Normalize(vmin=peak + floor_db, vmax=peak)
    ax.plot_surface(x, y, z, facecolors=plt.get_cmap("viridis")(
        norm(np.clip(gain, peak + floor_db, peak))),
        rstride=1, cstride=1, linewidth=0, antialiased=True, shade=False)
    # Explicit ScalarMappable ensures a correctly labelled dBi colorbar.
    from matplotlib.cm import ScalarMappable
    mappable = ScalarMappable(norm=norm, cmap="viridis")
    mappable.set_array(gain)
    fig.colorbar(mappable, ax=ax, shrink=.68, pad=.08, label="Gain (dBi)")
    meta = pattern.metadata
    label = str(meta.get("name") or meta.get("model") or Path(pattern_file).stem)
    ax.set_title(f"{label} — {polarization} polarisation\n3-D pattern (radius clipped at {floor_db:g} dB below peak)")
    ax.set_xlabel("Boresight-relative X"); ax.set_ylabel("Boresight-relative Y"); ax.set_zlabel("Boresight-relative Z")
    ax.set_box_aspect((1, 1, 1))
    fig.tight_layout()
    target = Path(output_file) if output_file else Path(pattern_file).with_suffix(".3d.svg")
    target.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(target, format="svg")
    plt.close(fig)
    return target


def main(argv=None):
    parser = argparse.ArgumentParser(prog="pyitu-plot", description="Generate pyitu SVG model diagnostics")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("p676", help="Generate P.676 SVG spectra using P.835 Annex 1 atmosphere")
    p.add_argument("--height-km", type=float, default=0.0)
    p.add_argument("--output-dir", default="artifacts")
    p.add_argument("--no-reference-figures", action="store_true")
    a = sub.add_parser("antenna-3d", help="Render a tabulated antenna NPZ as a 3-D SVG")
    a.add_argument("--input", required=True, help="AntennaPattern NPZ file")
    a.add_argument("--output", default=None)
    a.add_argument("--polarization", choices=("co", "cross"), default="co")
    a.add_argument("--floor-db", type=float, default=-40.0)
    a.add_argument("--azimuth-samples", type=int, default=121)
    a.add_argument("--elevation-samples", type=int, default=61)
    args = parser.parse_args(argv)
    if args.command == "p676":
        paths = plot_p676_reference(args.output_dir, height_km=args.height_km,
                                    include_reference_figures=not args.no_reference_figures)
    else:
        paths = [plot_antenna_pattern_3d(args.input, args.output,
                                        polarization=args.polarization, floor_db=args.floor_db,
                                        azimuth_samples=args.azimuth_samples,
                                        elevation_samples=args.elevation_samples)]
    for path in paths:
        print(path)


if __name__ == "__main__":
    main()
