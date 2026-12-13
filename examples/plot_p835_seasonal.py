"""Generate P.835-7 Annex 2 seasonal reference-profile SVG comparisons."""
from pathlib import Path
import argparse
import numpy as np
import matplotlib.pyplot as plt
from pyitu.p835 import seasonal_atmosphere_environment


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--latitude', type=float, default=59.3)
    parser.add_argument('--output', type=Path, default=Path('artifacts/p835-annex2-seasonal.svg'))
    args = parser.parse_args()
    z = np.linspace(0, 100, 1001)
    summer = seasonal_atmosphere_environment(z, args.latitude, 'summer')
    winter = seasonal_atmosphere_environment(z, args.latitude, 'winter')
    fig, axes = plt.subplots(1, 3, figsize=(13, 6), sharey=True)
    for ax, idx, label, unit in zip(axes, (2, 0, 1),
                                    ('Temperature', 'Total pressure', 'Water-vapour partial pressure'),
                                    ('K', 'hPa', 'hPa')):
        ax.plot(summer[idx], z, label='Summer')
        ax.plot(winter[idx], z, label='Winter')
        if idx == 0:
            ax.set_xscale('log')
        ax.set_xlabel(f'{label} ({unit})')
        ax.grid(True, which='both', alpha=.3)
    axes[0].set_ylabel('Geometric height (km)')
    axes[0].legend()
    fig.suptitle(f'ITU-R P.835-7 Annex 2 seasonal profiles at {args.latitude:g}° latitude')
    fig.tight_layout()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, format='svg')
    plt.close(fig)
    print(args.output)


if __name__ == '__main__':
    main()
