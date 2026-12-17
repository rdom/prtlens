#!/usr/bin/env python3
"""Imran Hossain: plot the transported internal/camera profiles without fitting or smearing."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import ROOT


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--output-prefix', type=Path)
    parser.add_argument('--build-dir', type=Path,
                        default=Path(__file__).resolve().parents[1] / 'build')
    args = parser.parse_args()
    library = args.build_dir.resolve() / 'libPrt.so'
    if library.exists():
        ROOT.gSystem.Load(str(library))
    file = ROOT.TFile.Open(str(args.input))
    if not file or file.IsZombie() or not file.Get('beam_profiles'):
        parser.error('Input must contain the lens-12 beam_profiles tree')
    config = json.loads(str(file.Get('relay_config').GetString()))
    rows = [(r.plane, r.x, r.y) for r in file.Get('beam_profiles')]
    file.Close()
    prefix = args.output_prefix or args.input.with_suffix('')
    prefix.parent.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
    summary = {'author': 'Imran Hossain', 'input': str(args.input.resolve()),
               'config': config, 'width_definition': '4 * population RMS; all accepted hits',
               'planes': {}}
    for plane, name in enumerate(('Internal plane', 'Camera in air')):
        xy = np.array([(x, y) for p, x, y in rows if p == plane]).reshape(-1, 2)
        axes[0, plane].set_title(f'{name}: {len(xy)} photons')
        if not len(xy):
            continue
        widths = 4 * xy.std(axis=0)
        summary['planes'][str(plane)] = {'count': len(xy), 'centroid_mm': xy.mean(axis=0).tolist(),
                                        'D4sigma_mm': widths.tolist()}
        bounds = []
        for axis in (0, 1):
            lo, hi = np.quantile(xy[:, axis], [0.005, 0.995])
            margin = max((hi - lo) * 0.1, 0.001)
            bounds.append((lo - margin, hi + margin))
        hist = axes[0, plane].hist2d(xy[:, 0], xy[:, 1], bins=70, range=bounds, cmap='magma')
        fig.colorbar(hist[3], ax=axes[0, plane], label='Photons/bin')
        axes[0, plane].set(xlabel='x [mm]', ylabel='y [mm]')
        for axis, label in enumerate(('x', 'y')):
            axes[1, plane].hist(xy[:, axis], bins=70, range=bounds[axis], histtype='step', label=label)
        axes[1, plane].set(xlabel='Position [mm]', ylabel='Photons/bin',
                           title=f'All-hit 4σ: x={1000*widths[0]:.1f}, y={1000*widths[1]:.1f} µm')
        axes[1, plane].legend()
    fig.suptitle('Lens 12: three-layer sapphire lens and physical achromat relay\n'
                 'Central 99% shown; full accepted sample used for widths')
    for extension in ('png', 'pdf'):
        fig.savefig(str(prefix) + '.profiles.' + extension, dpi=150)
    Path(str(prefix) + '.profiles.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary['planes'], indent=2))


if __name__ == '__main__':
    main()
