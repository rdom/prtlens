#!/usr/bin/env python3
"""Imran Hossain: validate lens-12 transport, reference agreement and legacy regressions."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import ROOT


FIELDS = ('run', 'event', 'track', 'parent', 'plane', 'x', 'y', 'z',
          'dx', 'dy', 'dz', 'time_ns', 'wavelength_nm')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build-dir', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--reference-executable', type=Path)
    parser.add_argument('--baseline-executable', type=Path)
    args = parser.parse_args()
    build, out = args.build_dir.resolve(), args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    assert ROOT.gSystem.Load(str(build / 'libPrt.so')) >= 0
    common = ['-l', '12', '-b', '1', '-e', '1000', '-seed', '345354',
              '-s', '0.2639842649508788', '-m', '2.317461652957014 eV']
    checks = {}

    def run(name, extra=(), executable=None, options=None, fail=False):
        path = out / (name + '.root')
        # Unique output directories prevent an old ROOT file from passing a failed run.
        assert not path.exists(), f'Use a fresh output directory: {path}'
        command = [str(executable or build / 'prtlens')] + list(
            common if options is None else options) + list(extra) + ['-o', str(path)]
        (out / (name + '.command.json')).write_text(json.dumps(command, indent=2) + '\n')
        with (out / (name + '.log')).open('w') as log:
            result = subprocess.run(command, cwd=build, stdout=log,
                                    stderr=subprocess.STDOUT, timeout=120)
        log = (out / (name + '.log')).read_text()
        if fail:
            assert result.returncode != 0 and 'Configuration error:' in log, name
            assert not path.exists(), name
            return
        assert result.returncode == 0, (name, result.returncode)
        for error in ('GeomNav', 'GeomVol1002', 'COMMAND NOT FOUND',
                      'Event Must Be Aborted', 'ERROR:', '*** Fatal Exception ***'):
            assert error not in log, (name, error)
        return path

    def read(path, relay=True, minimum_counts=False):
        file = ROOT.TFile.Open(str(path))
        assert file and not file.IsZombie(), path
        tree = file.Get('data')
        assert tree and tree.GetEntries() >= 1, path
        hits, metadata = [], []
        for entry in tree:
            event = entry.PrtEvent
            metadata.append((event.GetLens(), event.GetGeometry(), event.GetAngle(),
                             event.GetPhi(), event.GetBeamZ()))
            hits.append([(event.GetHit(i).GetPosition().X(),
                          event.GetHit(i).GetPosition().Y(),
                          event.GetHit(i).GetPosition().Z(),
                          event.GetHit(i).GetLeadTime(), event.GetHit(i).GetTotTime())
                         for i in range(event.GetHitSize())])
        if not relay:
            assert not file.Get('beam_profiles') and not file.Get('relay_config')
            file.Close()
            return metadata, hits
        assert all(m[0] == 12 for m in metadata), path
        config = json.loads(str(file.Get('relay_config').GetString()))
        assert file.Get('command_line'), path
        rows = [tuple(getattr(row, key) for key in FIELDS) for row in file.Get('beam_profiles')]
        assert len({(r[0], r[1], r[2], r[4]) for r in rows}) == len(rows), path
        internal = [r for r in rows if r[4] == 0]
        camera = [r for r in rows if r[4] == 1]
        assert sum(len(h) for h in hits) == len(camera), path
        if minimum_counts:
            assert len(internal) > 500 and len(camera) > 100, path
        ip = {r[:3]: r for r in internal}
        for row in rows:
            assert all(math.isfinite(value) for value in row), path
            assert row[7] == config['internal_z' if row[4] == 0 else 'camera_z'], path
            assert abs(sum(v * v for v in row[8:11]) - 1) < 1e-10, path
            assert row[10] > 0, path
        for row in camera:
            assert row[:3] in ip and row[11] > ip[row[:3]][11], path
            assert abs(row[5]) < config['camera_halfx'] and abs(row[6]) < config['camera_halfy']
        file.Close()
        return config, rows, metadata, hits

    cases = {
        'nominal': [],
        'air_theta10_z300': ['-g', '1', '-theta', '10', '-z', '300', '-m', '3 eV', '-s', '1'],
        'oil_theta10_z300': ['-theta', '10', '-z', '300', '-m', '3 eV', '-s', '1'],
        'shift_tilt': ['-relay-x', '1', '-relay-y', '0.5', '-relay-theta', '3', '-relay-phi', '45'],
        'main_minus100': ['-lens-z', '-100'],
        'main_plus100': ['-lens-z', '100'],
        'exit300': ['-tank-exit', '300'],
        'explicit_positions': ['-camera-z', '560', '-relay-z', '380'],
        'quartz_window': ['-window-thickness', '3'],
        'air_window': ['-window-thickness', '3', '-window-material', 'air'],
        'pb_f2_override': ['-t3', '2'],
        'run_type0': ['-r', '0'],
    }
    results = {}
    for name, extra in cases.items():
        result = read(run(name, extra), minimum_counts=name == 'nominal')
        results[name] = result
        if args.reference_executable:
            reference = read(run('reference_' + name, extra,
                                 executable=args.reference_executable.resolve()))
            assert result == reference, f'Transport or metadata differs from reference: {name}'
        checks[name] = {'internal': sum(r[4] == 0 for r in result[1]),
                        'camera': sum(r[4] == 1 for r in result[1])}
    nominal = results['nominal']
    assert [nominal[0][key] for key in ('internal_z', 'tank_exit', 'relay_z', 'camera_z')] == [200, 280, 367, 534]
    assert [results['oil_theta10_z300'][0][key] for key in ('tank_exit', 'relay_z', 'camera_z')] == [380, 467, 634]
    assert results['exit300'][0]['camera_z'] == 554 and results['exit300'][0]['relay_z'] == 377
    assert results['explicit_positions'][0]['camera_z'] == 560
    assert nominal[2][0][1] == 2 and results['air_theta10_z300'][2][0][1] == 1
    assert all(abs(r[12] - 535) < 0.001 for r in nominal[1])
    probe = read(run('virtual_plane180', ['-z', '180', '-tank-exit', '280',
                                        '-relay-z', '367', '-camera-z', '534']))
    assert [r for r in probe[1] if r[4] == 1] == [r for r in nominal[1] if r[4] == 1]
    for name in ('main_minus100', 'main_plus100'):
        for key in ('internal_z', 'tank_entry', 'tank_exit', 'relay_z', 'camera_z', 'source_z'):
            assert results[name][0][key] == nominal[0][key]
        assert results[name][3] != nominal[3]
    assert results['shift_tilt'][3] != nominal[3]
    overlaps = out / 'overlaps.mac'
    overlaps.write_text('/geometry/test/resolution 10000\n/geometry/test/run\n')
    for name, extra in (('nominal', []), ('window_tilt', ['-window-thickness', '3',
                       '-relay-x', '1', '-relay-y', '0.5', '-relay-theta', '5', '-relay-phi', '65'])):
        read(run('overlaps_' + name, ['-macro', str(overlaps)] + extra))
    post = out / 'two_more_events.mac'
    post.write_text('/run/beamOn 2\n')
    multiple = read(run('multiple_events', ['-postmacro', str(post)]))
    assert len(multiple[2]) == 3
    invalid = [
        ['-relay-model', 'ideal'], ['-relay', '0'], ['-relay', '2'],
        ['-relay-z', '250'], ['-relay-x', 'nan'], ['-relay-y', '1garbage'],
        ['-window-material', 'unknown'], ['-window-thickness', '-1'],
        ['-lens-z', '270'], ['-lens-z', '190'], ['-camera-halfx', '0'],
        ['-z', '300', '-tank-exit', '280'], ['-g', '3'], ['-r', '1'],
        ['-l', '3', '-relay', '1'], ['-relay', '0', '-l', '12'],
    ]
    for index, extra in enumerate(invalid):
        run('invalid_' + str(index), extra, fail=True)
    legacy = {}
    if args.baseline_executable:
        for lens in range(1, 10):
            for geometry in (1, 2):
                name = f'legacy_l{lens}_g{geometry}'
                options = ['-l', str(lens), '-g', str(geometry), '-b', '1', '-e', '100',
                           '-s', '1', '-z', '200', '-seed', '345354', '-m', '2 eV']
                current = read(run(name, options=options), relay=False)
                previous = read(run('baseline_' + name, options=options,
                                    executable=args.baseline_executable.resolve()), relay=False)
                assert current == previous, f'Legacy behavior changed: {name}'
                legacy[name] = sum(len(h) for h in current[1])
    summary = {'passed': True, 'cases': checks, 'reference_exact_matches':
               len(cases) if args.reference_executable else 0,
               'virtual_plane_preserves_camera_exactly': True,
               'independent_main_lens_motion': True, 'multi_event_entries': len(multiple[2]),
               'overlaps_checked': ['nominal', 'window_tilt'],
               'invalid_configurations_rejected': len(invalid), 'legacy_exact_matches': legacy}
    (out / 'validation.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
