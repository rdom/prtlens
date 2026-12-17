#!/usr/bin/env python3
"""Imran Hossain: run the physical lens-12 bench from a reproducible JSON configuration."""
import argparse
import json
from pathlib import Path
import shlex
import subprocess


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=root / 'config/relay_achromat.json')
    parser.add_argument('--executable', type=Path, default=root / 'build/prtlens')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--photons', type=int)
    parser.add_argument('--seed', type=int)
    parser.add_argument('--display', action='store_true', help='Interactive Qt view; requires X11')
    parser.add_argument('overrides', nargs=argparse.REMAINDER, help='Option/value pairs after --')
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    options = {key: str(value) for key, value in config['options'].items()}
    extra = args.overrides[1:] if args.overrides[:1] == ['--'] else args.overrides
    if len(extra) % 2:
        parser.error('Overrides must be option/value pairs')
    options.update(zip(extra[::2], extra[1::2]))
    if args.photons is not None:
        options['-e'] = str(args.photons)
    if args.seed is not None:
        options['-seed'] = str(args.seed)
    output = args.output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    executable = args.executable.resolve()
    options['-o'] = str(output)
    options['-b'] = '0' if args.display else '1'
    command = [str(executable)] + [item for pair in options.items() for item in pair]
    output.with_suffix('.command.txt').write_text(shlex.join(command) + '\n')
    output.with_suffix('.config.json').write_text(json.dumps(
        {'config': config, 'resolved_options': options}, indent=2) + '\n')
    print(shlex.join(command), flush=True)
    subprocess.run(command, cwd=executable.parent, check=True)


if __name__ == '__main__':
    main()
