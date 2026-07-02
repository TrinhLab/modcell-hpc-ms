#!/usr/bin/env python3
"""Validate modcell3 .pop file structure (solver-independent format)."""

import argparse
import sys


def parse_pop(path):
    with open(path, newline='') as fh:
        lines = [ln.rstrip('\n') for ln in fh]

    meta = {}
    individuals = []
    cur = None
    section = None

    for line in lines:
        if line == '#METADATA':
            section = 'meta'
            continue
        if line == '#INDIVIDUAL':
            if cur is not None:
                individuals.append(cur)
            cur = {'deletions': [], 'modules': [], 'objectives': {}}
            section = None
            continue
        if line == '#DELETIONS':
            section = 'deletions'
            continue
        if line == '#MODULES':
            section = 'modules'
            continue
        if line == '#OBJECTIVES':
            section = 'objectives'
            continue
        if line == '#ENDFILE':
            if cur is not None:
                individuals.append(cur)
            break

        if section == 'meta' and '=' in line:
            key, value = line.split('=', 1)
            meta[key] = value
        elif section == 'deletions' and cur is not None and line:
            cur['deletions'].append(line)
        elif section == 'modules' and cur is not None and line:
            cur['modules'].append(line)
        elif section == 'objectives' and cur is not None and ',' in line:
            model, value = line.split(',', 1)
            cur['objectives'][model] = float(value)

    return meta, individuals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pop_file', help='Path to .pop output file')
    parser.add_argument('--population-size', type=int, default=10)
    parser.add_argument('--alpha', type=int, default=2)
    parser.add_argument('--beta', type=int, default=0)
    args = parser.parse_args()

    meta, individuals = parse_pop(args.pop_file)

    required_meta = {
        'population_size': str(args.population_size),
        'alpha': str(args.alpha),
        'beta': str(args.beta),
    }
    for key, expected in required_meta.items():
        if meta.get(key) != expected:
            print(f"ERROR: metadata {key}={meta.get(key)!r}, expected {expected!r}",
                  file=sys.stderr)
            return 1

    if len(individuals) != args.population_size:
        print(f"ERROR: found {len(individuals)} individuals, expected {args.population_size}",
              file=sys.stderr)
        return 1

    if not individuals:
        print("ERROR: no individuals in pop file", file=sys.stderr)
        return 1

    n_models = len(individuals[0]['objectives'])
    n_modules = len(individuals[0]['modules'])
    if n_models == 0 or n_modules == 0:
        print("ERROR: empty objectives or modules section", file=sys.stderr)
        return 1
    if n_models != n_modules:
        print(f"ERROR: objectives ({n_models}) != modules ({n_modules})", file=sys.stderr)
        return 1

    for idx, indv in enumerate(individuals):
        if len(indv['objectives']) != n_models:
            print(f"ERROR: individual {idx} has {len(indv['objectives'])} objectives",
                  file=sys.stderr)
            return 1
        if len(indv['modules']) != n_modules:
            print(f"ERROR: individual {idx} has {len(indv['modules'])} module rows",
                  file=sys.stderr)
            return 1

    print(f"OK: {len(individuals)} individuals, {n_models} models, metadata valid")
    return 0


if __name__ == '__main__':
    sys.exit(main())
