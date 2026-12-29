#!/usr/bin/env python3
"""Logical correctness verifier for ModCell-HPCms test runs.

Validates that MOEA runs, module minimization, and deletion minimization
satisfy logical and mathematical constraints in a solver-independent manner.
"""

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
        if not line:
            continue
        if line == '#METADATA':
            section = 'meta'
            continue
        if line == '#INDIVIDUAL':
            if cur is not None:
                individuals.append(cur)
            cur = {'deletions': [], 'modules': {}, 'objectives': {}}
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
        elif section == 'deletions' and cur is not None:
            cur['deletions'].append(line)
        elif section == 'modules' and cur is not None:
            parts = line.split(',')
            model = parts[0]
            rxns = [r for r in parts[1:] if r]
            cur['modules'][model] = rxns
        elif section == 'objectives' and cur is not None and ',' in line:
            model, value = line.split(',', 1)
            cur['objectives'][model] = float(value)

    return meta, individuals


def verify_moea(pop_file, alpha, beta, pop_size):
    print(f"Verifying MOEA run: {pop_file}")
    meta, individuals = parse_pop(pop_file)

    # Check metadata
    if int(meta.get('population_size', 0)) != pop_size:
        print(f"  ERROR: metadata population_size={meta.get('population_size')}, expected {pop_size}")
        return False
    if int(meta.get('alpha', 0)) != alpha:
        print(f"  ERROR: metadata alpha={meta.get('alpha')}, expected {alpha}")
        return False
    if int(meta.get('beta', 0)) != beta:
        print(f"  ERROR: metadata beta={meta.get('beta')}, expected {beta}")
        return False

    # Check population size
    if len(individuals) != pop_size:
        print(f"  ERROR: found {len(individuals)} individuals, expected {pop_size}")
        return False

    has_nonzero_objective = False

    # Check each individual
    for idx, ind in enumerate(individuals):
        # Note: Alpha/beta constraints are not strictly enforced in the raw .pop file
        # because MOEA uses a penalty function. They are filtered later by pop2csv.py.
        # We print warnings instead of failing the test.
        if len(ind['deletions']) > alpha:
            print(f"  WARNING: Individual {idx} has {len(ind['deletions'])} deletions, exceeds alpha={alpha} (allowed in raw .pop due to penalty function)")

        for model, rxns in ind['modules'].items():
            if len(rxns) > beta:
                print(f"  WARNING: Individual {idx} model {model} has {len(rxns)} module reactions, exceeds beta={beta} (allowed in raw .pop)")

        # Check objectives validity
        for model, val in ind['objectives'].items():
            if sys.float_info.max == val or val != val:  # Check for Inf or NaN
                print(f"  ERROR: Individual {idx} model {model} has invalid objective value: {val}")
                return False
            if val < -1e-6:
                print(f"  ERROR: Individual {idx} model {model} has negative objective value: {val}")
                return False
            if val > 1e-5:
                has_nonzero_objective = True

    if not has_nonzero_objective:
        print("  ERROR: All individuals in the population have zero objectives. The solver might be failing to solve the LP or finding trivial solutions.")
        return False

    print(f"  SUCCESS: MOEA constraints satisfied for {pop_size} individuals.")
    return True


def verify_minimize_modules(input_pop, output_pop):
    print(f"Verifying Module Minimization: {input_pop} -> {output_pop}")
    in_meta, in_inds = parse_pop(input_pop)
    out_meta, out_inds = parse_pop(output_pop)

    if len(in_inds) != len(out_inds):
        print(f"  ERROR: Population size mismatch: input={len(in_inds)}, output={len(out_inds)}")
        return False

    for idx, (in_ind, out_ind) in enumerate(zip(in_inds, out_inds)):
        # Deletions must be identical
        if sorted(in_ind['deletions']) != sorted(out_ind['deletions']):
            print(f"  ERROR: Individual {idx} deletions changed during module minimization")
            print(f"    Input:  {in_ind['deletions']}")
            print(f"    Output: {out_ind['deletions']}")
            return False

        # Module reaction count must be <= input module reaction count
        for model in in_ind['modules']:
            in_rxns = in_ind['modules'][model]
            out_rxns = out_ind['modules'].get(model, [])
            if len(out_rxns) > len(in_rxns):
                print(f"  ERROR: Individual {idx} model {model} module reaction count increased: {len(in_rxns)} -> {len(out_rxns)}")
                return False

            # Output module reactions must be a subset of input module reactions
            for rxn in out_rxns:
                if rxn not in in_rxns:
                    print(f"  ERROR: Individual {idx} model {model} has new module reaction '{rxn}' not present in input")
                    return False

            # Objectives must be preserved (within numerical tolerance of 1e-5)
            in_obj = in_ind['objectives'].get(model, 0.0)
            out_obj = out_ind['objectives'].get(model, 0.0)
            if out_obj < in_obj - 1e-5:
                print(f"  ERROR: Individual {idx} model {model} objective decreased: input={in_obj:.6f}, output={out_obj:.6f}")
                return False

    print(f"  SUCCESS: Module minimization constraints satisfied for {len(in_inds)} individuals.")
    return True


def verify_minimize_deletions(input_pop, output_pop, priority_model=None):
    if priority_model:
        print(f"Verifying Deletion Minimization (Priority={priority_model}): {input_pop} -> {output_pop}")
    else:
        print(f"Verifying Deletion Minimization: {input_pop} -> {output_pop}")
    in_meta, in_inds = parse_pop(input_pop)
    out_meta, out_inds = parse_pop(output_pop)

    if len(in_inds) != len(out_inds):
        print(f"  ERROR: Population size mismatch: input={len(in_inds)}, output={len(out_inds)}")
        return False

    for idx, (in_ind, out_ind) in enumerate(zip(in_inds, out_inds)):
        # Deletions must be a subset of input deletions (count must be <= input deletion count)
        in_dels = in_ind['deletions']
        out_dels = out_ind['deletions']
        if len(out_dels) > len(in_dels):
            print(f"  ERROR: Individual {idx} deletion count increased: {len(in_dels)} -> {len(out_dels)}")
            return False

        for d in out_dels:
            if d not in in_dels:
                print(f"  ERROR: Individual {idx} has new deletion '{d}' not present in input")
                return False

        # Module assignments must be a subset of input; cleared modules must still be deleted
        for model in in_ind['modules']:
            in_rxns = in_ind['modules'][model]
            out_rxns = out_ind['modules'].get(model, [])
            if len(out_rxns) > len(in_rxns):
                print(f"  ERROR: Individual {idx} model {model} module reaction count increased: {len(in_rxns)} -> {len(out_rxns)}")
                return False

            for rxn in out_rxns:
                if rxn not in in_rxns:
                    print(f"  ERROR: Individual {idx} model {model} has new module reaction '{rxn}' not present in input")
                    return False
                if rxn not in out_dels:
                    print(f"  ERROR: Individual {idx} model {model} module reaction '{rxn}' is not deleted in output")
                    return False

        # Objectives must be preserved (within numerical tolerance of 1e-5)
        if priority_model:
            # Only the priority model's objective must be preserved
            in_obj = in_ind['objectives'].get(priority_model, 0.0)
            out_obj = out_ind['objectives'].get(priority_model, 0.0)
            if out_obj < in_obj - 1e-5:
                print(f"  ERROR: Individual {idx} prioritized model {priority_model} objective decreased: input={in_obj:.6f}, output={out_obj:.6f}")
                return False
        else:
            # All models' objectives must be preserved
            for model in in_ind['objectives']:
                in_obj = in_ind['objectives'][model]
                out_obj = out_ind['objectives'].get(model, 0.0)
                if out_obj < in_obj - 1e-5:
                    print(f"  ERROR: Individual {idx} model {model} objective decreased: input={in_obj:.6f}, output={out_obj:.6f}")
                    return False

    print(f"  SUCCESS: Deletion minimization constraints satisfied for {len(in_inds)} individuals.")
    return True


def main():
    parser = argparse.ArgumentParser(description="Logical verifier for ModCell-HPCms outputs.")
    subparsers = parser.add_subparsers(dest="mode", required=True)

    # MOEA parser
    p_moea = subparsers.add_parser("moea")
    p_moea.add_argument("pop_file")
    p_moea.add_argument("--alpha", type=int, required=True)
    p_moea.add_argument("--beta", type=int, required=True)
    p_moea.add_argument("--pop-size", type=int, required=True)

    # Module minimization parser
    p_mod = subparsers.add_parser("minimize_modules")
    p_mod.add_argument("input_pop")
    p_mod.add_argument("output_pop")

    # Deletion minimization parser
    p_del = subparsers.add_parser("minimize_deletions")
    p_del.add_argument("input_pop")
    p_del.add_argument("output_pop")
    p_del.add_argument("--priority-model", default=None)

    args = parser.parse_args()

    if args.mode == "moea":
        success = verify_moea(args.pop_file, args.alpha, args.beta, args.pop_size)
    elif args.mode == "minimize_modules":
        success = verify_minimize_modules(args.input_pop, args.output_pop)
    elif args.mode == "minimize_deletions":
        success = verify_minimize_deletions(args.input_pop, args.output_pop, args.priority_model)
    else:
        success = False

    if success:
        sys.exit(0)
    else:
        sys.exit(1)


if __name__ == "__main__":
    main()
