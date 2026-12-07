"""Check finite age-kernel recurrences by exact enumeration of recursive trees.

The default run checks all recursive trees through eight vertices for six
positive kernels. These are finite checks, not proofs of asymptotic results.
Only the Python standard library is needed.
"""

import argparse
from fractions import Fraction
import json
from math import factorial
from pathlib import Path


KERNELS = {
    'constant': lambda k: Fraction(1),
    'linear': lambda k: Fraction(k),
    'harmonic': lambda k: Fraction(1, k),
    'inverse_square': lambda k: Fraction(1, k * k),
    'perturbed_harmonic': lambda k: (
        Fraction(5) if k == 1 else Fraction(1, 7) if k == 2 else Fraction(2, k)
    ),
    'geometric': lambda k: Fraction(1, 2 ** k),
}


def depth_recurrence(weights, totals, max_vertices):
    """Return p[n][h] for root label 1 and root depth 0."""
    p = [[Fraction(0) for _ in range(max_vertices)]
         for _ in range(max_vertices + 1)]
    p[1][0] = Fraction(1)
    for n in range(2, max_vertices + 1):
        for h in range(1, n):
            p[n][h] = sum(weights[n - i] * p[i][h - 1]
                          for i in range(1, n)) / totals[n - 1]
    return p


def enumerate_trees(size, weights, totals):
    """Compute depth law and mean profile directly from all parent choices."""
    depths = [0] * (size + 1)
    law = [Fraction(0) for _ in range(size)]
    profile = [Fraction(0) for _ in range(size)]
    mass = Fraction(0)
    count = 0

    def visit(n, probability):
        nonlocal mass, count
        if n > size:
            mass += probability
            count += 1
            law[depths[size]] += probability
            for i in range(1, size + 1):
                profile[depths[i]] += probability
            return
        for parent in range(1, n):
            depths[n] = depths[parent] + 1
            visit(n + 1, probability * weights[n - parent] / totals[n - 1])

    visit(2, Fraction(1))
    if count != factorial(size - 1) or mass != 1:
        raise AssertionError(('enumeration', size, count, mass))
    return law, profile


def verify(max_vertices):
    records = []
    for name, kernel in KERNELS.items():
        weights = [Fraction(0)] + [kernel(k) for k in range(1, max_vertices)]
        totals = [sum(weights[:k + 1]) for k in range(max_vertices)]
        recurrence = depth_recurrence(weights, totals, max_vertices)
        checked = 0
        for size in range(2, max_vertices + 1):
            law, profile = enumerate_trees(size, weights, totals)
            for h in range(size):
                if law[h] != recurrence[size][h]:
                    raise AssertionError((name, size, h, 'depth'))
                if profile[h] != sum(recurrence[i][h] for i in range(1, size + 1)):
                    raise AssertionError((name, size, h, 'profile'))
                checked += 2
        records.append({
            'kernel': name,
            'max_vertices': max_vertices,
            'exact_equalities': checked,
            'largest_enumeration': factorial(max_vertices - 1),
            'passed': True,
        })
    return {
        'purpose': 'Independent finite-tree checks; not a proof of limiting results.',
        'arithmetic': 'exact rational',
        'records': records,
        'total_exact_equalities': sum(item['exact_equalities'] for item in records),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-n', type=int, default=8, choices=range(2, 10),
                        help='maximum tree size (default: 8; cost grows factorially)')
    parser.add_argument('--output', type=Path,
                        default=Path(__file__).resolve().parents[1] /
                        'results' / 'recurrence_checks.json')
    args = parser.parse_args()
    report = verify(args.max_n)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print(f"Passed {report['total_exact_equalities']} exact equalities "
          f"for six kernels through n={args.max_n}.")
    print(f'Report: {args.output}')


if __name__ == '__main__':
    main()
