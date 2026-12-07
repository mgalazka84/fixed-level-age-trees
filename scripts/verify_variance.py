"""Verify the martingale variance identity by exact finite-tree enumeration.

This supplements verify_recurrence.py. The seventh, oscillating kernel checks
that the finite variance bound does not require regular variation.
"""

import argparse
from fractions import Fraction as F
import json
from math import factorial
from pathlib import Path

from verify_recurrence import KERNELS


def verify_one(size, kernel):
    w = [F(0)] + [kernel(k) for k in range(1, size)]
    W = [sum(w[:k + 1]) for k in range(size)]
    Q = [[F(0) for _ in range(size)] for _ in range(size)]
    for j in range(1, size):
        for i in range(j):
            Q[j][i] = w[j-i] / W[j]
    A = sum(w[k] / W[k] for k in range(1, size))
    C = 1 + A
    # b[r][j] is the j-th column sum of Q**r; b[0] is all ones.
    b = [[F(1) for _ in range(size)]]
    for r in range(1, size):
        b.append([sum(b[-1][j] * Q[j][i] for j in range(size))
                  for i in range(size)])
    if max(b[1]) > C:
        raise AssertionError(('column bound', size))

    depths = [0] * size
    mean = [F(0) for _ in range(size)]
    second = [F(0) for _ in range(size)]
    predictable = [F(0) for _ in range(size)]
    count, mass = 0, F(0)

    def visit(j, probability):
        nonlocal count, mass
        if j == size:
            count += 1
            mass += probability
            population = [depths.count(h) for h in range(size)]
            for h, value in enumerate(population):
                mean[h] += probability * value
                second[h] += probability * value * value
            return
        conditional = [F(0) for _ in range(size)]
        for parent in range(j):
            conditional[depths[parent]+1] += Q[j][parent]
        for h in range(1, size):
            scores = [F(0)] + [b[h-a][j] if a <= h else F(0)
                                for a in range(1, size)]
            first = sum(conditional[a]*scores[a] for a in range(size))
            square = sum(conditional[a]*scores[a]**2 for a in range(size))
            predictable[h] += probability * (square-first**2)
        for parent in range(j):
            depths[j] = depths[parent]+1
            visit(j+1, probability*Q[j][parent])

    visit(1, F(1))
    if count != factorial(size-1) or mass != 1:
        raise AssertionError(('enumeration', size, count, mass))
    exact, bounds = 0, 0
    for h in range(1, size):
        variance = second[h]-mean[h]**2
        if variance != predictable[h]:
            raise AssertionError(('martingale variance', size, h))
        exact += 1
        intermediate = sum(C**(2*(h-a))*mean[a] for a in range(1, h+1))
        if not (0 <= variance <= intermediate <= h*C**(2*h-1)):
            raise AssertionError(('variance bound', size, h))
        bounds += 1
    root_variance = sum((w[k]/W[k])*(1-w[k]/W[k]) for k in range(1, size))
    if second[1]-mean[1]**2 != root_variance:
        raise AssertionError(('root Bernoulli variance', size))
    exact += 1
    return exact, bounds


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-n', type=int, default=8, choices=range(2, 10))
    parser.add_argument('--output', type=Path,
                        default=Path(__file__).resolve().parents[1] /
                        'results' / 'variance_checks.json')
    args = parser.parse_args()
    kernels = dict(KERNELS)
    kernels['oscillating'] = lambda k: F(2**k) if k % 2 == 0 else F(1, 2**k)
    records = []
    for name, kernel in kernels.items():
        exact = bounds = 0
        for size in range(2, args.max_n+1):
            e, b = verify_one(size, kernel)
            exact += e
            bounds += b
        records.append(dict(kernel=name, max_vertices=args.max_n,
                            exact_variance_equalities=exact,
                            variance_bound_checks=bounds, passed=True))
    report = dict(purpose='Exact finite variance identities and bounds; not asymptotic proofs.',
                  arithmetic='exact rational', records=records,
                  total_exact_variance_equalities=sum(r['exact_variance_equalities'] for r in records),
                  total_variance_bound_checks=sum(r['variance_bound_checks'] for r in records))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2)+'\n')
    print(f"Passed {report['total_exact_variance_equalities']} exact variance equalities "
          f"and {report['total_variance_bound_checks']} variance-bound checks.")


if __name__ == '__main__':
    main()
