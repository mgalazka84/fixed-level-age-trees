"""Reproduce the exact-probability illustration; no simulation is used.

Run with Python, NumPy and Matplotlib installed. The output is a vector PDF
in ../figures, relative to this script. A PNG preview and a CSV of the
plotted probabilities are written as well.
"""

from pathlib import Path
from fractions import Fraction
import argparse
import csv

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--png', type=Path, default=Path(__file__).resolve().parents[1] / 'figures' / 'root_attachment_comparison.png')
    args = parser.parse_args()
    target = Path(__file__).resolve().parents[1] / 'figures'
    target.mkdir(parents=True, exist_ok=True)

    n = np.arange(2, 1001, dtype=float)
    permanent = 1.0 / np.cumsum(np.arange(1, 1000, dtype=float) ** -2)
    age = 6 * (n - 1) / (n * (2 * n - 1))

    results = Path(__file__).resolve().parents[1] / 'results'
    results.mkdir(parents=True, exist_ok=True)
    with (results / 'root_attachment_probabilities.csv').open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle)
        writer.writerow(['insertion_label', 'permanent_root_probability', 'relative_age_root_probability'])
        for label, birth_p, age_p in zip(n.astype(int), permanent, age, strict=True):
            writer.writerow([label, format(birth_p, '.17g'), format(age_p, '.17g')])

    # Independent checks against the defining finite sums.
    for label in (2, 3, 4, 7, 10, 100, 1000):
        exact_birth = 1 / sum(Fraction(1, i * i) for i in range(1, label))
        exact_age = Fraction((label - 1) ** 2, sum(k * k for k in range(1, label)))
        assert exact_age == Fraction(6 * (label - 1), label * (2 * label - 1))
        assert np.isclose(permanent[label - 2], float(exact_birth), rtol=2e-14)
        assert np.isclose(age[label - 2], float(exact_age), rtol=2e-14)

    plt.rcParams.update({
        'font.family': 'serif', 'font.serif': ['DejaVu Serif'],
        'font.size': 9, 'mathtext.fontset': 'cm',
        'axes.linewidth': 0.6, 'pdf.fonttype': 42,
        'xtick.direction': 'out', 'ytick.direction': 'out',
    })
    fig, ax = plt.subplots(figsize=(6.3, 2.0))
    fig.subplots_adjust(left=0.15, right=0.955, bottom=0.24, top=0.97)
    ax.plot(n, permanent, color='#222222', linewidth=1.5,
            label=r'Permanent birth weights: $v_i=i^{-2}$')
    ax.plot(n, age, color='#555555', linewidth=1.5, linestyle=(0, (5, 2.6)),
            label=r'Relative-age kernel: $w(k)=k^2$')
    permanent_limit = 6 / np.pi**2
    ax.axhline(permanent_limit, color='0.5', linewidth=0.9, linestyle=':', zorder=1)
    ax.text(2.4, 0.49, r'$1/\zeta(2)\approx0.608$', color='0.35',
            fontsize=8, va='top')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlim(2, 1000)
    ax.set_ylim(0.0025, 1.15)
    ax.xaxis.set_major_locator(FixedLocator([2, 10, 100, 1000]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f'{value:g}'))
    ax.yaxis.set_major_locator(FixedLocator([0.01, 0.1, 1]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f'{value:g}'))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xlabel(r'Insertion label $n$', labelpad=3)
    ax.set_ylabel('Root-attachment\nprobability', labelpad=5)
    ax.grid(which='major', color='0.88', linewidth=0.5)
    ax.set_axisbelow(True)
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(loc='lower left', frameon=False, handlelength=2.7,
              borderpad=0.25, labelspacing=0.6, fontsize=9)
    fig.savefig(target / 'root_attachment_comparison.pdf',
                metadata={'Title': 'Exact direct-root attachment probabilities',
                          'Author': 'Marek Galazka and Hanna Wdowicka',
                          'Subject': 'Permanent birth weights and relative-age weights, beta=2',
                          'CreationDate': None, 'ModDate': None})
    if args.png:
        args.png.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(args.png, dpi=200)
    plt.close(fig)
    print('Exact finite-sum checks passed; figure saved.')


if __name__ == '__main__':
    main()
