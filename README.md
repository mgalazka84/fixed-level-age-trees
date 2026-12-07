# Fixed-level profiles in age-dependent recursive trees

Reproducibility code accompanying the manuscript by **Marek Gałązka and Hanna
Wdowicka**, prepared for *Statistics & Probability Letters*.

The code reproduces Figure 1 and checks the finite depth/profile recurrences
and a martingale variance identity by independently enumerating recursive trees. It does not replace the proofs
in the manuscript and is not an empirical validation of a network application.

## Model and conventions

The root has label 1 and depth 0. When vertex `n` arrives, its parent `i < n`
is chosen independently of previous parent choices, with probability
`w(n-i) / W_(n-1)`, where `W_m = sum(w(k), k=1,...,m)`.

The verification uses six positive kernels:

| Kernel | Weight `w(k)` |
| --- | --- |
| Constant | `1` |
| Linear | `k` |
| Harmonic | `1/k` |
| Inverse square | `1/k^2` |
| Perturbed harmonic | `5` at `k=1`, `1/7` at `k=2`, and `2/k` for `k>=3` |
| Geometric | `2^(-k)` |

## Reproduce the checks

From the repository root, run:

```bash
python scripts/verify_recurrence.py
```

This command requires only Python's standard library. The default run enumerates
every labelled recursive tree through `n=8` for each kernel and uses exact
rational arithmetic. It checks both the insertion-depth law and the expected
level population against the recurrence.

Expected output: **420 exact equalities passed**. The report is written to
`results/recurrence_checks.json`. Enumeration at size 8 visits `7! = 5040`
trees for each kernel; probability mass and tree counts are also checked.

The optional arguments `--max-n` and `--output` select the maximum tree size
and report path. The default published check is `--max-n 8`; runtime grows
factorially, so the script accepts sizes only from 2 through 9.

## Reproduce Figure 1

The tested environment uses Python 3.12.16, NumPy 2.3.5 and Matplotlib 3.10.8.
Install the pinned plotting dependencies and run:

```bash
python -m pip install -r requirements.txt
python scripts/make_root_attachment_figure.py
```

Outputs:

- `figures/root_attachment_comparison.pdf`: vector figure;
- `figures/root_attachment_comparison.png`: preview;
- `results/root_attachment_probabilities.csv`: the plotted probabilities.

Both axes are logarithmic. The curves are exact direct-root attachment
probabilities for insertion labels `n=2,...,1000`, with exponent `beta=2`:

- Permanent birth weights `v_i=i^(-2)`:
  `P(root parent) = 1 / sum(i^(-2), i=1,...,n-1)`.
- Relative-age kernel `w(k)=k^2`:
  `P(root parent) = 6(n-1) / [n(2n-1)]`.

The plotting script checks these expressions against their defining finite
sums at seven insertion labels. No random sampling or random seed is involved.
The plotted probabilities use floating-point evaluation; the check of the
closed-form age probability uses rational arithmetic. A dotted horizontal line
marks the permanent-weight limit `1/zeta(2) = 6/pi^2`, approximately 0.608.

![Exact direct-root attachment probabilities](figures/root_attachment_comparison.png)

## Verify the variance argument

Run the additional standard-library check:

```bash
python scripts/verify_variance.py
```

For every tree size from 2 through 8, this independently computes the second
moment of each level population by enumeration and the predictable variance
of its martingale representation. Exact rational arithmetic confirms that the
two variances agree. The root variance is also checked against the independent
Bernoulli formula.

The seven kernels comprise the six above and an oscillating kernel:
`w(k)=2^k` for even `k`, and `w(k)=2^(-k)` for odd `k`. This last case checks
the finite bound outside regular variation. Expected output:
**245 exact variance equalities and 196 variance-bound checks passed**.
The report is `results/variance_checks.json`. Together with the original
recurrence checks, this gives 665 exact equalities plus 196 bound checks.

The bound checked at each positive level is

`Var L_n(h) <= sum(A_n^(2(h-ell)) M_n(ell), ell=1,...,h)`
`<= h A_n^(2h-1)`, for `n>=2`,

where `A_n=sum(w(k)/W_k, k=1,...,n-1)` is the exact expected root degree.
Version 1.1.1 verifies the sharpened constant `A_n`; version 1.1.0 used `1+A_n`.
The script accepts the same `--max-n` and `--output` options as the first check.

## Scope

The enumeration checks finite identities and bounds, not asymptotic limits or
a central limit theorem. Figure 1 concerns insertion at level one. The revised
manuscript proves fixed-level strong laws and L2 convergence for nonsummable
regularly varying age kernels, a root-level central limit theorem,
stabilization for summable age kernels, and a comparison with permanent
birth weights. These asymptotic statements are proved analytically.

The content-dissemination interpretation is an idealized benchmark with a
fixed topology during transmission, reliable unit-time links and unrestricted
fan-out. This repository contains no observational data and no implementation
or performance evaluation of a deployed dissemination protocol.

## Citation and licence

Version: **1.1.1**, 7 December 2026. Citation metadata is provided in
`CITATION.cff`. No DOI has been assigned to this code package.

Copyright (c) 2026 Marek Gałązka and Hanna Wdowicka.
The code and generated example outputs are distributed under the MIT licence.

The source was prepared with AI assistance. Checks use exact finite-tree
enumeration and finite-sum comparisons.
