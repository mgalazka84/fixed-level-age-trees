# Gaussian fluctuations at fixed levels of age-dependent recursive trees

**Marek Gałązka and Hanna Wdowicka** · [Release v2.0.0](https://github.com/mgalazka84/fixed-level-age-trees/releases/tag/v2.0.0) · [MIT licence](LICENSE)

This repository contains the finite calculations and the two figures for the manuscript. Each vertex $j$ chooses an earlier vertex $i$ independently with probability $w(j-i)/W_{j-1}$, where $W_m=\sum_{r=1}^m w(r)$. The root has label 1 and depth 0. The expected root degree is $A_n=\sum_{r<n}w(r)/W_r$.

All inputs come from deterministic recursions or exact enumeration. No empirical data, random seeds or external datasets are needed. The numerical checks concern finite trees. The proofs of the asymptotic results are in the paper.

## Finding a result

| Manuscript | Reproduction file | Output |
| --- | --- | --- |
| Sections 1 and 3.1, correlations between levels 1 and 2 at 8,000 vertices | [finite_sizes.py](scripts/finite_sizes.py) | [Numerical results](results/finite_sizes.txt) |
| Lemma 2.1, comparison for the fifth-power kernel | [column_bound.py](scripts/column_bound.py) | [Bounds at 4,000 vertices](results/column_bound.txt) |
| Sections 2–4, finite profile and covariance formulas, insertion depth and shallow leaves | [check_trees.py](scripts/check_trees.py) | [Exact checks](results/check_trees.txt) |
| Section 3.2, stretched exponential example | [finite_sizes.py](scripts/finite_sizes.py) | [Results at 500 and 20,000 vertices](results/finite_sizes.txt) |
| Figure 1, two interpretations of the path 5 → 3 → 1 | [TikZ source](figures/ECP_Descent_Path.tex) | [Figure 1](figures/ECP_Descent_Path.pdf) |
| Section 4.3, table at two million leaves and direct evaluation up to fifty million | [finite_sizes.py](scripts/finite_sizes.py) | [Table and comparisons](results/finite_sizes.txt) and [CSV](results/depth_two.csv) |
| Figure 2, probability of a leaf within two edges of the root | [plot_depth.py](scripts/plot_depth.py) | [Figure 2](figures/depth_two.pdf) |

## Reproducing the calculations

Use a fresh checkout of the release. Run the commands from the repository root with Python 3.12. The reference run used Python 3.12.16 and the versions in `requirements.txt`. Keep Python assertions enabled.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/check_trees.py
python scripts/column_bound.py
python scripts/finite_sizes.py --quick
```

On Windows, activate the environment with `.venv\Scripts\Activate.ps1` in PowerShell. The exact enumeration script uses only the Python standard library. For each of six kernels it checks all 5,040 parent sequences at size eight and 300 pairs of times and levels. It also examines 6,918 ordered binary tree shapes with one to ten leaves. The quick numerical run checks direct and convolution recursions through 200 leaves and leaves the published CSV untouched.

For the full table and Figure 2, run

```bash
python scripts/finite_sizes.py
python scripts/plot_depth.py
```

The full calculation uses arrays with up to 50 million entries. Allow at least 1 GB of free memory. The first command prints the results and rewrites [depth_two.csv](results/depth_two.csv). The second rewrites the PDF of Figure 2. To redraw Figure 2 from the archived CSV, run the second command alone. Compare the printed results to the text files above. Final floating-point digits may vary across platforms.

Figure 1 is a schematic drawing. It can be compiled independently using pdfLaTeX with the standalone, Bera, TikZ and AMS math packages.

```bash
pdflatex -halt-on-error -output-directory=figures figures/ECP_Descent_Path.tex
```

## Reading the results

For a critical beta-splitting tree with $n$ leaves, $Y_h(n)$ counts leaves at distance at most $h$ from the root and $\delta_n$ denotes the minimum depth. In the table, $m_h$ is the mean of $Y_h(n)$, $v_h$ is the probability that $\delta_n\le h$, and $s_h$ is the probability of exactly one leaf within $h$ edges with that leaf at depth $h$. The final column is $s_h/v_h$.

The CSV contains 104 increasing sample sizes. Its columns give the number of leaves (`n`), expected root degree for inverse-age weights (`A`), harmonic number (`H`), mean count (`m2`), hit probability (`v2`), leading approximation (`b2`) and two-term approximation (`corrected`). The last two columns are $\log\log n/\log n$ and $(A_n+3/2)/H_n$.

At 50 million leaves the direct recursion gives $v_2(n)=0.2766905095$ to ten decimal places. The absolute relative errors of the two approximations are 41.4% and 4.5%. The script prints signed relative errors as fractions.

## Integrity and earlier versions

To verify the downloaded files before regenerating outputs, run `sha256sum -c checksums.sha256` from the repository root on Linux. Generated PDF metadata may depend on the local TeX installation. For citation details see [CITATION.cff](CITATION.cff).

[Version 1.1.1](https://github.com/mgalazka84/fixed-level-age-trees/releases/tag/v1.1.1) accompanies the earlier manuscript *Fixed-level profiles in age-dependent recursive trees*. Its original [instructions](https://github.com/mgalazka84/fixed-level-age-trees/blob/v1.1.1/README.md) describe the retained scripts `verify_recurrence.py`, `verify_variance.py` and `make_root_attachment_figure.py`. The root-attachment comparison belongs to that earlier version. The current Figure 1 is the path diagram linked above.

The source was prepared with AI assistance. Checks use exact finite-tree enumeration and finite-sum comparisons.
