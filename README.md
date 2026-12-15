# Block-Permanent Dominance in All Orders and Resolution of Lieb's Permanental Dominance Conjecture

> [!WARNING]
> **Post-release erratum notice (December 16, 2026):** Independent verification after release identified an algebraic error in the cubic ($a = 3$) common-covariance lemma (`sec_a3_cubic.tex`, equation `c:field`), where $s_i(S)^2 = \beta A_i^2 / y_i^2$ yields $\log(c A_i^2 / y_i^2)$ rather than $\log(c A_i / y_i^2)$, omitting a negative term $\beta \sum_i A_i \log A_i$. This affects the $a = 3$ closure (Section 4) and the all-order / all-subgroup conclusions (Theorems 1.1–1.2 for $a = 3$). Sections 2–3 ($a = 4$ and $a = 2$, published separately with verified certificates) and the independent cubic components (two-packet rescaled-root estimate, matching bound, alternating-path bounds, and hybrid permutation entropy bound) are unaffected. A corrected revision is actively under preparation.


**Qian Peng and Peiwei Wu** · [Read the paper](main.pdf)

Let $A=(A_{ij})_{i,j=1}^b\succeq 0$ be a complex Hermitian positive semidefinite matrix partitioned into $b\ge 1$ equal square blocks of order $a\ge 2$ (with the signed identity holding at $a=1$). We prove that for $a\in\{2,3,4\}$ and every $b\ge 1$ and Gram dimension $d\ge 1$ (with no restrictions on rank or internal block correlations),
$$\operatorname{per} A \;\ge\; \operatorname{per}\bigl[|\operatorname{per} A_{ij}|\bigr]_{i,j=1}^b \;\ge\; \operatorname{per}\bigl[\operatorname{per} A_{ij}\bigr]_{i,j=1}^b \;\ge\; 0,$$
and characterize equality for $a=2$. Combined with our $a\ge 5$ modulus theorem (`doi:10.5281/zenodo.25216992`), this resolves the inequality part of Marcus's 1965 block-permanent conjecture for all $a,b\ge 1$. Combined with our subgroup reduction (`doi:10.5281/zenodo.25216165`) and its finite-group pillars, this resolves Lieb's 1966 permanental dominance conjecture for every subgroup $K\le S_n$ and every irreducible character $\chi$.

## Files

- `main.tex`, `sec_framework.tex`, `sec_a4_quartic.tex`, `sec_a2_quadratic.tex`, `sec_a3_cubic.tex`: complete manuscript sources.
- `main.pdf`: compiled manuscript.
- `verify/`: standalone reproducible C++17 and Python certificate verifiers for orders $a=4$, $a=2$, and $a=3$.

## Build and verify

Run the commands from the repository root. Building the paper requires Tectonic. The complete verification uses Python 3.9 or later, a POSIX shell and a C++17 compiler. The cubic certificate uses only the Python standard library. Make sure `python3` on your path is at least 3.9.

```sh
tectonic -Z continue-on-errors=false main.tex
python3 -I -B -W error verify/verify_all.py
```

The driver runs orders 3, 2 and 4 and stops on the first failure. To run one order independently, use the corresponding command below.

```sh
# Order 2
bash verify/a2/verify.sh

# Order 3
bash verify/a3/verify.sh

# Order 4
python3 -I -B -W error verify/a4/verify.py
```

For order 3, `check_constants.py` checks the radial and receiver estimates, the matching weight and both tails. Then `check_edges.py` verifies the bounded range using integer enclosures. The reference run in `verify/a3/VERIFIED.log` visits 245,230 nodes with zero unresolved leaves.

To check the files against the SHA-256 manifest, run

```sh
(cd verify && shasum -a 256 -c SHA256SUMS)
```
