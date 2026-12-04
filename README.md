# VP-FIE: de la Vallée Poussin type approximation for solving some Fredholm integral equations

MATLAB codes accompanying the paper

> D. Mezzanotte, D. Occorsio, M. Pezzella, W. Themistoclakis,
> *De la Vallée Poussin type approximation for solving some Fredholm integral equations*,
> Mathematics and Computers in Simulation (submitted).

The codes solve equations of the form

    f(y) - nu * int_{-1}^{1} f(x) k(x,y) w(x) dx = g(y),   w(x) = (1-x)^rho (1+x)^sig,

in the weighted space C_u (u(x) = (1-x)^gamma (1+x)^delta) by

* the **VP-method** (de la Vallée Poussin quasi-projector, parameter m = floor(theta*n)), and
* the **L-method** (Lagrange projection method of De Bonis and Mastroianni, SIAM J. Numer. Anal. 44 (2006)),

for weakly singular (`|x-y|^mu`, `log|x-y|`) and highly oscillatory (`sin(om x)`, `cos(om x)`) kernels.

## Requirements

* MATLAB R2020a or later (R2025b was used for the manuscript).
* Symbolic Math Toolbox (built-in `hypergeom`), used for the oscillatory moments (Examples 6.5, 6.6)
  and for the Chebyshev weakly singular moments (Example 6.2).

## Quick start

```matlab
cd VP-FIE
setup_paths           % adds src/, examples/, tests/ to the path
example_6_3           % one example, or
run_all_examples      % everything (figures + tables)
```

Tables are written to `results/tables/*.txt` (LaTeX rows `n & ... \\`), figures to `results/figures/` (`.fig` and `.pdf`).

## Repository layout

```
setup_paths.m             path setup
run_all_examples.m        reproduces all tables and figures
src/core/                 solvers and Jacobi tools
  fie_vp_solve.m            VP-method
  fie_lagrange_solve.m      L-method
  gauss_jacobi_rule.m       Gauss-Jacobi nodes and Christoffel numbers
  jacobi_orthonormal.m      orthonormal Jacobi polynomials
  jacobi_recurrence_coeffs.m, jacobi_rule_id.m
  basis_change_matrix.m     change of basis p_k(w) -> p_k(v^{alpha,beta})  (Proposition 5.1)
src/moments/              modified moments (Section 5)
  modified_moments.m        driver (kind = 1,2,3,7)
  mom_weakly_singular.m, mom_aux_term.m, hyp2f1_series.m   |x-y|^mu, Jacobi basis
  mom_weakly_singular_cheb.m                               |x-y|^mu, Chebyshev basis (alpha=beta=-1/2)
  mom_oscillatory_cheb.m, mom_oscillatory_basis.m          sin/cos kernels (Chebyshev moments -> p_k(v^{alpha,beta}))
  mom_log_legendre.m                                       log|x-y|, w=1
src/utils/                experiment driver, residual (fie_residual.m), example parameters, tables, plots
examples/                 one script per example of the manuscript + Figure 1
tests/                    test_oscillatory_moments.m (moments), test_residual.m (residual quadrature)
docs/expected_tables.md   tables of the manuscript, for comparison
```

## Examples and manuscript

| Script | Manuscript | Kernel / weights | Output |
|---|---|---|---|
| `figure_1.m` | Fig. 1 | VP vs Lagrange interpolation, n=80, theta=0.2 | Fig. 1 |
| `example_6_1.m` | Ex. 6.1 | `|x-y|^{-1/5}`, w=v^{3/4,3/4} | Table 1, Fig. 2 |
| `example_6_2.m` | Ex. 6.2 | `|x-y|^{-1/2}`, w=1 | Table 2 |
| `example_6_3.m` | Ex. 6.3 | `|x-y|^{-1/4}`, w=v^{3/4,3/4} | Table 3 |
| `example_6_4.m` | Ex. 6.4 | `|x-y|^{2/3}`, w=v^{1/2,1/2} | Table 4, Fig. 3 |
| `example_6_5.m` | Ex. 6.5 | `sin(25x)`, w=v^{-1/2,-1/2} | Table 5 |
| `example_6_6.m` | Ex. 6.6 | `cos(1500x)`, w=v^{2/3,-2/3} | Table 6, Fig. 4 |
| `example_6_7.m` | Ex. 6.7 | `log|x-y|`, w=1 | Table 7 |
| `example_6_8.m` | Ex. 6.8 | `log|x-y|`, w=1 | Table 8, Fig. 5 |

## Residuals

When the exact solution is unknown (Examples 6.1, 6.4, 6.6, 6.8) the tables contain an extra column `res`:
the maximum on 201 equispaced points of [-0.99,0.99] (plus the point where `g` is not smooth) of the weighted residual
`|u(y)(f_n(y) - nu (K f_n)(y) - g(y))|`, where `K f_n` is computed by quadrature rules independent of the
method and of the modified moments (`src/utils/fie_residual.m`). The residual of the reference solution
(n=1024) is appended at the end of each table file. `tests/test_residual.m` checks the quadrature on the
examples with known solution.

## Tests

* `tests/test_residual.m`: the residual of the exact solution (Examples 6.2, 6.3, 6.5, 6.7) must be (numerically) zero.
* `tests/test_oscillatory_moments.m`: compares the modified moments of the oscillatory kernels with a double precision Gauss-Jacobi
  quadrature (Example 6.5: w = Chebyshev weight; Example 6.6: w different from the Chebyshev weight); the accuracy of the check is
  limited by the quadrature (about 1e-12).
* `tests/test_oscillatory_moments_vpa.m`: rounding error of the double precision moments with respect to the same recurrence in
  50-digit arithmetic (Symbolic Math Toolbox).
* Notebooks with the code and the results: `tests/python/verify_oscillatory_moments_nootebook.ipynb` (Python, executed, with error-versus-degree plots and a table comparing MATLAB, Mathematica and Python) and `tests/mathematica/verify_oscillatory_moments_notebook.nb` (Mathematica: it loads the package `verify_oscillatory_moments.wl` from the same folder and runs the tests; the output obtained is saved in it).
* `tests/mathematica/verify_oscillatory_moments.wl` (Mathematica): the same check as the Python script below, written as a Wolfram Language package (`Get[...]` loads the functions without running anything; `wolframscript -file` runs the test cases).
* `tests/python/verify_oscillatory_moments_mp.py` (Python, mpmath): the initial values and the recurrence in 60 digits are validated
  against a direct 32-digit quadrature of the integrals, for symmetric and nonsymmetric Jacobi weights.

Reference outputs are listed into the file `docs/residual_results.md`.

## Reproducibility notes

* The moments of the oscillatory kernels are computed with respect to the Chebyshev polynomials and converted to
  p_k(v^{alpha,beta}) with the coefficients in the Chebyshev basis (`mom_oscillatory_basis.m`).
  Even when w differs from the Chebyshev weight, the change of basis is always taken with respect to the Chebyshev basis.
* The tables obtained by `run_all_examples` are listed in `docs/expected_tables.md`; the residual results in `docs/residual_results.md`.
* Differences at the level of machine precision (e.g. Tables 5 and 7) may occur on different platforms or MATLAB versions.

## Conventions

* Evaluation grid: 1000 equispaced points in [-0.99, 0.99]; errors are weighted, `|u(y)(f*(y)-f_n(y))|`.
* `m = floor(theta*n)` (`vp_param_m.m`; field `m_rule` of `example_problem.m`). For m = 0 and m = 1 the VP-method coincides with the L-method.
* When the exact solution is unknown, the reference solution is computed with n = 1024 and theta = 0.5
  (VP-method for the VP errors, L-method for the L errors).
* Kernel types (`kind`): 1 = `|x-y|^mu`, 2 = `sin(om x)`, 3 = `cos(om x)`, 7 = `log|x-y|` (w = 1).

## License

This project is released under the MIT License. See the LICENSE file for details.
