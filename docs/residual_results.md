# Residuals for the examples with unknown exact solution

The residual `res` is the maximum of `|u(y)(f_n(y) - nu (K f_n)(y) - g(y))|` on 201 equispaced points of
[-0.99, 0.99] plus the point where `g` is not smooth (`src/utils/fie_residual.m`). `K f_n` is computed by
quadrature rules independent of the VP/L-methods and of the modified moments. The reference solution is the
one with n = 1024, theta = 0.5 (m = 512).

Summary (ratio residual / error):

* n <= 256: the ratio is between 0.62 and 1.07 in Examples 6.1, 6.4, 6.6 and 6.8 (residual and error agree within a factor 1.6).
* n = 512: the ratio is between 0.41 and 1.36; the errors are of the same order as the residual of the reference
  solution, so they are accurate up to a factor of about 2.5.
* Residuals of the reference solutions: between 3.4e-11 (Ex. 6.4, L-method) and 2.2e-8 (Ex. 6.1, VP-method).

Independent checks of the code (see `tests/`):

* `test_residual`: residual of the exact solution = 4.97e-07 (Ex. 6.2), 5.56e-14 (Ex. 6.3), 2.66e-15 (Ex. 6.5), 9.55e-15 (Ex. 6.7)
  (the exact solutions of Examples 6.2 and 6.3 are not polynomials, so the quadrature converges only algebraically).
* `test_oscillatory_moments`: relative error of the oscillatory moments = 2.15e-11 (om=25, Chebyshev weight),
  1.38e-12 (om=1500, w=v^{2/3,-2/3}).

**Example 6.1 (theta*=0.1)**

| n | e VP | mean VP | cond VP | res VP | e L | mean L | cond L | res L |
|---|---|---|---|---|---|---|---|---|
| 8 | 8.18e-03 | 4.04e-03 | 1.82 | 8.00e-03 | 8.18e-03 | 4.04e-03 | 1.82 | 8.00e-03 |
| 16 | 2.67e-04 | 5.61e-05 | 1.96 | 2.61e-04 | 2.67e-04 | 5.61e-05 | 1.96 | 2.61e-04 |
| 32 | 5.01e-05 | 4.85e-06 | 2.04 | 4.95e-05 | 4.82e-05 | 6.33e-06 | 2.04 | 4.75e-05 |
| 64 | 9.39e-06 | 4.81e-07 | 2.09 | 9.32e-06 | 9.60e-06 | 7.70e-07 | 2.09 | 9.54e-06 |
| 128 | 1.34e-06 | 5.37e-08 | 2.11 | 1.09e-06 | 1.37e-06 | 1.01e-07 | 2.11 | 1.12e-06 |
| 256 | 2.97e-07 | 4.09e-09 | 2.13 | 2.95e-07 | 2.94e-07 | 8.99e-09 | 2.13 | 2.93e-07 |
| 512 | 5.16e-08 | 3.28e-10 | 2.14 | 7.01e-08 | 5.70e-08 | 5.34e-10 | 2.14 | 6.91e-08 |

Residual of the reference solution (n=1024): VP 2.18e-08, L 1.41e-08

**Example 6.4 (theta*=0.3)**

| n | e VP | mean VP | cond VP | res VP | e L | mean L | cond L | res L |
|---|---|---|---|---|---|---|---|---|
| 16 | 1.66e-04 | 4.87e-05 | 1.60 | 1.62e-04 | 6.23e-05 | 1.61e-05 | 1.60 | 6.25e-05 |
| 32 | 3.80e-06 | 3.36e-07 | 1.61 | 3.76e-06 | 4.33e-06 | 9.54e-07 | 1.61 | 4.32e-06 |
| 64 | 6.67e-07 | 3.56e-08 | 1.61 | 6.65e-07 | 5.14e-07 | 4.51e-08 | 1.61 | 5.03e-07 |
| 128 | 2.14e-08 | 8.61e-10 | 1.62 | 1.69e-08 | 2.88e-08 | 3.41e-09 | 1.62 | 2.45e-08 |
| 256 | 5.56e-09 | 7.82e-11 | 1.62 | 5.40e-09 | 4.35e-09 | 1.16e-10 | 1.62 | 4.24e-09 |
| 512 | 1.18e-10 | 1.84e-12 | 1.62 | 4.85e-11 | 2.20e-10 | 9.57e-12 | 1.62 | 1.00e-10 |

Residual of the reference solution (n=1024): VP 7.16e-11, L 3.39e-11

**Example 6.6 (theta*=0.3)**

| n | e VP | mean VP | cond VP | res VP | e L | mean L | cond L | res L |
|---|---|---|---|---|---|---|---|---|
| 8 | 3.61e-03 | 9.59e-04 | 1.02 | 3.61e-03 | 3.43e-03 | 9.77e-04 | 1.01 | 3.43e-03 |
| 16 | 4.76e-04 | 8.33e-05 | 1.02 | 4.75e-04 | 6.08e-04 | 8.64e-05 | 1.01 | 6.07e-04 |
| 32 | 4.80e-05 | 4.96e-06 | 1.03 | 4.76e-05 | 7.69e-05 | 8.90e-06 | 1.01 | 7.69e-05 |
| 64 | 1.83e-05 | 7.45e-07 | 1.03 | 1.83e-05 | 1.13e-05 | 9.91e-07 | 1.02 | 1.09e-05 |
| 128 | 2.88e-06 | 6.11e-08 | 1.02 | 2.89e-06 | 1.72e-06 | 8.46e-08 | 1.03 | 1.56e-06 |
| 256 | 3.22e-07 | 4.22e-09 | 1.03 | 3.21e-07 | 3.60e-07 | 4.93e-09 | 1.03 | 3.85e-07 |
| 512 | 1.81e-08 | 2.11e-10 | 1.04 | 2.44e-08 | 3.70e-08 | 7.31e-10 | 1.04 | 3.87e-08 |

Residual of the reference solution (n=1024): VP 1.42e-08, L 8.09e-09

**Example 6.8 (theta = 0.1 | 0.5)**

| n | e | mean | cond | res | e | mean | cond | res |
|---|---|---|---|---|---|---|---|---|
| 8 | 5.34e-03 | 1.42e-03 | 1.36 | 5.48e-03 | 1.50e-02 | 4.85e-03 | 1.35 | 1.55e-02 |
| 16 | 1.58e-03 | 1.07e-04 | 1.41 | 1.46e-03 | 2.69e-03 | 1.86e-04 | 1.40 | 2.49e-03 |
| 32 | 2.08e-04 | 1.13e-05 | 1.42 | 1.96e-04 | 1.92e-04 | 1.30e-05 | 1.42 | 1.20e-04 |
| 64 | 3.76e-05 | 7.70e-07 | 1.44 | 3.76e-05 | 4.43e-05 | 1.12e-06 | 1.44 | 4.05e-05 |
| 128 | 3.42e-06 | 5.82e-08 | 1.47 | 3.43e-06 | 5.12e-06 | 9.14e-08 | 1.47 | 5.12e-06 |
| 256 | 1.25e-07 | 4.00e-09 | 1.48 | 1.14e-07 | 2.51e-07 | 7.18e-09 | 1.48 | 2.26e-07 |
| 512 | 1.88e-08 | 3.53e-10 | 1.49 | 1.03e-08 | 2.38e-08 | 6.11e-10 | 1.49 | 1.92e-08 |

Residual of the reference solution (n=1024): VP 4.73e-09
