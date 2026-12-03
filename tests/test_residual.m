%% Test of fie_residual.m
%  The residual of the EXACT solution must be (numerically) zero.  This checks
%  the quadrature rules used for K f, independently of the VP/L-methods.
%  Examples with known exact solution: 6.2, 6.3 (weakly singular), 6.5
%  (oscillatory), 6.7 (logarithmic).  Expected values: tiny (<1e-5; the
%  exact solutions of 6.2 and 6.3 are not polynomials, so the quadrature
%  converges only algebraically).
setup_paths;
for k = [2 3 5 7]
    P = example_problem(k);
    rmax = fie_residual(P.exact,P,400);
    fprintf('Example 6.%d: max weighted residual of the exact solution = %.2e\n',k,rmax);
end
