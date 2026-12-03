%% Consistency test of the modified moments of the oscillatory kernels
%  Compares the moments used by fie_vp_solve.m / fie_lagrange_solve.m for
%  kind=3 (cos(om*x)), i.e. mom_oscillatory_basis.m, with the integrals
%  int p_k(v^{al,be},x) cos(om*x) w(x) dx computed by a high order
%  Gauss-Jacobi rule with respect to w.  Cases: Example 6.5 (w = Chebyshev
%  weight) and Example 6.6 (w ~= Chebyshev weight).
%  Note: the accuracy of this check is limited by the double precision quadrature
%  (about 1e-12); for a check at the level of machine precision, with a
%  high-precision reference, see test_oscillatory_moments_vpa.m and
%  tests/python/verify_oscillatory_moments_mp.py.
%  Expected: relative errors below 1e-10.
setup_paths;

cases = struct('al',{-1/2, 1/2},'be',{-1/2, 1/2},'rho',{-1/2, 2/3},'sig',{-1/2,-2/3},'om',{25,1500});
m = 40; Nq = 2500;
for c = 1:numel(cases)
    al = cases(c).al; be = cases(c).be; rho = cases(c).rho; sig = cases(c).sig; om = cases(c).om;

    % reference: quadrature
    [xq,wq] = gauss_jacobi_rule(jacobi_rule_id(rho,sig),Nq,rho,sig,0,0);
    Pv = jacobi_orthonormal(m,al,be,xq');                 % Nq x (m+1)
    ref = (wq.*cos(om*xq))*Pv;                            % 1 x (m+1)

    M = mom_oscillatory_basis(m,rho,sig,al,be,3,om);
    err = norm(M-ref,inf)/norm(ref,inf);
    fprintf('om=%g, w=v^{%.3g,%.3g}, v=v^{%.3g,%.3g}: relative error of the moments = %.2e\n',om,rho,sig,al,be,err);
end
