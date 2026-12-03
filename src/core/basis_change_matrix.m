% =========================================================================
% file basis_change_matrix.m
%
% Scope: This function computes the (lower triangular) matrix C of order
%        m+1 whose entries are the Fourier coefficients
%
%            C(k,j) = int_{-1}^{1} p_k(v^{al,be},x) p_j(w,x) w(x) dx,
%
%        where p_k(v^{al,be}) and p_j(w) are the orthonormal Jacobi polynomials
%        of weights v^{al,be}(x)=(1-x)^al(1+x)^be and w(x)=(1-x)^rho(1+x)^sig,
%        respectively.  Hence p_k(v^{al,be}) = sum_{j<=k} C(k,j) p_j(w).
%        The integrals are computed exactly by an (m+1)-point Gauss-Jacobi
%        rule with respect to w.
%
% Call: C = basis_change_matrix(m,al,be,rho,sig)
%
% Input: m - maximum degree of the polynomials
%        al,be - exponents of the first Jacobi weight
%        rho,sig - exponents of the second Jacobi weight w
%
% Output: C - lower triangular matrix of order m+1
%
% Notes: Used to pass from modified moments with respect to p_k(w) to
%        modified moments with respect to p_k(v^{al,be}) (see Section 5 of
%        the manuscript, Proposition 5.1).
%
% Requires: gauss_jacobi_rule.m, jacobi_orthonormal.m, jacobi_rule_id.m
% =========================================================================

function C = basis_change_matrix(m,al,be,rho,sig)

    ic = jacobi_rule_id(rho,sig);
    [x,l] = gauss_jacobi_rule(ic,m+1,rho,sig,[],0);
    Pv = jacobi_orthonormal(m,al,be,x')';
    L = diag(l);
    Pw = jacobi_orthonormal(m,rho,sig,x');
    C = Pv*L*Pw;
    C = tril(C);

end
