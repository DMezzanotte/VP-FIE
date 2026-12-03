% =========================================================================
% file mom_oscillatory_basis.m
%
% Scope: Modified moments of the oscillatory kernels sin(om*x), cos(om*x)
%
%            Mt_k = int_{-1}^{1} p_k(v^{al,be},x) eta(om*x) w(x) dx,   k=0,...,m,
%
%        with respect to the orthonormal Jacobi polynomials p_k(v^{al,be}) and
%        the weight w(x)=(1-x)^rho(1+x)^sig.  The moments with respect to the
%        Chebyshev polynomials of the first kind T_j (mom_oscillatory_cheb.m,
%        which already includes the weight w) are combined with the Fourier
%        coefficients of p_k(v^{al,be}) in the Chebyshev basis,
%
%            p_k(v^{al,be}) = sum_{j<=k} c_{k,j} T_j,
%            c_{k,j} = int p_k(v^{al,be}) T_j (1-x^2)^(-1/2) dx,
%
%        computed by basis_change_matrix(m,al,be,-1/2,-1/2).
%        (Note: the change of basis is with respect to the Chebyshev basis
%        and NOT with respect to p_j(w): the moments are Chebyshev moments.)
%
% Call: row = mom_oscillatory_basis(m,rho,sig,al,be,kind,om)
%
% Input: m - maximum degree
%        rho,sig - exponents of the weight w
%        al,be - exponents of the Jacobi weight defining p_k
%        kind - 2: sin(om*x),  3: cos(om*x)
%        om - frequency
%
% Output: row - row vector of length m+1 with Mt_0,...,Mt_m
%
% Requires: mom_oscillatory_cheb.m, basis_change_matrix.m
% =========================================================================

function row = mom_oscillatory_basis(m,rho,sig,al,be,kind,om)

    [momcos,momsin] = mom_oscillatory_cheb(m,rho,sig,om);
    if kind==2
        mom = momsin;
    elseif kind==3
        mom = momcos;
    else
        error('mom_oscillatory_basis:kind','kind must be 2 or 3.')
    end
    C = basis_change_matrix(m,al,be,-1/2,-1/2);   % C(k,j): coefficient of T_j in p_k
    row = (C*mom(:))';

end
