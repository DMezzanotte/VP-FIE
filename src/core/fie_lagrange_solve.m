% =========================================================================
% file fie_lagrange_solve.m
%
% Scope: This function computes the approximate solution of the second kind
%        Fredholm integral equation (FIE)
%
%            f(y) - nu * int_{-1}^{1} f(x) k(x,y) w(x) dx = g(y),   y in (-1,1),
%
%        by the Lagrange projection method based on interpolation at the
%        zeros of the orthogonal polynomial p_n(v^{al,be}) (L-method of
%        De Bonis and Mastroianni, SIAM J. Numer. Anal. 44 (2006)).
%        The weighted solution u*f_n^L is returned.
%
% Call: [fu,c,fh] = fie_lagrange_solve(n,al,be,rho,sig,ga,de,nu,y,kind,mu,om,g)
%
% Input: n - number of Jacobi nodes (order of the linear system)
%        al,be - exponents of the Jacobi weight v(x)=(1-x)^al(1+x)^be
%                (al,be>-1) defining the Lagrange operator
%        rho,sig - exponents of the weight w(x)=(1-x)^rho(1+x)^sig
%                  (rho,sig>-1) in the integral operator K
%        ga,de - exponents of the Jacobi weight u(x)=(1-x)^ga(1+x)^de
%                (ga,de>=0) of the weighted space C_u
%        nu - scalar multiplying the integral operator
%        y - column vector of the evaluation points
%        kind - kernel type (see modified_moments.m)
%        mu - exponent of the weakly singular kernel (kind=1)
%        om - frequency of the oscillatory kernels (kind=2,3)
%        g - function handle of the right-hand side
%
% Output: fu - weighted approximate solution u(y)*f_n^L(y) at the points y
%         c - condition number, in the infinity norm, of the linear system
%         fh - (optional) handle fh(z) evaluating the approximate solution f_n
%              (without the weight u) at a column vector z of points in [-1,1]
%
% Notes: In the numerical tests of the manuscript al=rho and be=sig.
%        This function coincides with fie_vp_solve.m when m=1.
%
% Requires: jacobi_rule_id.m, gauss_jacobi_rule.m, jacobi_orthonormal.m,
%           modified_moments.m, mom_oscillatory_basis.m, mom_weakly_singular_cheb.m,
%           basis_change_matrix.m
% =========================================================================

function [fu,c,fh] = fie_lagrange_solve(n,al,be,rho,sig,ga,de,nu,y,kind,mu,om,g)

    %--------------------Computation of the nodes-----------------------
    ic = jacobi_rule_id(al,be);
    [x,l] = gauss_jacobi_rule(ic,n,al,be,0,0);

    %-------------Diagonal matrix of the space weight u-----------------
    u = @(gam,del,t) (1-t).^gam.*(1+t).^del;
    U = diag(u(ga,de,x));

    %-----------------------Right-hand side-----------------------------
    b = U*g(x');

    %---------Matrix of coefficients for Fredholm operator--------------
    P = jacobi_orthonormal(n-1,al,be,x')';
    if kind==1
        if al==rho && be==sig
            M = modified_moments(n-1,x',rho,sig,kind,mu,om);
        else
            if al==-1/2 && be==-1/2
                M = mom_weakly_singular_cheb(n-1,x',rho,sig,mu);
            else
                M = modified_moments(n-1,x',rho,sig,kind,mu,om);
                C = basis_change_matrix(n-1,al,be,rho,sig)';
                M = M*C;
            end
        end
    elseif kind==2 || kind==3
        M = repmat(mom_oscillatory_basis(n-1,rho,sig,al,be,kind,om),n,1);
    else
        if al==rho && be==sig
            M = modified_moments(n-1,x',rho,sig,kind,mu,om);
        else
            M = modified_moments(n-1,x',rho,sig,kind,mu,om);
            C = basis_change_matrix(n-1,al,be,rho,sig)';
            M = M*C;
        end
    end

    %-----------Diagonal matrix of the Christoffel numbers--------------
    L = diag(l);

    %---------------Coefficients matrix of the system-------------------
    K = M*P*L;
    A = eye(n)-nu*U*K/U;

    %----------Condition number and solution of the system-------------
    c = cond(A,inf);
    a = A\b;

    %-------------------Approximated solution--------------------------
    Py = jacobi_orthonormal(n-1,al,be,y);
    f = (Py*P*L/U)*a;
    fu = f.*u(ga,de,y);

    %------Handle for the evaluation of f_n at other points (residual)-----
    if nargout>2
        fh = @(z) (jacobi_orthonormal(n-1,al,be,z)*P*L/U)*a;
    end

end
