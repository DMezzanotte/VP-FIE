% =========================================================================
% file fie_vp_solve.m
%
% Scope: This function computes the approximate solution of the second kind
%        Fredholm integral equation (FIE)
%
%            f(y) - nu * int_{-1}^{1} f(x) k(x,y) w(x) dx = g(y),   y in (-1,1),
%
%        i.e. (I - nu K) f = g, by the de la Vallee Poussin (VP) method.
%        The equation is solved in the weighted space C_u, and the
%        weighted solution u*f_n^m is returned.
%
% Call: [fu,c,fh] = fie_vp_solve(n,m,al,be,rho,sig,ga,de,nu,y,kind,mu,om,g)
%
% Input: n - number of Jacobi nodes (order of the linear system)
%        m - parameter of the VP operator, 1<m<n (in the numerical tests
%            m = floor(theta*n), 0<theta<1; m=0 and m=1 give the Lagrange operator)
%        al,be - exponents of the Jacobi weight v(x)=(1-x)^al(1+x)^be
%                (al,be>-1) defining the VP operator
%        rho,sig - exponents of the weight w(x)=(1-x)^rho(1+x)^sig
%                  (rho,sig>-1) in the integral operator K
%        ga,de - exponents of the Jacobi weight u(x)=(1-x)^ga(1+x)^de
%                (ga,de>=0) of the weighted space C_u
%        nu - scalar multiplying the integral operator
%        y - column vector of the evaluation points
%        kind - kernel type (see modified_moments.m)
%               1 -> k(x,y)=|x-y|^mu   (weakly singular, mu>-1, mu~=0)
%               2 -> k(x,y)=sin(om*x)  (oscillatory)
%               3 -> k(x,y)=cos(om*x)  (oscillatory)
%               7 -> k(x,y)=log|x-y|   (logarithmic, requires rho=sig=0)
%        mu - exponent of the weakly singular kernel (kind=1)
%        om - frequency of the oscillatory kernels (kind=2,3)
%        g - function handle of the right-hand side
%
% Output: fu - weighted approximate solution u(y)*f_n^m(y) at the points y
%         c - condition number, in the infinity norm, of the linear system
%         fh - (optional) handle fh(z) evaluating the approximate solution f_n
%              (without the weight u) at a column vector z of points in [-1,1]
%
% Requires: jacobi_rule_id.m, gauss_jacobi_rule.m, jacobi_orthonormal.m,
%           modified_moments.m, mom_oscillatory_basis.m, mom_weakly_singular_cheb.m,
%           basis_change_matrix.m
% =========================================================================

function [fu,c,fh] = fie_vp_solve(n,m,al,be,rho,sig,ga,de,nu,y,kind,mu,om,g)

    %--------------------Computation of the nodes-----------------------
    ic = jacobi_rule_id(al,be);
    [x,l] = gauss_jacobi_rule(ic,n,al,be,0,0);

    %-------------Diagonal matrix of the space weight u-----------------
    u = @(gam,del,t) (1-t).^gam.*(1+t).^del;
    U = diag(u(ga,de,x));

    %-----------------------Right-hand side-----------------------------
    b = U*g(x');

    %---------Matrix of coefficients for Fredholm operator--------------
    P = jacobi_orthonormal(n+m-1,al,be,x')';
    if kind==1
        if al==rho && be==sig
            M = modified_moments(n+m-1,x',rho,sig,kind,mu,om);
        else
            if al==-1/2 && be==-1/2
                M = mom_weakly_singular_cheb(n+m-1,x',rho,sig,mu);
            else
                M = modified_moments(n+m-1,x',rho,sig,kind,mu,om);
                C = basis_change_matrix(n+m-1,al,be,rho,sig)';
                M = M*C;
            end
        end
    elseif kind==2 || kind==3
        M = repmat(mom_oscillatory_basis(n+m-1,rho,sig,al,be,kind,om),n,1);
    else
        if al==rho && be==sig
            M = modified_moments(n+m-1,x',rho,sig,kind,mu,om);
        else
            M = modified_moments(n+m-1,x',rho,sig,kind,mu,om);
            C = basis_change_matrix(n+m-1,al,be,rho,sig)';
            M = M*C;
        end
    end

    %-----------Coefficients of the VP operator (filter)----------------
    fil = ones(n+m,1);
    fil(n-m+2:end) = (n+m-(n-m+1:n+m-1))./(2*m);
    Phi = diag(fil);

    %-----------Diagonal matrix of the Christoffel numbers--------------
    L = diag(l);

    %---------------Coefficients matrix of the system-------------------
    K = M*Phi*P*L;
    A = eye(n)-nu*U*K/U;

    %----------Condition number and solution of the system-------------
    c = cond(A,inf);
    a = A\b;

    %-------------------Approximated solution--------------------------
    Py = jacobi_orthonormal(n+m-1,al,be,y);
    f = (Py*Phi*P*L/U)*a;
    fu = f.*u(ga,de,y);

    %------Handle for the evaluation of f_n at other points (residual)-----
    if nargout>2
        fh = @(z) (jacobi_orthonormal(n+m-1,al,be,z)*Phi*P*L/U)*a;
    end

end
