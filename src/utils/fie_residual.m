% =========================================================================
% file fie_residual.m
%
% Scope: Residual of an approximate solution f_n of the equation
%
%            f(y) - nu * int_{-1}^{1} f(x) k(x,y) w(x) dx = g(y),
%
%        namely the weighted residual
%
%            r_n(y) = u(y) * ( f_n(y) - nu*(K f_n)(y) - g(y) ),
%
%        evaluated on a set of test points.  The integral K f_n is computed
%        by quadrature rules that are independent of the VP/L-method and of
%        the modified moments, so that the residual is an independent check
%        of the computed solution.  Since f - f_n = (I-nu K)^(-1) r_n, a small
%        residual implies a small error, with the norm of the inverse operator
%        (bounded in terms of the condition number of the system) as constant.
%
% Call: [rmax,r,ytest] = fie_residual(fh,P,deg)
%       [rmax,r,ytest] = fie_residual(fh,P,deg,ytest)
%
% Input: fh - handle fh(z) evaluating the approximate solution f_n (without
%             the weight u) at a column vector z; it is the third output of
%             fie_vp_solve.m and fie_lagrange_solve.m
%        P - structure describing the equation (fields g,kind,mu,om,nu,
%            rho,sig,ga,de, as in fie_experiment.m)
%        deg - degree of the polynomial f_n (n+m-1 for the VP-method, n-1
%              for the L-method); it sets the order of the quadrature rules
%        ytest - (optional) column vector of test points; default: 201
%                equispaced points in [-0.99,0.99]
%
% Output: rmax - maximum of |r_n| on the test points
%         r - vector of the values of r_n(ytest)
%         ytest - test points
%
% Quadrature used for K f_n:
%   kind=1 (|x-y|^mu): the interval is split at x=y; on each piece a
%          Gauss-Jacobi rule takes into account both the singularity of the
%          kernel at x=y and the endpoint singularity of w; the remaining
%          factor is smooth.
%   kind=2,3 (sin/cos(om*x)): Gauss-Jacobi rule with respect to w with
%          order increasing with om (the integral does not depend on y).
%   kind=7 (log|x-y|, w=1): adaptive Gauss-Kronrod (MATLAB integral) on
%          the two pieces [-1,y] and [y,1].
%
% Requires: gauss_jacobi_rule.m
% =========================================================================

function [rmax,r,ytest] = fie_residual(fh,P,deg,ytest)

    if nargin<4 || isempty(ytest)
        ytest = linspace(-0.99,0.99,201)';
    end
    u = @(t) (1-t).^P.ga.*(1+t).^P.de;
    Nq = max(200,2*deg+100)+ceil(2*abs(P.om));
    Kf = zeros(size(ytest));

    switch P.kind
        case 1
            [t1,w1] = gauss_jacobi_rule(5,Nq,P.mu,P.sig,0,0);   % piece [-1,y]
            [t2,w2] = gauss_jacobi_rule(5,Nq,P.rho,P.mu,0,0);   % piece [y,1]
            for k = 1:numel(ytest)
                yk = ytest(k);
                xl = -1+(yk+1)*(1+t1')/2;
                Il = ((yk+1)/2)^(P.mu+P.sig+1)*sum(w1'.*fh(xl).*(1-xl).^P.rho);
                xr = yk+(1-yk)*(1+t2')/2;
                Ir = ((1-yk)/2)^(P.mu+P.rho+1)*sum(w2'.*fh(xr).*(1+xr).^P.sig);
                Kf(k) = Il+Ir;
            end
        case {2,3}
            [t,w] = gauss_jacobi_rule(5,Nq,P.rho,P.sig,0,0);
            x = t'; fx = fh(x);
            if P.kind==2
                Kf(:) = sum(w'.*fx.*sin(P.om*x));
            else
                Kf(:) = sum(w'.*fx.*cos(P.om*x));
            end
        case 7
            for k = 1:numel(ytest)
                yk = ytest(k);
                kern = @(x) (fh(x(:)).*log(abs(x(:)-yk))).';
                Kf(k) = integral(kern,-1,yk,'RelTol',1e-12,'AbsTol',1e-14) ...
                      + integral(kern,yk,1,'RelTol',1e-12,'AbsTol',1e-14);
            end
        otherwise
            error('fie_residual:kind','Unsupported kernel kind (%d).',P.kind)
    end

    r = u(ytest).*(fh(ytest)-P.nu*Kf-P.g(ytest));
    rmax = max(abs(r));

end
