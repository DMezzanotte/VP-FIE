% =========================================================================
% file modified_moments.m
%
% Scope: This function computes the modified moments
%
%            M_j(y) = int_{-1}^{1} k(x,y) p_j(x) w(x) dx,   j=0,...,m,
%
%        where p_j is an orthonormal polynomial and w(x)=(1-x)^al(1+x)^be is a
%        Jacobi weight, evaluated at a vector of points y.  The family
%        {p_j} depends on the kernel (see "kind" below).
%
% Call: M = modified_moments(m,z,al,be,kind,lam,om)
%
% Input: m - maximum degree
%        z - column vector of points y at which the moments are evaluated
%        al,be - exponents of the Jacobi weight w(x)=(1-x)^al(1+x)^be
%        kind - kernel type
%               kind=1  k(x,y)=|x-y|^lam, lam>-1, lam~=0   (weakly singular)
%                       p_j = orthonormal Jacobi polynomials of weight w
%               kind=2  k(x,y)=sin(om*x)                    (oscillatory)
%                       p_j = orthonormal Chebyshev polynomials of the 1st kind
%               kind=3  k(x,y)=cos(om*x)                    (oscillatory)
%                       p_j = orthonormal Chebyshev polynomials of the 1st kind
%               kind=7  k(x,y)=log|x-y|                     (logarithmic)
%                       w=1 is assumed (al=be=0); p_j = orthonormal Legendre polynomials
%        lam - exponent of the weakly singular kernel (kind=1 only)
%        om - frequency of the oscillatory kernels (kind=2,3 only)
%
% Output: M - matrix of size length(z) x (m+1); the i-th row contains the
%             moments M_j(z(i)), j=0,...,m
%
% Requires: mom_weakly_singular.m, mom_oscillatory_cheb.m, mom_log_legendre.m
% =========================================================================

function M = modified_moments(m,z,al,be,kind,lam,om)

    n = length(z);
    M = zeros(n,m+1);
    switch kind
        case 1
            for k=1:n
                M(k,:) = mom_weakly_singular(m,z(k),al,be,lam);
            end
        case 2
            [~,mom] = mom_oscillatory_cheb(m,al,be,om);   % sine moments
            M = repmat(mom',n,1);
        case 3
            [mom,~] = mom_oscillatory_cheb(m,al,be,om);   % cosine moments
            M = repmat(mom',n,1);
        case 7
            M = mom_log_legendre(m,z);
        otherwise
            error('modified_moments:kind','Unsupported kernel kind (%d).',kind)
    end

end
