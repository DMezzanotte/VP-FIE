% =========================================================================
% file mom_oscillatory_cheb_vpa.m
%
% Scope: Variable precision version of mom_oscillatory_cheb.m (same initial values
%        and same five-term recurrence), used only in the tests to measure the
%        rounding error of the double precision routine.
%
% Call: [momcos,momsin] = mom_oscillatory_cheb_vpa(N,al,be,omega,nd)
%
% Input: N - maximum degree
%        al,be - exponents of the Jacobi weight (the exact values of the double
%                precision numbers al,be are used)
%        omega - frequency
%        nd - number of digits of the variable precision arithmetic (e.g. 50)
%
% Output: momcos,momsin - column vectors (double) with the moments of the
%         orthonormal Chebyshev polynomials of the first kind, j=0,...,N
%
% Requires: Symbolic Math Toolbox (vpa, hypergeom)
% =========================================================================

function [momcos,momsin] = mom_oscillatory_cheb_vpa(N,al,be,omega,nd)

    oldd = digits(nd);
    a = vpa(sym(al,'f'),nd); b = vpa(sym(be,'f'),nd); w = vpa(sym(omega,'f'),nd);
    I = 1i*vpa(1,nd);

    B  = @(x,y) gamma(x)*gamma(y)/gamma(x+y);
    pot = 2^(a+b+1);
    m0 = pot*B(b+1,a+1)*exp(-I*w)*hypergeom(b+1,a+b+2,2*I*w);
    t1 = 2*pot*B(b+2,a+1)*exp(-I*w)*hypergeom(b+2,a+b+3,2*I*w);

    M = vpa(zeros(N+1,1),nd);          % M(k+1) = moment of T_k (not normalized)
    M(1) = m0;
    M(2) = t1-m0;
    r = I/w;
    M(3) = r*(2*(b+a+2)*M(2)-(2*b-2*a+I*w)*M(1));
    M(4) = r*(2*(b+a+3)*M(3)-(4*b-4*a+I*w)*M(2)+2*(b+a+1)*M(1));
    r = 1/(I*w);
    for n = 2:N-2
        dn = n+b+a+2; gn = n-b-a-2;
        M(n+3) = r*(-2*dn*M(n+2)+2*(2*b-2*a+I*w)*M(n+1)+2*gn*M(n))-M(n-1);
    end

    nrm = [1/sqrt(vpa(pi,nd)); sqrt(2/vpa(pi,nd))*ones(N,1)];
    M = M(1:N+1).*nrm;
    momcos = double(real(M));
    momsin = double(imag(M));
    digits(oldd);

end
