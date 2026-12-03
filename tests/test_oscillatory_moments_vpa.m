%% Rounding error of the double precision moments of the oscillatory kernels
%  The moments of mom_oscillatory_cheb.m (double precision) are compared with the same
%  initial values and recurrence evaluated in 50-digit arithmetic
%  (mom_oscillatory_cheb_vpa.m, Symbolic Math Toolbox).  The 60-digit recurrence
%  was validated against a direct 32-digit quadrature of the integrals
%  (tests/python/verify_oscillatory_moments_mp.py).
%
%  For each case the script prints the error (relative to max|M_k|) of
%    - the first four moments (they start the recurrence): absolute error relative to the largest of them,
%    - the moments up to degree K: absolute error relative to max|M_k|.
%  The recurrence loses accuracy for degrees larger than about omega (see Section 5.3):
%  the cases below show both regimes.
setup_paths;

%        omega   rho    sigma   Kmax list
cases = {25,   -1/2,  -1/2,  [8 25 40];
         25,   -3/10,  4/5,  [8 25 40];
         1500,  2/3,  -2/3,  [40 200 600]};
nd = 50;
for c = 1:size(cases,1)
    om = cases{c,1}; rho = cases{c,2}; sig = cases{c,3}; Ks = cases{c,4};
    Kmax = max(Ks);
    [cd,sd] = mom_oscillatory_cheb(Kmax,rho,sig,om);
    [cv,sv] = mom_oscillatory_cheb_vpa(Kmax,rho,sig,om,nd);
    scale = max(max(abs(cv)),max(abs(sv)));
    % absolute error, scaled by the largest of the four moments (for symmetric weights the sine
    % moments of even degree and the cosine moments of odd degree vanish: pointwise relative errors are meaningless)
    e4 = max(max(abs(cd(1:4)-cv(1:4))),max(abs(sd(1:4)-sv(1:4))))/max(max(abs(cv(1:4))),max(abs(sv(1:4))));
    fprintf('omega=%g, rho=%.3g, sigma=%.3g: first four moments (absolute error / largest moment) %.1e\n',om,rho,sig,e4);
    for K = Ks
        e = max(max(abs(cd(1:K+1)-cv(1:K+1))),max(abs(sd(1:K+1)-sv(1:K+1))))/scale;
        fprintf('     degrees 0..%4d: error relative to max|M_k| = %.1e\n',K,e);
    end
end
