#!/usr/bin/env python3
"""
Independent high-precision check of the modified moments of the oscillatory kernels
(Section 5.3 of the manuscript).

  M_k = int_{-1}^{1} T_k(x) exp(i*omega*x) (1-x)^rho (1+x)^sigma dx ,   T_k = standard Chebyshev polynomial.

(1) the moments given by the closed-form initial values + five-term recurrence (60 digits)
    are compared with a direct 32-digit quadrature (mpmath) of the integrals;
(2) the recurrence performed in double precision (emulating mom_oscillatory_cheb.m) is compared
    with the 60-digit recurrence.

The endpoint singularities are removed by the substitutions x=-1+s^q, x=1-s^q (q = denominator of
sigma+1, rho+1), so that the quadrature is accurate to the working precision.
Requires: numpy, mpmath.   Usage: python3 verify_oscillatory_moments_mp.py
"""
import numpy as np, mpmath as mp
from fractions import Fraction

def _mpf(x):
    """exact conversion of a Fraction (or float) to mpf"""
    return mp.mpf(x.numerator)/x.denominator if isinstance(x, Fraction) else mp.mpf(x)

def recurrence_mp(N, rho, sigma, om, dps=60):
    mp.mp.dps = dps
    al, be, om = _mpf(rho), _mpf(sigma), mp.mpf(om); I = mp.mpc(0, 1)
    pot = 2**(be+al+1)
    m0 = pot*mp.beta(be+1, al+1)*mp.exp(-I*om)*mp.hyp1f1(be+1, al+be+2, 2*I*om)
    t1 = 2*pot*mp.beta(be+2, al+1)*mp.exp(-I*om)*mp.hyp1f1(be+2, al+be+3, 2*I*om)
    M = [mp.mpc(0)]*(N+1); M[0] = m0; M[1] = t1-m0
    r = I/om
    M[2] = r*(2*(be+al+2)*M[1]-(2*be-2*al+I*om)*M[0])
    M[3] = r*(2*(be+al+3)*M[2]-(4*be-4*al+I*om)*M[1]+2*(be+al+1)*M[0])
    r = 1/(I*om)
    for n in range(2, N-1):
        dn = n+be+al+2; gn = n-be-al-2
        M[n+2] = r*(-2*dn*M[n+1]+2*(2*be-2*al+I*om)*M[n]+2*gn*M[n-1])-M[n-2]
    return M

def recurrence_double(N, rho, sigma, om):
    """double precision recurrence (same formulas as mom_oscillatory_cheb.m, before normalisation)"""
    M = recurrence_mp(N, rho, sigma, om)          # exact start values, rounded below
    al, be = float(rho), float(sigma); I = 1j
    D = np.zeros(N+1, dtype=complex)
    D[0] = complex(M[0]); D[1] = complex(M[1])
    r = I/om
    D[2] = r*(2*(be+al+2)*D[1]-(2*be-2*al+I*om)*D[0])
    D[3] = r*(2*(be+al+3)*D[2]-(4*be-4*al+I*om)*D[1]+2*(be+al+1)*D[0])
    r = 1/(I*om)
    for n in range(2, N-1):
        dn = n+be+al+2; gn = n-be-al-2
        D[n+2] = r*(-2*dn*D[n+1]+2*(2*be-2*al+I*om)*D[n]+2*gn*D[n-1])-D[n-2]
    return D

def quadrature_mp(k, rho, sigma, om, dps=32):
    mp.mp.dps = dps
    a, b, w = _mpf(rho), _mpf(sigma), mp.mpf(om)
    qa = Fraction(rho)+1; qb = Fraction(sigma)+1
    q1, q2 = qb.denominator, qa.denominator          # at x=-1 (sigma) and at x=1 (rho)
    e1 = int(q1*qb-1); e2 = int(q2*qa-1)             # exponents of s after the substitution
    L = int(float(om)/3)+4; h = mp.mpf(2)/L
    T = lambda x: mp.chebyt(k, x); E = lambda x: mp.exp(1j*w*x)
    g1 = lambda s: q1*s**e1*T(-1+s**q1)*E(-1+s**q1)*(2-s**q1)**a
    g2 = lambda s: q2*s**e2*T(1-s**q2)*E(1-s**q2)*(2-s**q2)**b
    I = mp.quad(g1, [0, h**(mp.mpf(1)/q1)]) + mp.quad(g2, [0, h**(mp.mpf(1)/q2)])
    f = lambda x: T(x)*E(x)*(1-x)**a*(1+x)**b
    pts = [-1+h+(2-2*h)*mp.mpf(j)/(L-2) for j in range(L-1)]
    return I + mp.quad(f, pts)

if __name__ == "__main__":
    K = 40
    F = Fraction
    cases = [(F(-1,2), F(-1,2), 25), (F(2,3), F(-2,3), 1500), (F(-3,10), F(4,5), 25)]
    ks = (0, 1, 2, 3, 10, 40)
    print("moments of T_k (k=0..%d); errors are absolute and relative to max|M_k|\n" % K)
    for rho, sigma, om in cases:
        M = recurrence_mp(K, rho, sigma, om)
        scale = max(abs(m) for m in M)
        e1 = max(abs(M[k]-quadrature_mp(k, rho, sigma, om)) for k in ks)/scale
        D = recurrence_double(K, rho, sigma, om)
        e2 = max(abs(D[k]-complex(M[k])) for k in range(K+1))/float(scale)
        e3 = max(abs(D[k]-complex(M[k]))/abs(complex(M[k])) for k in range(4))
        mp.mp.dps = 60
        print(f"omega={om:5g}, rho={float(rho):+.4f}, sigma={float(sigma):+.4f}:")
        print(f"   60-digit recurrence vs 32-digit quadrature (k in {ks}): {float(e1):.1e}")
        print(f"   double recurrence vs 60-digit recurrence (k=0..{K}):  {e2:.1e}   (first four moments, relative: {e3:.1e})")
