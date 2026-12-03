(* ::Package:: *)
(*
  verify_oscillatory_moments.wl

  Independent high-precision check of the modified moments of the oscillatory kernels
  (Section 5.3 of the manuscript)

      M_k = Integrate[ T_k[x] Exp[I om x] (1-x)^rho (1+x)^sigma, {x,-1,1} ],  T_k = ChebyshevT[k,x].

  (1) The moments given by the closed-form initial values and the five-term recurrence, evaluated in
      60-digit arithmetic, are compared with a direct high-precision quadrature (NIntegrate) of the integrals.
      The endpoint singularities of the weight are removed by the substitutions x=-1+s^q, x=1-s^q
      (q = denominator of sigma+1, rho+1), so that the integrands are analytic.
  (2) The recurrence in machine (double) precision, which emulates mom_oscillatory_cheb.m, is compared
      with the 60-digit recurrence, using the orthonormal Chebyshev polynomials as in the MATLAB code.

  The file is a Wolfram Language package (context OscillatoryMomentsCheck`).

  Usage from a notebook (see verify_oscillatory_moments.nb):
      Get["verify_oscillatory_moments.wl"]      -- loads the functions, runs nothing
      verifyOscillatoryMoments[]                 -- the three test cases of the manuscript
      verifyCase[2/3, -2/3, 1500, {40, 200, 600}, {0, 1, 2, 3, 10, 40}]   -- a single case (returns an Association)
  Usage from the command line (runs the three test cases):
      wolframscript -file verify_oscillatory_moments.wl

  The parameters rho, sigma must be EXACT rational numbers (e.g. 2/3, -3/10).
  The case omega=1500 uses about 500 subintervals and may take several minutes.
*)

BeginPackage["OscillatoryMomentsCheck`"];

startValues::usage = "startValues[rho, sigma, om, prec] gives the moments {M0, M1} of T_0, T_1 (not normalized) with precision prec.";
recurrenceHP::usage = "recurrenceHP[kmax, rho, sigma, om, prec] gives the list of the moments M_0,...,M_kmax of T_k (not normalized) by the five-term recurrence in arithmetic of precision prec (default 60).";
recurrenceDouble::usage = "recurrenceDouble[kmax, rho, sigma, om] is the same recurrence in machine precision (as in mom_oscillatory_cheb.m).";
orthonormalize::usage = "orthonormalize[M] multiplies the moments of T_k by the factors Sqrt[1/Pi] (k=0), Sqrt[2/Pi] (k>=1) of the orthonormal Chebyshev polynomials.";
quadratureHP::usage = "quadratureHP[k, rho, sigma, om, prec] computes the k-th moment of T_k by direct quadrature (NIntegrate, working precision prec, default 40).";
verifyCase::usage = "verifyCase[rho, sigma, om, Ks, ks] compares recurrence and quadrature at the degrees ks, and double and 60-digit recurrence up to the degrees Ks; returns an Association.";
printCase::usage = "printCase[assoc] prints the result of verifyCase.";
verifyOscillatoryMoments::usage = "verifyOscillatoryMoments[] runs and prints the test cases defaultCases; verifyOscillatoryMoments[cases, ks] runs the cases {rho, sigma, om, Ks}.";
defaultCases::usage = "defaultCases is the list {rho, sigma, omega, Ks} of the test cases of the manuscript.";
defaultKs::usage = "defaultKs is the list of the degrees at which recurrence and quadrature are compared.";

Begin["`Private`"];

(* first two moments of T_0, T_1 (not normalized), computed with extra working precision and set to precision prec *)
startValues[rho_, sigma_, om_, prec_] := Module[{pp = prec + 30, al, be, w, pot, m0, t1},
  al = SetPrecision[rho, pp]; be = SetPrecision[sigma, pp]; w = SetPrecision[om, pp];
  pot = 2^(be + al + 1);
  m0 = pot Beta[be + 1, al + 1] Exp[-I w] Hypergeometric1F1[be + 1, al + be + 2, 2 I w];
  t1 = 2 pot Beta[be + 2, al + 1] Exp[-I w] Hypergeometric1F1[be + 2, al + be + 3, 2 I w];
  SetPrecision[{m0, t1}, prec]
];

(* five-term recurrence; list entry k+1 is the moment of T_k, k = 0,...,kmax (kmax >= 3).
   The precision is reset to prec at every step: Mathematica's significance arithmetic
   estimates the error growth in the worst case and would turn the high-degree moments
   into "numerical zeros" (the recurrence itself is accurate, see the double precision comparison). *)
recurrenceCore[kmax_Integer, prec_, al_, be_, w_, m0_, t1_] := Module[{M, r, fix},
  fix = Function[x, If[prec === MachinePrecision, x, SetPrecision[x, prec]]];
  M = ConstantArray[0, kmax + 1];
  M[[1]] = fix[m0]; M[[2]] = fix[t1 - m0];
  r = fix[I/w];
  M[[3]] = fix[r (2 (be + al + 2) M[[2]] - (2 be - 2 al + I w) M[[1]])];
  M[[4]] = fix[r (2 (be + al + 3) M[[3]] - (4 be - 4 al + I w) M[[2]] + 2 (be + al + 1) M[[1]])];
  r = fix[1/(I w)];
  Do[
    M[[n + 3]] = fix[r (-2 (n + be + al + 2) M[[n + 2]] + 2 (2 be - 2 al + I w) M[[n + 1]] + 2 (n - be - al - 2) M[[n]]) - M[[n - 1]]],
    {n, 2, kmax - 2}];
  M
];

recurrenceHP[kmax_Integer, rho_, sigma_, om_, prec_: 60] := Module[{s},
  s = startValues[rho, sigma, om, prec];
  recurrenceCore[kmax, prec, SetPrecision[rho, prec], SetPrecision[sigma, prec], SetPrecision[om, prec], s[[1]], s[[2]]]
];

(* machine precision: accurate start values rounded to double, recurrence in double precision *)
recurrenceDouble[kmax_Integer, rho_, sigma_, om_] := Module[{s},
  s = startValues[rho, sigma, om, 60];
  recurrenceCore[kmax, MachinePrecision, N[rho], N[sigma], N[om], N[s[[1]]], N[s[[2]]]]
];

(* moments of the orthonormal Chebyshev polynomials: factors 1/Sqrt[Pi] (k=0), Sqrt[2/Pi] (k>=1) *)
orthonormalize[M_List] := M Join[{1/Sqrt[Pi]}, ConstantArray[Sqrt[2/Pi], Length[M] - 1]];

(* direct quadrature of the k-th moment, working precision prec *)
quadratureHP[k_Integer, rho_, sigma_, om_, prec_: 40] := Module[
  {a, b, w, q1, q2, e1, e2, L, h, cheb, ex, g1, g2, f, pts, i1, i2, i3},
  a = SetPrecision[rho, prec]; b = SetPrecision[sigma, prec]; w = SetPrecision[om, prec];
  q1 = Denominator[sigma + 1]; q2 = Denominator[rho + 1];
  e1 = q1 (sigma + 1) - 1; e2 = q2 (rho + 1) - 1;           (* exact nonnegative integers *)
  L = Floor[om/3] + 4; h = SetPrecision[2/L, prec];
  cheb[x_] := ChebyshevT[k, x];
  ex[x_] := Exp[I w x];
  g1[s_?NumericQ] := q1 s^e1 cheb[-1 + s^q1] ex[-1 + s^q1] (2 - s^q1)^a;   (* [-1,-1+h], x=-1+s^q1 *)
  g2[s_?NumericQ] := q2 s^e2 cheb[1 - s^q2] ex[1 - s^q2] (2 - s^q2)^b;     (* [1-h,1],   x=1-s^q2  *)
  f[x_?NumericQ] := cheb[x] ex[x] (1 - x)^a (1 + x)^b;
  pts = Table[-1 + h + (2 - 2 h) j/(L - 2), {j, 0, L - 2}];
  i1 = NIntegrate[g1[s], {s, 0, h^(1/q1)}, WorkingPrecision -> prec, PrecisionGoal -> prec - 8,
        Method -> {"GlobalAdaptive", "SymbolicProcessing" -> 0}];
  i2 = NIntegrate[g2[s], {s, 0, h^(1/q2)}, WorkingPrecision -> prec, PrecisionGoal -> prec - 8,
        Method -> {"GlobalAdaptive", "SymbolicProcessing" -> 0}];
  i3 = NIntegrate[f[x], Evaluate[Join[{x}, pts]], WorkingPrecision -> prec, PrecisionGoal -> prec - 8,
        Method -> {"GlobalAdaptive", "SymbolicProcessing" -> 0}];
  i1 + i2 + i3
];

sci[x_] := ScientificForm[N[x], 2];

(* one test case: returns an Association with the errors *)
verifyCase[rho_, sigma_, om_, Ks_List, ks_List] := Module[
  {kmax, M, eq, Mo, dbl, diff, scale, e4},
  kmax = Max[Ks, Max[ks]];
  M = recurrenceHP[kmax, rho, sigma, om, 60];

  (* (1) 60-digit recurrence versus direct quadrature (moments of T_k, not normalized) *)
  eq = Max[Table[Abs[SetPrecision[M[[k + 1]], 100] - SetPrecision[quadratureHP[k, rho, sigma, om], 100]], {k, ks}]]/Max[Abs[M]];

  (* (2) double precision recurrence versus 60-digit recurrence (orthonormal moments) *)
  Mo = orthonormalize[M];
  dbl = orthonormalize[recurrenceDouble[kmax, rho, sigma, om]];
  diff = Abs[dbl - N[Mo]];
  scale = Max[Abs[N[Mo]]];
  e4 = Max[diff[[1 ;; 4]]]/Max[Abs[N[Mo][[1 ;; 4]]]];

  <|"omega" -> om, "rho" -> rho, "sigma" -> sigma, "ks" -> ks,
    "quadrature" -> eq, "firstFour" -> e4,
    "profile" -> Association[Table[K -> Max[diff[[1 ;; K + 1]]]/scale, {K, Ks}]]|>
];

printCase[r_Association] := (
  Print["omega = ", r["omega"], ", rho = ", r["rho"], ", sigma = ", r["sigma"], ":"];
  Print["   60-digit recurrence vs quadrature (k in ", r["ks"], "): ", sci[r["quadrature"]]];
  Print["   double vs 60-digit recurrence, first four moments (absolute error / largest of them): ", sci[r["firstFour"]]];
  KeyValueMap[Print["      degrees 0..", #1, ": error relative to max|M_k| = ", sci[#2]] &, r["profile"]];
);

(* test cases: {rho, sigma, omega, list of maximum degrees for the error profile} *)
defaultCases = {
  {-1/2, -1/2, 25, {8, 25, 40}},
  {-3/10, 4/5, 25, {8, 25, 40}},
  {2/3, -2/3, 1500, {40, 200, 600}}
};
defaultKs = {0, 1, 2, 3, 10, 40};

verifyOscillatoryMoments[cases_List, ks_List] :=
  Scan[printCase[verifyCase[#[[1]], #[[2]], #[[3]], #[[4]], ks]] &, cases];
verifyOscillatoryMoments[] := verifyOscillatoryMoments[defaultCases, defaultKs];

End[];
EndPackage[];

(* when run with wolframscript -file, execute the test cases *)
If[Length[$ScriptCommandLine] > 0, verifyOscillatoryMoments[]];
