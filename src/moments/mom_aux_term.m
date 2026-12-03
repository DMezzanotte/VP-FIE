% =========================================================================
% file mom_aux_term.m
%
% Scope: Auxiliary function of mom_weakly_singular.m. It evaluates
%
%        J(a,b,lam,t) = 2^a (1+t)^(b+lam+1) B(lam+1,b+1) 2F1(-a,b+1;lam+b+2;(1+t)/2),
%
%        where B is the Beta function and 2F1 the Gauss hypergeometric function.
%
% Call: j = mom_aux_term(a,b,lam,t)
%
% Notes: 2F1 is computed by hyp2f1_series.m.  The built-in function
%        hypergeom (Symbolic Math Toolbox), e.g.
%        hypergeom([-a,b+1],lam+b+2,(1+t)/2), can be used as an alternative.
%
% Requires: hyp2f1_series.m
% =========================================================================

function j = mom_aux_term(a,b,lam,t)

    j = (2^a)*(1+t)^(b+lam+1)*beta(b+1,lam+1)*hyp2f1_series(-a,b+1,lam+b+2,(1+t)/2);

end
