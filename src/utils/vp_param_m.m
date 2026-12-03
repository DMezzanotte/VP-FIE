% =========================================================================
% file vp_param_m.m
%
% Scope: Parameter m of the VP operator as a function of n and theta.
%
% Call: m = vp_param_m(n,theta)
%       m = vp_param_m(n,theta,rule)
%
% Input: n - number of Jacobi nodes
%        theta - parameter in (0,1)
%        rule - 'floor' (default): m = floor(theta*n)   (definition used in the paper)
%               'ceil'           : m = ceil(theta*n)    (not used in the paper)
%
% Output: m - integer; m=0 is possible for rule 'floor' (small n).
%         For m=0 and m=1 the VP operator coincides with the Lagrange operator
%         (m=0: the sum defining the fundamental polynomials stops at degree n-1
%         with all coefficients equal to 1; m=1: the extra term of degree n
%         vanishes at the nodes).  fie_vp_solve.m handles m=0 without changes.
% =========================================================================

function m = vp_param_m(n,theta,rule)

    if nargin<3 || isempty(rule), rule = 'floor'; end
    switch rule
        case 'floor'
            m = floor(n*theta);
        case 'ceil'
            m = ceil(n*theta);
        otherwise
            error('vp_param_m:rule','Unknown rule (use ''floor'' or ''ceil'').')
    end

end
