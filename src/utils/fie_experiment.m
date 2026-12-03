% =========================================================================
% file fie_experiment.m
%
% Scope: Runs the numerical experiments of Section 6 of the manuscript for
%        one test equation: errors and condition numbers of the VP-method
%        (for several values of theta) and, optionally, of the L-method.
%
% Call: out = fie_experiment(P,nList,thetaList)
%       out = fie_experiment(P,nList,thetaList,ref)
%
% Input: P - structure describing the test equation, with fields
%            g,kind,mu,om,nu,al,be,rho,sig,ga,de   (see fie_vp_solve.m)
%            exact - handle of the exact solution f*(y) (without the weight
%                    u), or [] if it is unknown
%            residual - (optional) true: also compute the residual of each
%                    approximate solution and of the reference solution
%                    (see fie_residual.m) on the points P.res_npts equispaced
%                    points of [-0.99,0.99] plus P.res_extra
%            run_lagrange - true/false: also run the L-method
%            m_rule - (optional) 'floor' (default) or 'ceil', see vp_param_m.m
%            ref_n,ref_theta - when exact=[], the reference solution is the
%                    one computed with n=ref_n, m=floor(ref_n*ref_theta)
%                    (VP-method); the L-method is compared with the L-method
%                    solution computed with n=ref_n
%        nList - vector of values of n
%        thetaList - vector of values of theta; m = floor(n*theta)
%        ref - (optional) reference solutions returned by a previous call
%
% Output: out - structure with fields
%         y            evaluation grid, 1000 equispaced points in [-0.99,0.99]
%         errVP, merrVP, condVP   maximum error, mean error, condition number
%                      (length(nList) x length(thetaList))
%         errL, merrL, condL      same for the L-method (length(nList) x 1)
%         resVP, resL  maximum weighted residual (only if P.residual)
%         ptVP, ptL    pointwise errors on y for n=nList(end)
%         ref          reference solutions (reusable in later calls)
%
% Errors are measured in the weighted norm: |u(y)(f*(y)-f_n(y))|.
% =========================================================================

function out = fie_experiment(P,nList,thetaList,ref)

    y = linspace(-0.99,0.99,1000)';
    u = @(t) (1-t).^P.ga.*(1+t).^P.de;
    nN = numel(nList); nT = numel(thetaList);
    doRes = isfield(P,'residual') && P.residual;
    if ~isfield(P,'m_rule'), P.m_rule = 'floor'; end
    if doRes
        yres = unique([linspace(-0.99,0.99,P.res_npts)'; P.res_extra(:)]);   % residual test points
    end

    %---------------------- reference solutions ------------------------
    if nargin>=4 && ~isempty(ref)
        refVP = ref.VP; refL = ref.L; refRes = ref;
    else
        refRes = struct('VP',[],'L',[],'resVP',NaN,'resL',NaN);
        if ~isempty(P.exact)
            refVP = P.exact(y).*u(y); refL = refVP;
        else
            mr = vp_param_m(P.ref_n,P.ref_theta,P.m_rule);
            [refVP,~,fh] = fie_vp_solve(P.ref_n,mr,P.al,P.be,P.rho,P.sig,P.ga,P.de,P.nu,y,P.kind,P.mu,P.om,P.g);
            if doRes, refRes.resVP = fie_residual(fh,P,P.ref_n+mr-1,yres); end
            refL = [];
            if P.run_lagrange
                [refL,~,fh] = fie_lagrange_solve(P.ref_n,P.rho,P.sig,P.rho,P.sig,P.ga,P.de,P.nu,y,P.kind,P.mu,P.om,P.g);
                if doRes, refRes.resL = fie_residual(fh,P,P.ref_n-1,yres); end
            end
        end
        refRes.VP = refVP; refRes.L = refL;
    end

    %---------------------------- L-method -----------------------------
    errL = nan(nN,1); merrL = errL; condL = errL; resL = errL; ptL = [];
    if P.run_lagrange
        for k = 1:nN
            [f,c,fh] = fie_lagrange_solve(nList(k),P.rho,P.sig,P.rho,P.sig,P.ga,P.de,P.nu,y,P.kind,P.mu,P.om,P.g);
            if doRes, resL(k) = fie_residual(fh,P,nList(k)-1,yres); end
            e = abs(refL-f);
            errL(k) = max(e); merrL(k) = mean(e); condL(k) = c;
            if k==nN, ptL = e; end
        end
    end

    %---------------------------- VP-method ----------------------------
    errVP = nan(nN,nT); merrVP = errVP; condVP = errVP; resVP = errVP; ptVP = zeros(numel(y),nT);
    for h = 1:nT
        for k = 1:nN
            m = vp_param_m(nList(k),thetaList(h),P.m_rule);
            [f,c,fh] = fie_vp_solve(nList(k),m,P.al,P.be,P.rho,P.sig,P.ga,P.de,P.nu,y,P.kind,P.mu,P.om,P.g);
            if doRes, resVP(k,h) = fie_residual(fh,P,nList(k)+m-1,yres); end
            e = abs(refVP-f);
            errVP(k,h) = max(e); merrVP(k,h) = mean(e); condVP(k,h) = c;
            if k==nN, ptVP(:,h) = e; end
        end
    end

    out = struct('y',y,'n',nList(:),'theta',thetaList(:)','errVP',errVP,'merrVP',merrVP,'condVP',condVP, ...
                 'errL',errL,'merrL',merrL,'condL',condL,'resVP',resVP,'resL',resL,'ptVP',ptVP,'ptL',ptL,'ref',refRes);
end
