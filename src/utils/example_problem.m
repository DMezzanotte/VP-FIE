% =========================================================================
% file example_problem.m
%
% Scope: Parameters of the test equations of Section 6 of the manuscript.
%
% Call: P = example_problem(k)    k = 1,...,8 (Example 6.k)
%
% Output: P - structure with fields
%         g,kind,mu,om,nu   right-hand side and kernel (see fie_vp_solve.m)
%         al,be,rho,sig     weights of the VP operator and of the integral operator
%         ga,de             weight of the space C_u
%         exact             handle of the exact solution f*(y) (without u), or []
%         run_lagrange      true if the L-method is applicable and compared
%         residual          true if the residual is reported (exact solution unknown)
%         ref_n,ref_theta   reference solution when exact=[]
%         m_rule            rule for m=m(n,theta): 'floor' (used in the paper) or 'ceil' (see vp_param_m.m)
%         res_npts,res_extra  residual test points: res_npts equispaced points in
%                           [-0.99,0.99] plus the points res_extra (low regularity of g)
% =========================================================================

function P = example_problem(k)

    P = struct('exact',[],'run_lagrange',false,'residual',false,'ref_n',1024,'ref_theta',0.5,'mu',0,'om',0,'res_npts',201,'res_extra',[],'m_rule','floor');
    switch k
        case 1
            P.g = @(y) exp(cos(2*y))+abs(y-3/5).^(5/2);
            P.kind = 1; P.mu = -1/5; P.nu = 1/(2*pi);
            P.al = 3/4; P.be = 3/4; P.rho = 3/4; P.sig = 3/4; P.ga = 7/10; P.de = 7/10;
            P.run_lagrange = true; P.residual = true; P.res_extra = 3/5;
        case 2
            P.g = @(y) abs(y)+(sqrt(1-y)+2*sqrt(1-y).*y+4*abs(y).^(3/2)+sqrt(1+y)-2*y.*sqrt(1+y))/12;
            P.kind = 1; P.mu = -1/2; P.nu = -1/8;
            P.al = -1/2; P.be = -1/2; P.rho = 0; P.sig = 0; P.ga = 0; P.de = 0;
            P.exact = @(y) abs(y);
        case 3
            P.g = @(y) y.*(1-y.^2).^(1/4)+4/1155*(11*(-(1-y).^(3/4)+(1+y).^(3/4))+ ...
                y.*(-17*((1-y).^(3/4)+(1+y).^(3/4))+4*y.*(3*((1-y).^(3/4)-(1+y).^(3/4))+ ...
                4*y.*((1-y).^(3/4)+(1+y).^(3/4)))));
            P.kind = 1; P.mu = -1/4; P.nu = 1/8;
            P.al = 3/4; P.be = 3/4; P.rho = 3/4; P.sig = 3/4; P.ga = 5/8; P.de = 5/8;
            P.exact = @(y) y.*(1-y.^2).^(1/4); P.run_lagrange = true;
        case 4
            P.g = @(y) sin(abs(y-1/2).^(7/2));
            P.kind = 1; P.mu = 2/3; P.nu = 1/5;
            P.al = 1/2; P.be = 1/2; P.rho = 1/2; P.sig = 1/2; P.ga = 1/2; P.de = 1/2;
            P.run_lagrange = true; P.residual = true; P.res_extra = 1/2;
        case 5
            P.g = @(y) y-besselj(1,25);
            P.kind = 2; P.om = 25; P.nu = 1/pi;
            P.al = -1/2; P.be = -1/2; P.rho = -1/2; P.sig = -1/2; P.ga = 0; P.de = 0;
            P.exact = @(y) y; P.run_lagrange = true;
        case 6
            P.g = @(y) abs(y-1/3).^(8/3);
            P.kind = 3; P.om = 1500; P.nu = 1/(50*pi);
            P.al = 1/2; P.be = 1/2; P.rho = 2/3; P.sig = -2/3; P.ga = 3/4; P.de = 1/4;
            P.run_lagrange = true; P.residual = true; P.res_extra = 1/3;
        case 7
            P.g = @(y) y.^2+(2+6*y.^2-3*log(1-y)+3*y.^3.*log(1-y)-3*log(1+y)-3*y.^3.*log(1+y))/36;
            P.kind = 7; P.nu = 1/4;
            P.al = -1/2; P.be = -1/2; P.rho = 0; P.sig = 0; P.ga = 0; P.de = 0;
            P.exact = @(y) y.^2;
        case 8
            P.g = @(y) (1+y).^(3/4).*abs(y).^(10/3);
            P.kind = 7; P.nu = 1/8;
            P.al = -1/2; P.be = -1/2; P.rho = 0; P.sig = 0; P.ga = 0; P.de = 0;
            P.residual = true; P.res_extra = 0;
        otherwise
            error('example_problem:k','Example number must be between 1 and 8.')
    end

end
