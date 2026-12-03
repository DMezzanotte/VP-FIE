%% Figure 1: absolute errors of VP and Lagrange interpolation at Chebyshev zeros
%  f(x) = 1/(1+1000(3/5-x)^2) + 1/(1+1000(3/5+x)^2),  n=80, theta=0.2, alpha=beta=-1/2
addpath(fileparts(fileparts(mfilename('fullpath')))); setup_paths;

f = @(x) 1./(1+1000*(3/5-x).^2)+1./(1+1000*(3/5+x).^2);
y = linspace(-1,1,1000)';
n = 80; theta = 0.2; m = vp_param_m(n,theta);
al = -1/2; be = -1/2;

[x,l] = gauss_jacobi_rule(2,n,al,be,[],0);
L = diag(l);

% Lagrange interpolant
P  = jacobi_orthonormal(n-1,al,be,x');
Py = jacobi_orthonormal(n-1,al,be,y)';
fL = f(x)*(L*P*Py);

% VP interpolant
fil = ones(n+m,1);
fil(n-m+2:end) = (n+m-(n-m+1:n+m-1))./(2*m);
Phi = diag(fil);
P  = jacobi_orthonormal(n+m-1,al,be,x');
Py = jacobi_orthonormal(n+m-1,al,be,y)';
fVP = f(x)*(L*P*Phi*Py);

errL  = abs(f(y)-fL');
errVP = abs(f(y)-fVP');
fprintf('max error, Lagrange: %.2e\nmax error, VP:       %.2e\n',max(errL),max(errVP));

fig = figure;
semilogy(y,errVP,y,errL,'LineWidth',1.4);
set(gca,'fontsize',14)
legend('VP interpolation','L interpolation','Location','best')
save_figure(fig,'figure_1');
