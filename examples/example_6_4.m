%% Example 6.4: weakly singular kernel |x-y|^(2/3), w=v^{1/2,1/2}  (Table 4, Figure 3)
addpath(fileparts(fileparts(mfilename('fullpath')))); setup_paths;

%  f(y) - nu int f(x)|x-y|^(2/3) sqrt(1-x^2) dx = sin(|y-1/2|^(7/2)),  nu = 1/5
%  Exact solution unknown: reference = VP (n=1024, theta=0.5) / L (n=1024).
%  Besides the errors, the table reports the residual of each approximate
%  solution, computed with quadrature rules independent of the method.

P = example_problem(4);
nList = [16 32 64 128 256 512];
thetaStar = 0.3;

%% Table 4
R = fie_experiment(P,nList,thetaStar);
tab = results_path('tables','table_4.txt');
print_table(tab, ...
    {'n','errmax VP','errmean VP','cond VP','res VP','errmax L','errmean L','cond L','res L'},nList', ...
    {R.errVP,R.merrVP,R.condVP,R.resVP,R.errL,R.merrL,R.condL,R.resL},{'%.2e','%.2e','%.2f','%.2e','%.2e','%.2e','%.2f','%.2e'});
append_note(tab,sprintf('residual of the reference solution (n=%d): VP %.2e, L %.2e',P.ref_n,R.ref.resVP,R.ref.resL));

%% Figure 3: pointwise errors, n=512
thetaFig = [0.1 0.3 0.5 0.8];
Pf = P; Pf.residual = false;     % residuals are not needed here
R2 = fie_experiment(Pf,512,thetaFig,R.ref);
for h = 1:numel(thetaFig)
    plot_pointwise(R2.y,R2.ptVP(:,h),R2.ptL,sprintf('figure_3%c',char('a'+h-1)));
end
