%% Example 6.6: highly oscillatory kernel cos(1500x), w=v^{2/3,-2/3}  (Table 6, Figure 4)
addpath(fileparts(fileparts(mfilename('fullpath')))); setup_paths;

%  f(y) - 1/(50 pi) int f(x) cos(1500x)(1-x)^(2/3)(1+x)^(-2/3) dx = |y-1/3|^(8/3)
%  Exact solution unknown: reference = VP (n=1024, theta=0.5) / L (n=1024).
%  Besides the errors, the table reports the residual of each approximate
%  solution, computed with quadrature rules independent of the method.

P = example_problem(6);
nList = [8 16 32 64 128 256 512];
thetaStar = 0.3;

%% Table 6
R = fie_experiment(P,nList,thetaStar);
tab = results_path('tables','table_6.txt');
print_table(tab, ...
    {'n','errmax VP','errmean VP','cond VP','res VP','errmax L','errmean L','cond L','res L'},nList', ...
    {R.errVP,R.merrVP,R.condVP,R.resVP,R.errL,R.merrL,R.condL,R.resL},{'%.2e','%.2e','%.2f','%.2e','%.2e','%.2e','%.2f','%.2e'});
append_note(tab,sprintf('residual of the reference solution (n=%d): VP %.2e, L %.2e',P.ref_n,R.ref.resVP,R.ref.resL));

%% Figure 4(a): pointwise errors, n=512, theta*=0.3
plot_pointwise(R.y,R.ptVP,R.ptL,'figure_4a');

%% Figure 4(b): maximum error versus theta, n=256 and n=512
thetaAll = 0.1:0.1:0.9;
Pf = P; Pf.residual = false;     % residuals are not needed here
R256 = fie_experiment(Pf,256,thetaAll,R.ref);
R512 = fie_experiment(Pf,512,thetaAll,R.ref);
plot_error_vs_theta(thetaAll,R256.errVP,R512.errVP,'figure_4b');
