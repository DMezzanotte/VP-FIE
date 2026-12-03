%% Example 6.1: weakly singular kernel |x-y|^(-1/5), w=v^{3/4,3/4}  (Table 1, Figure 2)
addpath(fileparts(fileparts(mfilename('fullpath')))); setup_paths;

%  f(y) - 1/(2*pi) int f(x)|x-y|^(-1/5) (1-x^2)^(3/4) dx = exp(cos(2y)) + |y-3/5|^(5/2)
%  Exact solution unknown: reference = VP (n=1024, theta=0.5) / L (n=1024).
%  Besides the errors, the table reports the residual of each approximate
%  solution, computed with quadrature rules independent of the method.

P = example_problem(1);
nList = [8 16 32 64 128 256 512];
thetaStar = 0.1;

%% Table 1
R = fie_experiment(P,nList,thetaStar);
tab = results_path('tables','table_1.txt');
print_table(tab, ...
    {'n','errmax VP','errmean VP','cond VP','res VP','errmax L','errmean L','cond L','res L'}, nList', ...
    {R.errVP,R.merrVP,R.condVP,R.resVP,R.errL,R.merrL,R.condL,R.resL},{'%.2e','%.2e','%.2f','%.2e','%.2e','%.2e','%.2f','%.2e'});
append_note(tab,sprintf('residual of the reference solution (n=%d): VP %.2e, L %.2e',P.ref_n,R.ref.resVP,R.ref.resL));

%% Figure 2(a): kernel
plot_kernel(@(x,y) abs(x-y).^(-1/5),[1 2.2],'figure_2a');

%% Figure 2(b): mean absolute errors (theoretical error n^(-5/2))
fig = figure;
semilogy(nList,R.merrVP,nList,R.merrL,nList,nList.^(-5/2),'k','LineWidth',1.4);
set(gca,'fontsize',14); xlim([16 512]); xlabel('n'); ylabel('mean absolute error');
legend('VP method','L method','theoretical error','Location','northeast');
save_figure(fig,'figure_2b');

%% Figure 2(c),(d): pointwise errors, n=512
Pf = P; Pf.residual = false;     % residuals are not needed here
R2 = fie_experiment(Pf,512,[0.1 0.5],R.ref);
plot_pointwise(R2.y,R2.ptVP(:,1),R2.ptL,'figure_2c');
plot_pointwise(R2.y,R2.ptVP(:,2),R2.ptL,'figure_2d');
