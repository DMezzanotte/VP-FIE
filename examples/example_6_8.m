%% Example 6.8: logarithmic kernel, w=1  (Table 8, Figure 5)
addpath(fileparts(fileparts(mfilename('fullpath')))); setup_paths;

%  f(y) - 1/8 int f(x) log|x-y| dx = (1+y)^(3/4)|y|^(10/3)
%  Exact solution unknown: reference = VP (n=1024, theta=0.5).
%  Besides the errors, the table reports the residual of each approximate
%  solution, computed with quadrature rules independent of the method.

P = example_problem(8);
nList = [8 16 32 64 128 256 512];
thetaList = [0.1 0.5];

%% Table 8
R = fie_experiment(P,nList,thetaList);
cols = {}; fm = {}; hd = {'n'};
for h = 1:numel(thetaList)
    cols = [cols,{R.errVP(:,h),R.merrVP(:,h),R.condVP(:,h),R.resVP(:,h)}]; fm = [fm,{'%.2e','%.2e','%.2f','%.2e'}]; %#ok<AGROW>
    hd = [hd,{sprintf('errmax (theta=%.1f)',thetaList(h)),'errmean','cond','res'}]; %#ok<AGROW>
end
tab = results_path('tables','table_8.txt');
print_table(tab,hd,nList',cols,fm);
append_note(tab,sprintf('residual of the reference solution (n=%d): VP %.2e',P.ref_n,R.ref.resVP));

%% Figure 5(a): kernel
plot_kernel(@(x,y) log(abs(x-y)),[-4.5 0.7],'figure_5a');

%% Figure 5(b): maximum error versus theta, n=256 and n=512
thetaAll = 0.1:0.1:0.9;
Pf = P; Pf.residual = false;     % residuals are not needed here
R256 = fie_experiment(Pf,256,thetaAll,R.ref);
R512 = fie_experiment(Pf,512,thetaAll,R.ref);
plot_error_vs_theta(thetaAll,R256.errVP,R512.errVP,'figure_5b');
