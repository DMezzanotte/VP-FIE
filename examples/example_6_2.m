%% Example 6.2: weakly singular kernel |x-y|^(-1/2), w=1, exact solution |y|  (Table 2)
addpath(fileparts(fileparts(mfilename('fullpath')))); setup_paths;

%  f(y) + 1/8 int f(x)|x-y|^(-1/2) dx = g(y),  exact solution f(y)=|y|
%  VP-method with alpha=beta=-1/2 (the L-method is not applicable).

P = example_problem(2);

nList = [8 16 32 64 128 256 512 1024];
thetaList = [0.1 0.3 0.6];

%% Table 2
R = fie_experiment(P,nList,thetaList);
cols = {}; fm = {}; hd = {'n'};
for h = 1:numel(thetaList)
    cols = [cols,{R.errVP(:,h),R.condVP(:,h)}]; fm = [fm,{'%.2e','%.2f'}]; %#ok<AGROW>
    hd = [hd,{sprintf('errmax (theta=%.1f)',thetaList(h)),'cond'}]; %#ok<AGROW>
end
print_table(results_path('tables','table_2.txt'),hd,nList',cols,fm);
