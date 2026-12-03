%% Example 6.7: logarithmic kernel, w=1, exact solution y^2  (Table 7)
addpath(fileparts(fileparts(mfilename('fullpath')))); setup_paths;

%  f(y) - 1/4 int f(x) log|x-y| dx = g(y),  exact solution f(y)=y^2
%  VP-method with alpha=beta=-1/2 (the L-method is not applicable).

P = example_problem(7);

nList = [4 8];
thetaList = [0.1 0.4 0.8];

%% Table 7
R = fie_experiment(P,nList,thetaList);
cols = {}; fm = {}; hd = {'n'};
for h = 1:numel(thetaList)
    cols = [cols,{R.errVP(:,h),R.condVP(:,h)}]; fm = [fm,{'%.2e','%.2f'}]; %#ok<AGROW>
    hd = [hd,{sprintf('errmax (theta=%.1f)',thetaList(h)),'cond'}]; %#ok<AGROW>
end
print_table(results_path('tables','table_7.txt'),hd,nList',cols,fm);
