%% Example 6.5: oscillatory kernel sin(25x)/sqrt(1-x^2), exact solution y  (Table 5)
addpath(fileparts(fileparts(mfilename('fullpath')))); setup_paths;

%  f(y) - 1/pi int sin(25x)/sqrt(1-x^2) f(x) dx = y - J_1(25),  exact solution f(y)=y

P = example_problem(5);

nList = [4 8];
thetaList = [0.2 0.5 0.8];

%% Table 5
R = fie_experiment(P,nList,thetaList);
cols = {}; fm = {}; hd = {'n'};
for h = 1:numel(thetaList)
    cols = [cols,{R.errVP(:,h),R.condVP(:,h)}]; fm = [fm,{'%.2e','%.2f'}]; %#ok<AGROW>
    hd = [hd,{sprintf('err (theta=%.1f)',thetaList(h)),'cond'}]; %#ok<AGROW>
end
cols = [cols,{R.errL,R.condL}]; fm = [fm,{'%.2e','%.2f'}]; hd = [hd,{'err (L)','cond (L)'}];
print_table(results_path('tables','table_5.txt'),hd,nList',cols,fm);
