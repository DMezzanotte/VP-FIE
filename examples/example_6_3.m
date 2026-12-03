%% Example 6.3: weakly singular kernel |x-y|^(-1/4), w=v^{3/4,3/4}, exact solution  (Table 3)
addpath(fileparts(fileparts(mfilename('fullpath')))); setup_paths;

%  f(y) - 1/8 int f(x)|x-y|^(-1/4)(1-x^2)^(3/4) dx = g(y),  exact solution f(y)=y(1-y^2)^(1/4)

P = example_problem(3);

nList = [8 16 32 64 128 256 512 1024];
thetaStar = 0.1;

%% Table 3
R = fie_experiment(P,nList,thetaStar);
print_table(results_path('tables','table_3.txt'), ...
    {'n','errmax VP','cond VP','errmax L','cond L'},nList', ...
    {R.errVP,R.condVP,R.errL,R.condL},{'%.2e','%.2f','%.2e','%.2f'});
