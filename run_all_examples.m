%% Reproduce all the numerical results of the manuscript
%  Tables 1-8 are written to results/tables/, Figures 1-5 to results/figures/.
%  The experiments with n=1024 (reference solutions) are the most expensive ones.
setup_paths;
figure_1;
for k = 1:8
    fprintf('\n=============== Example 6.%d ===============\n',k);
    run(sprintf('example_6_%d',k));
end
