function save_figure(fig,name)
%SAVE_FIGURE Save a figure as .fig and vector .pdf in results/figures/.
    savefig(fig,results_path('figures',[name '.fig']));
    exportgraphics(fig,results_path('figures',[name '.pdf']),'ContentType','vector');
end
