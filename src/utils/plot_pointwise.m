function fig = plot_pointwise(y,errVP,errL,name)
%PLOT_POINTWISE Pointwise absolute errors of the VP- and L-method (semilogy).
%   Every 4th grid point is plotted, as in the manuscript.
    fig = figure;
    idx = 1:4:numel(y);
    semilogy(y(idx),errVP(idx),y(idx),errL(idx),'LineWidth',1.4);
    set(gca,'fontsize',14)
    legend('VP method','L method','Location','northwest')
    if nargin>3 && ~isempty(name), save_figure(fig,name); end
end
