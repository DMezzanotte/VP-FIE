function fig = plot_error_vs_theta(theta,err256,err512,name)
%PLOT_ERROR_VS_THETA Maximum absolute error of the VP-method versus theta (n=256 and n=512).
    fig = figure;
    semilogy(theta,err256,'o','LineWidth',1.4); hold on
    semilogy(theta,err512,'d','LineWidth',1.4); hold off
    set(gca,'fontsize',14)
    xlabel('\theta'); ylabel('maximum absolute error');
    legend('n=256','n=512','Location','northwest')
    if nargin>3 && ~isempty(name), save_figure(fig,name); end
end
