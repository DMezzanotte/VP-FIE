function fig = plot_kernel(kernel,zlimits,name)
%PLOT_KERNEL Surface plot of a kernel k(x,y) on [-1,1]^2.
%   Values outside zlimits (near the singularity x=y) are clipped.
    [X,Y] = meshgrid(linspace(-1,1,61));
    Z = kernel(X,Y);
    Z(~isfinite(Z)) = zlimits(2);
    Z = min(max(Z,zlimits(1)),zlimits(2));
    fig = figure;
    surf(X,Y,Z);
    set(gca,'fontsize',14)
    if nargin>2 && ~isempty(name), save_figure(fig,name); end
end
