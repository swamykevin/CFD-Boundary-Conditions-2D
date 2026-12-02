function handle = plot_convergence_history(history,plotTitle)
%PLOT_CONVERGENCE_HISTORY Plot the three stored residual histories.

if nargin < 2
    plotTitle = 'SIMPLE convergence';
end
handle = figure('Name',plotTitle);
semilogy(history.iteration,history.momentumX,'LineWidth',1.5)
hold on
semilogy(history.iteration,history.momentumY,'LineWidth',1.5)
semilogy(history.iteration,history.continuity,'LineWidth',1.5)
xlabel('Iteration')
ylabel('Residual')
title(plotTitle)
legend('x-momentum','y-momentum','continuity','Location','best')
grid on
box on
end
