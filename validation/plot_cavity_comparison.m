function handles = plot_cavity_comparison(ghostCell,sourceTerm,comparison)
%PLOT_CAVITY_COMPARISON Plot both wall formulations and Ghia et al.

if nargin < 3 || isempty(comparison)
    comparison = compare_cavity_results(ghostCell,sourceTerm);
end
benchmark = comparison.benchmark;

handles.centerlines = figure('Name','Driven-cavity wall formulations');
subplot(1,2,1)
plot(ghostCell.uCenterline,ghostCell.uCenterlineCoordinates, ...
    'LineWidth',1.8)
hold on
plot(sourceTerm.uCenterline,sourceTerm.uCenterlineCoordinates, ...
    '--','LineWidth',1.8)
plot(benchmark.u,benchmark.uY,'ko','MarkerFaceColor','w','MarkerSize',5)
xlabel('u/U_{lid}')
ylabel('y/L')
title('Vertical centerline, x/L = 0.5')
legend('Formulation 1: ghost cell','Formulation 2: source term', ...
    'Ghia et al. (1982)','Location','best')
grid on
box on

subplot(1,2,2)
plot(ghostCell.vCenterlineCoordinates,ghostCell.vCenterline, ...
    'LineWidth',1.8)
hold on
plot(sourceTerm.vCenterlineCoordinates,sourceTerm.vCenterline, ...
    '--','LineWidth',1.8)
plot(benchmark.vX,benchmark.v,'ko','MarkerFaceColor','w','MarkerSize',5)
xlabel('x/L')
ylabel('v/U_{lid}')
title('Horizontal centerline, y/L = 0.5')
legend('Formulation 1: ghost cell','Formulation 2: source term', ...
    'Ghia et al. (1982)','Location','best')
grid on
box on

handles.convergence = figure('Name','Cavity convergence comparison');
subplot(1,2,1)
plot_history_in_axes(ghostCell.history)
title('Formulation 1: ghost cell')
subplot(1,2,2)
plot_history_in_axes(sourceTerm.history)
title('Formulation 2: source term')
end

function plot_history_in_axes(history)
semilogy(history.iteration,history.momentumX,'LineWidth',1.4)
hold on
semilogy(history.iteration,history.momentumY,'LineWidth',1.4)
semilogy(history.iteration,history.continuity,'LineWidth',1.4)
xlabel('Iteration')
ylabel('Residual')
legend('x-momentum','y-momentum','continuity','Location','best')
grid on
box on
end
