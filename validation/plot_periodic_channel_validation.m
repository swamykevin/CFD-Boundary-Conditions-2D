function handles = plot_periodic_channel_validation(result)
%PLOT_PERIODIC_CHANNEL_VALIDATION Compare with plane Poiseuille flow.

handles.profile = figure('Name','Periodic-channel Poiseuille validation');
plot(result.uProfile,result.yU,'LineWidth',1.8)
hold on
plot(result.uAnalytical,result.yU,'k--','LineWidth',2)
xlabel('u')
ylabel('y')
title(sprintf('Plane Poiseuille profile (relative L_2 error %.3e)', ...
    result.relativeL2Error))
legend('SIMPLE solution','analytical solution','Location','best')
grid on
box on

handles.convergence = plot_convergence_history(result.history, ...
    'Streamwise-periodic convergence');

handles.field = figure('Name','Periodic-channel velocity');
[X,Y] = meshgrid(result.xU,result.yU);
contourf(X,Y,result.u(2:end-1,1:result.options.Nx),30, ...
    'LineColor','none')
colorbar
colormap("jet")
xlabel('x')
ylabel('y')
title('Streamwise velocity on unique periodic u faces')
axis equal tight
box on
end
