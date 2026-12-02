function handles = plot_channel_validation(result,validation)
%PLOT_CHANNEL_VALIDATION Plot developing profiles and Poiseuille asymptote.

if nargin < 2 || isempty(validation)
    validation = validate_developing_channel(result);
end

handles.profiles = figure('Name','Developing channel validation');
labels = cell(numel(validation.profiles)+1,1);
for k = 1:numel(validation.profiles)
    plot(validation.profiles(k).numerical,validation.y,'LineWidth',1.5)
    hold on
    labels{k} = sprintf('x/L = %.2f',validation.profiles(k).xOverL);
end
plot(validation.poiseuille,validation.y,'k--','LineWidth',2)
labels{end} = 'fully developed Poiseuille asymptote';
xlabel('u')
ylabel('y')
title('Uniform-inlet channel profile development')
legend(labels,'Location','best')
grid on
box on

handles.convergence = plot_convergence_history(result.history, ...
    'Developing-channel convergence');

handles.field = figure('Name','Developing channel velocity');
[X,Y] = meshgrid(result.xU,result.yU);
contourf(X,Y,result.u(2:end-1,:),30,'LineColor','none')
colorbar
colormap("jet")
xlabel('x')
ylabel('y')
title('Streamwise velocity on native u locations')
axis equal tight
box on
end
