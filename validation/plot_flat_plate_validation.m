function handles = plot_flat_plate_validation(result,validation)
%PLOT_FLAT_PLATE_VALIDATION Compare profiles with the Blasius solution.

if nargin < 2 || isempty(validation)
    validation = validate_flat_plate(result);
end

handles.profiles = figure('Name','Flat-plate Blasius validation');
labels = cell(numel(validation.profiles)+1,1);
etaReference = linspace(0,10,300).';
plot(blasius_profile(etaReference),etaReference,'k-', ...
    'LineWidth',2.2)
hold on
labels{1} = 'Blasius solution';
for k = 1:numel(validation.profiles)
    plot(validation.profiles(k).numerical,validation.profiles(k).eta, ...
        '--','LineWidth',1.5)
    labels{k+1} = sprintf('numerical, x/L = %.2f', ...
        validation.profiles(k).x/result.options.Lx);
end
xlabel('u/U_{\infty}')
ylabel('\eta = y\surd(U_{\infty}/\nu x)')
title('Laminar flat-plate boundary layer')
legend(labels,'Location','best')
ylim([0 10])
grid on
box on

handles.convergence = plot_convergence_history(result.history, ...
    'Flat-plate convergence');

handles.field = figure('Name','Flat-plate velocity');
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
