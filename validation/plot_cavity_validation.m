function handles = plot_cavity_validation(result)
%PLOT_CAVITY_VALIDATION Plot one wall formulation against Ghia et al.

benchmark = ghia_re1000();
metrics = compare_single_result(result,benchmark);

handles.centerlines = figure('Name',sprintf('Cavity: %s',result.formulation));
subplot(1,2,1)
plot(result.uCenterline,result.uCenterlineCoordinates,'LineWidth',1.8)
hold on
plot(benchmark.u,benchmark.uY,'ko','MarkerFaceColor','w','MarkerSize',5)
xlabel('u/U_{lid}')
ylabel('y/L')
title(sprintf('Vertical centerline (rel. L_2 = %.3g)',metrics.uRelativeL2))
legend(strrep(result.formulation,'-',' '),'Ghia et al. (1982)', ...
    'Location','best')
grid on
box on

subplot(1,2,2)
plot(result.vCenterlineCoordinates,result.vCenterline,'LineWidth',1.8)
hold on
plot(benchmark.vX,benchmark.v,'ko','MarkerFaceColor','w','MarkerSize',5)
xlabel('x/L')
ylabel('v/U_{lid}')
title(sprintf('Horizontal centerline (rel. L_2 = %.3g)',metrics.vRelativeL2))
legend(strrep(result.formulation,'-',' '),'Ghia et al. (1982)', ...
    'Location','best')
grid on
box on

handles.convergence = plot_convergence_history(result.history, ...
    sprintf('Cavity convergence: %s',strrep(result.formulation,'-',' ')));
end

function metrics = compare_single_result(result,benchmark)
uNumerical = interp1(result.uCenterlineCoordinates, ...
    result.uCenterline,benchmark.uY,'pchip');
vNumerical = interp1(result.vCenterlineCoordinates, ...
    result.vCenterline,benchmark.vX,'pchip');
metrics.uRelativeL2 = norm(uNumerical-benchmark.u,2) ...
    /max(norm(benchmark.u,2),eps);
metrics.vRelativeL2 = norm(vNumerical-benchmark.v,2) ...
    /max(norm(benchmark.v,2),eps);
end
