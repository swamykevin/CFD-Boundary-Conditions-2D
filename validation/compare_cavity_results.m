function comparison = compare_cavity_results(ghostCell,sourceTerm)
%COMPARE_CAVITY_RESULTS Compare both wall formulations and Ghia et al.

if ghostCell.options.Re ~= 1000 || sourceTerm.options.Re ~= 1000
    error('simpleFVM:GhiaReynoldsNumber', ...
        'The bundled Ghia et al. data are for Re = 1000 only.');
end

benchmark = ghia_re1000();
comparison.ghostCell = cavity_error_metrics(ghostCell,benchmark);
comparison.sourceTerm = cavity_error_metrics(sourceTerm,benchmark);

commonY = unique([ghostCell.uCenterlineCoordinates; ...
                  sourceTerm.uCenterlineCoordinates]);
commonX = unique([ghostCell.vCenterlineCoordinates; ...
                  sourceTerm.vCenterlineCoordinates]);
uGhost = interp1(ghostCell.uCenterlineCoordinates, ...
    ghostCell.uCenterline,commonY,'pchip');
uSource = interp1(sourceTerm.uCenterlineCoordinates, ...
    sourceTerm.uCenterline,commonY,'pchip');
vGhost = interp1(ghostCell.vCenterlineCoordinates, ...
    ghostCell.vCenterline,commonX,'pchip');
vSource = interp1(sourceTerm.vCenterlineCoordinates, ...
    sourceTerm.vCenterline,commonX,'pchip');

comparison.formulationDifference.uRelativeL2 = ...
    norm(uGhost-uSource,2)/max(norm(uGhost,2),eps);
comparison.formulationDifference.vRelativeL2 = ...
    norm(vGhost-vSource,2)/max(norm(vGhost,2),eps);
comparison.benchmark = benchmark;
end

function metrics = cavity_error_metrics(result,benchmark)
uAtBenchmark = interp1(result.uCenterlineCoordinates, ...
    result.uCenterline,benchmark.uY,'pchip');
vAtBenchmark = interp1(result.vCenterlineCoordinates, ...
    result.vCenterline,benchmark.vX,'pchip');

metrics.uAtBenchmark = uAtBenchmark;
metrics.vAtBenchmark = vAtBenchmark;
metrics.uRelativeL2 = norm(uAtBenchmark-benchmark.u,2) ...
    /max(norm(benchmark.u,2),eps);
metrics.vRelativeL2 = norm(vAtBenchmark-benchmark.v,2) ...
    /max(norm(benchmark.v,2),eps);
metrics.uMaximumAbsoluteError = max(abs(uAtBenchmark-benchmark.u));
metrics.vMaximumAbsoluteError = max(abs(vAtBenchmark-benchmark.v));
end
