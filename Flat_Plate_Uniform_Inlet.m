%% Laminar flow over a flat plate with a uniform inlet
% Profiles away from the leading edge are compared with the classical
% zero-pressure-gradient Blasius similarity solution.

projectRoot = fileparts(mfilename('fullpath'));
addpath(fullfile(projectRoot,'src'),fullfile(projectRoot,'validation'));

options = struct();
flatPlate = solve_open_flow('flat-plate',options);
flatPlateValidation = validate_flat_plate(flatPlate);
flatPlateFigures = plot_flat_plate_validation(flatPlate,flatPlateValidation);

fprintf('Mean Blasius profile relative L2 error: %.3e\n', ...
    flatPlateValidation.meanRelativeL2Error);
fprintf('Relative inlet/outlet flow imbalance: %.3e\n', ...
    flatPlateValidation.relativeFlowImbalance);
