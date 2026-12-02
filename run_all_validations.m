%% Run every verification and validation case

projectRoot = fileparts(mfilename('fullpath'));
addpath(fullfile(projectRoot,'src'),fullfile(projectRoot,'validation'));

quiet = struct('verbose',false);

results.cavityGhostCell = solve_driven_cavity('ghost-cell',quiet);
results.cavitySourceTerm = solve_driven_cavity('source-term',quiet);
results.cavityComparison = compare_cavity_results( ...
    results.cavityGhostCell,results.cavitySourceTerm);
plot_cavity_comparison(results.cavityGhostCell, ...
    results.cavitySourceTerm,results.cavityComparison);

results.channel = solve_open_flow('channel',quiet);
results.channelValidation = validate_developing_channel(results.channel);
plot_channel_validation(results.channel,results.channelValidation);

results.flatPlate = solve_open_flow('flat-plate',quiet);
results.flatPlateValidation = validate_flat_plate(results.flatPlate);
plot_flat_plate_validation(results.flatPlate,results.flatPlateValidation);

results.periodicChannel = solve_periodic_channel(quiet);
plot_periodic_channel_validation(results.periodicChannel);

fprintf('\nValidation summary\n');
fprintf('Cavity ghost-cell u/v relative L2:       %.3e / %.3e\n', ...
    results.cavityComparison.ghostCell.uRelativeL2, ...
    results.cavityComparison.ghostCell.vRelativeL2);
fprintf('Cavity source-term u/v relative L2:      %.3e / %.3e\n', ...
    results.cavityComparison.sourceTerm.uRelativeL2, ...
    results.cavityComparison.sourceTerm.vRelativeL2);
fprintf('Developing-channel flow imbalance:       %.3e\n', ...
    results.channelValidation.relativeFlowImbalance);
fprintf('Flat-plate mean Blasius relative L2:      %.3e\n', ...
    results.flatPlateValidation.meanRelativeL2Error);
fprintf('Periodic-channel Poiseuille relative L2:  %.3e\n', ...
    results.periodicChannel.relativeL2Error);
