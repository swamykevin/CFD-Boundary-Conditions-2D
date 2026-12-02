%% Driven cavity: Formulation 1 (mirrored ghost-cell wall values)
% Run this file from any working directory. The returned structure is named
% cavityAlternativeOne and remains in the base workspace for inspection.

projectRoot = fileparts(mfilename('fullpath'));
addpath(fullfile(projectRoot,'src'),fullfile(projectRoot,'validation'));

options = struct();
cavityAlternativeOne = solve_driven_cavity('ghost-cell',options);
cavityAlternativeOneFigures = plot_cavity_validation(cavityAlternativeOne);
