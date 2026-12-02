%% Driven cavity: Formulation 2 (wall source and diagonal terms)
% Run this file from any working directory. The returned structure is named
% cavityAlternativeTwo and remains in the base workspace for inspection.

projectRoot = fileparts(mfilename('fullpath'));
addpath(fullfile(projectRoot,'src'),fullfile(projectRoot,'validation'));

options = struct();
cavityAlternativeTwo = solve_driven_cavity('source-term',options);
cavityAlternativeTwoFigures = plot_cavity_validation(cavityAlternativeTwo);
