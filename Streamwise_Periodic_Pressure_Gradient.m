%% Streamwise-periodic pressure-driven channel flow
% The numerical velocity profile is compared directly with the analytical
% plane-Poiseuille solution at the native staggered-grid locations.

projectRoot = fileparts(mfilename('fullpath'));
addpath(fullfile(projectRoot,'src'),fullfile(projectRoot,'validation'));

options = struct();
periodicChannel = solve_periodic_channel(options);
periodicChannelFigures = plot_periodic_channel_validation(periodicChannel);

fprintf('Poiseuille profile relative L2 error: %.3e\n', ...
    periodicChannel.relativeL2Error);
fprintf('Maximum absolute profile error: %.3e\n', ...
    periodicChannel.maximumAbsoluteError);
