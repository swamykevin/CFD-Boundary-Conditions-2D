%% Developing channel flow with a uniform inlet
% The velocity development is compared with the fully developed
% plane-Poiseuille asymptote. The finite channel is not assumed to be fully
% developed at its outlet.

projectRoot = fileparts(mfilename('fullpath'));
addpath(fullfile(projectRoot,'src'),fullfile(projectRoot,'validation'));

options = struct();
channelFlow = solve_open_flow('channel',options);
channelValidation = validate_developing_channel(channelFlow);
channelFigures = plot_channel_validation(channelFlow,channelValidation);

fprintf('Relative inlet/outlet flow imbalance: %.3e\n', ...
    channelValidation.relativeFlowImbalance);
fprintf('Outlet difference from Poiseuille asymptote: %.3e (relative L2)\n', ...
    channelValidation.outletRelativeL2Difference);
