function validation = validate_developing_channel(result,profileFractions)
%VALIDATE_DEVELOPING_CHANNEL Compare profiles with asymptotic Poiseuille flow.
%   The comparison is a development diagnostic. A finite-length channel is
%   not expected to match the fully developed reference at every station.

if nargin < 2 || isempty(profileFractions)
    profileFractions = [0.05 0.25 0.50 0.75 0.95];
end
validateattributes(profileFractions,{'numeric'}, ...
    {'vector','real','finite','>',0,'<=',1});

Nx = result.options.Nx;
Ly = result.options.Ly;
profileIndices = max(1,min(Nx+1,round(profileFractions*Nx)+1));
bulkVelocity = result.inletFlow/Ly;
eta = result.yU/Ly;
poiseuille = 6*bulkVelocity*eta.*(1-eta);

profiles = repmat(struct('xOverL',[], 'numerical',[], ...
    'relativeL2Difference',[]),numel(profileIndices),1);
for k = 1:numel(profileIndices)
    numerical = result.u(2:end-1,profileIndices(k));
    profiles(k).xOverL = result.xU(profileIndices(k))/result.options.Lx;
    profiles(k).numerical = numerical;
    profiles(k).relativeL2Difference = norm(numerical-poiseuille,2) ...
        /max(norm(poiseuille,2),eps);
end

validation.y = result.yU;
validation.poiseuille = poiseuille;
validation.profiles = profiles;
validation.outletRelativeL2Difference = norm( ...
    result.u(2:end-1,end)-poiseuille,2)/max(norm(poiseuille,2),eps);
validation.relativeFlowImbalance = result.relativeFlowImbalance;
validation.reference = 'Fully developed plane-Poiseuille asymptote';
end
