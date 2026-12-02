function result = solve_periodic_channel(userOptions)
%SOLVE_PERIODIC_CHANNEL Solve pressure-driven streamwise-periodic flow.
%   RESULT = SOLVE_PERIODIC_CHANNEL(OPTIONS) solves plane Poiseuille flow
%   on a staggered finite-volume grid. The stored pressure is the periodic
%   component; a constant mean dp/dx is applied in the x-momentum equation.

if nargin < 1
    userOptions = struct();
end

defaults = struct( ...
    'Lx',1, ...
    'Ly',1, ...
    'Nx',20, ...
    'Ny',20, ...
    'Re',1000, ...
    'targetBulkVelocity',1, ...
    'pressureGradient',[], ...
    'useAnalyticalInitialGuess',true, ...
    'pressureRelaxation',0.8, ...
    'velocityRelaxation',0.4, ...
    'continuityTolerance',1e-8, ...
    'momentumTolerance',1e-6, ...
    'minimumIterations',100, ...
    'maximumIterations',15000, ...
    'maximumPressureSweeps',500, ...
    'minimumPressureSweeps',20, ...
    'pressureCheckInterval',10, ...
    'pressureAbsoluteTolerance',1e-8, ...
    'pressureRelativeTolerance',1e-3, ...
    'verbose',true);

options = merge_options(defaults,userOptions);
validate_common_options(options);
validateattributes(options.targetBulkVelocity,{'numeric'}, ...
    {'scalar','real','finite','positive'});
if ~isempty(options.pressureGradient)
    validateattributes(options.pressureGradient,{'numeric'}, ...
        {'scalar','real','finite','negative'});
end
if ~(islogical(options.useAnalyticalInitialGuess) ...
        && isscalar(options.useAnalyticalInitialGuess))
    error('simpleFVM:InvalidInitialGuessOption', ...
        'useAnalyticalInitialGuess must be a scalar logical value.');
end

Lx = options.Lx;
Ly = options.Ly;
Nx = options.Nx;
Ny = options.Ny;
Re = options.Re;
alphaP = options.pressureRelaxation;
alphaU = options.velocityRelaxation;
dx = Lx/Nx;
dy = Ly/Ny;
yU = (dy/2:dy:Ly-dy/2).';

continuumPressureGradient = -12*options.targetBulkVelocity/(Re*Ly^2);
if isempty(options.pressureGradient)
    unitGradientProfile = 0.5*Re*yU.*(Ly-yU);
    pressureGradient = -options.targetBulkVelocity/mean(unitGradientProfile);
else
    pressureGradient = options.pressureGradient;
end

u = zeros(Ny+2,Nx+1);
v = zeros(Ny+1,Nx+2);
uPredicted = u;
vPredicted = v;
p = zeros(Ny,Nx);
aPu = zeros(size(u));
aPv = zeros(size(v));

if options.useAnalyticalInitialGuess
    initialProfile = -0.5*pressureGradient*Re*yU.*(Ly-yU);
    u(2:end-1,1:Nx) = repmat(initialProfile,1,Nx);
end
[u,v] = apply_periodic_boundaries(u,v,Nx);

momentumX = zeros(options.maximumIterations,1);
momentumY = zeros(options.maximumIterations,1);
continuity = zeros(options.maximumIterations,1);

iteration = 1;
while iteration <= options.maximumIterations
    %% x-momentum equation on the unique periodic faces
    uCore = u(2:end-1,1:Nx);
    uEast = circshift(uCore,[0,-1]);
    uWest = circshift(uCore,[0,1]);
    vSouth = v(1:end-1,2:end-1);
    vNorth = v(2:end,2:end-1);

    uEastFluxVelocity = 0.5*(uCore+uEast);
    uWestFluxVelocity = 0.5*(uWest+uCore);
    vSouthFluxVelocity = 0.5*(vSouth+circshift(vSouth,[0,1]));
    vNorthFluxVelocity = 0.5*(vNorth+circshift(vNorth,[0,1]));

    Fe = uEastFluxVelocity*dy;
    Fw = uWestFluxVelocity*dy;
    Fn = vNorthFluxVelocity*dx;
    Fs = vSouthFluxVelocity*dx;

    aE = max(0,-Fe)+dy/(Re*dx);
    aW = max(0, Fw)+dy/(Re*dx);
    aN = max(0,-Fn)+dx/(Re*dy);
    aS = max(0, Fs)+dx/(Re*dy);
    aPInternalU = aE+aW+aN+aS+Fe+Fn-Fw-Fs;
    aPu(2:end-1,1:Nx) = aPInternalU;
    aPu(2:end-1,end) = aPInternalU(:,1);

    pressureWest = circshift(p,[0,1]);
    meanGradientSource = -pressureGradient*dx*dy*ones(Ny,Nx);
    rhsU = aE.*uEast+aW.*uWest ...
         + aN.*u(3:end,1:Nx)+aS.*u(1:end-2,1:Nx) ...
         + (pressureWest-p)*dy+meanGradientSource;

    uPredictedCore = rhsU./aPInternalU;
    uPredicted(2:end-1,1:Nx) = uPredictedCore;
    [uPredicted,~] = apply_periodic_boundaries(uPredicted,vPredicted,Nx);

    denominatorU = sum(abs(aPInternalU.*uCore),'all');
    residualU = sum(abs(rhsU-aPInternalU.*uCore),'all') ...
        /max(denominatorU,eps);

    %% y-momentum equation on the periodic pressure-cell columns
    vCore = v(2:end-1,2:end-1);
    vEast = circshift(vCore,[0,-1]);
    vWest = circshift(vCore,[0,1]);

    uWestFluxVelocity = 0.5*(u(3:end-1,1:Nx)+u(2:end-2,1:Nx));
    uEastFluxVelocity = 0.5*(u(3:end-1,2:end)+u(2:end-2,2:end));
    vNorthFluxVelocity = 0.5*(vCore+v(3:end,2:end-1));
    vSouthFluxVelocity = 0.5*(v(1:end-2,2:end-1)+vCore);

    Fe = uEastFluxVelocity*dy;
    Fw = uWestFluxVelocity*dy;
    Fn = vNorthFluxVelocity*dx;
    Fs = vSouthFluxVelocity*dx;

    aE = max(0,-Fe)+dy/(Re*dx);
    aW = max(0, Fw)+dy/(Re*dx);
    aN = max(0,-Fn)+dx/(Re*dy);
    aS = max(0, Fs)+dx/(Re*dy);
    aPInternalV = aE+aW+aN+aS+Fe+Fn-Fw-Fs;
    aPv(2:end-1,2:end-1) = aPInternalV;

    rhsV = aE.*vEast+aW.*vWest ...
         + aN.*v(3:end,2:end-1)+aS.*v(1:end-2,2:end-1) ...
         + (p(1:end-1,:)-p(2:end,:))*dx;

    vPredictedCore = rhsV./aPInternalV;
    vPredicted(2:end-1,2:end-1) = vPredictedCore;
    [~,vPredicted] = apply_periodic_boundaries(uPredicted,vPredicted,Nx);

    denominatorV = sum(abs(aPInternalV.*vCore),'all');
    residualV = sum(abs(rhsV-aPInternalV.*vCore),'all') ...
        /max(denominatorV,eps);

    %% Periodic pressure-correction equation
    aWestP = dy^2./max(aPInternalU,eps);
    aEastP = circshift(aWestP,[0,-1]);
    dVInternal = dx^2./max(aPInternalV,eps);
    aNorthP = zeros(Ny,Nx);
    aSouthP = zeros(Ny,Nx);
    aNorthP(1:end-1,:) = dVInternal;
    aSouthP(2:end,:) = dVInternal;
    aPressure = aEastP+aWestP+aNorthP+aSouthP;

    uWestCell = uPredictedCore;
    uEastCell = circshift(uPredictedCore,[0,-1]);
    vSouthCell = vPredicted(1:end-1,2:end-1);
    vNorthCell = vPredicted(2:end,2:end-1);
    massImbalance = (uWestCell-uEastCell)*dy ...
        +(vSouthCell-vNorthCell)*dx;

    pCorrection = zeros(Ny,Nx);
    pCorrectionNew = zeros(Ny,Nx);
    for sweep = 1:options.maximumPressureSweeps
        pEast = circshift(pCorrection,[0,-1]);
        pWest = circshift(pCorrection,[0,1]);
        pNorth = circshift(pCorrection,[-1,0]);
        pSouth = circshift(pCorrection,[1,0]);

        pCorrectionNew = (aEastP.*pEast+aWestP.*pWest ...
            +aNorthP.*pNorth+aSouthP.*pSouth+massImbalance)./aPressure;
        pCorrectionNew(1,1) = 0;

        if sweep >= options.minimumPressureSweeps ...
                && mod(sweep,options.pressureCheckInterval) == 0
            change = max(abs(pCorrectionNew-pCorrection),[],'all');
            scale = max(abs(pCorrectionNew),[],'all');
            pressureConverged = change <= options.pressureAbsoluteTolerance ...
                + options.pressureRelativeTolerance*scale;
        else
            pressureConverged = false;
        end

        pCorrection = alphaP*pCorrectionNew+(1-alphaP)*pCorrection;
        pCorrection(1,1) = 0;
        if pressureConverged
            break
        end
    end

    residualContinuity = sum(abs(massImbalance),'all');

    %% SIMPLE corrections
    p = p+pCorrection;
    p = p-mean(p,'all');

    pressureWestFace = circshift(pCorrection,[0,1]);
    uCorrectionCore = (pressureWestFace-pCorrection)*dy./aPInternalU;
    uPredictedCore = uPredictedCore+uCorrectionCore;
    u(2:end-1,1:Nx) = alphaU*uPredictedCore+(1-alphaU)*uCore;

    vCorrectionCore = (pCorrection(1:end-1,:) ...
                      -pCorrection(2:end,:))*dx./aPInternalV;
    vPredictedCore = vPredictedCore+vCorrectionCore;
    v(2:end-1,2:end-1) = alphaU*vPredictedCore+(1-alphaU)*vCore;
    [u,v] = apply_periodic_boundaries(u,v,Nx);

    momentumX(iteration) = residualU;
    momentumY(iteration) = residualV;
    continuity(iteration) = residualContinuity;

    bulkVelocity = mean(sum(u(2:end-1,1:Nx),1)*dy/Ly);
    if options.verbose && (iteration == 1 || mod(iteration,100) == 0)
        fprintf(['Iter = %5d | continuity = %9.3e | x-momentum = %9.3e | ', ...
                 'y-momentum = %9.3e | Ubulk = %.8f | ', ...
                 'pressure sweeps = %4d\n'], ...
            iteration,residualContinuity,residualU,residualV, ...
            bulkVelocity,sweep);
    end

    converged = iteration >= options.minimumIterations ...
        && max(residualU,residualV) <= options.momentumTolerance ...
        && residualContinuity <= options.continuityTolerance;
    if converged
        break
    end
    iteration = iteration+1;
end

nIterations = min(iteration,options.maximumIterations);
history = build_history(momentumX,momentumY,continuity,nIterations);
uNative = u(2:end-1,1:Nx);
uProfile = mean(uNative,2);
uAnalytical = -0.5*pressureGradient*Re*yU.*(Ly-yU);
bulkVelocity = mean(sum(uNative,1)*dy/Ly);

result.caseName = 'streamwise-periodic channel';
result.options = options;
result.u = u;
result.v = v;
result.pPeriodic = p;
result.xU = (0:Nx-1)*dx;
result.yU = yU;
result.uProfile = uProfile;
result.uAnalytical = uAnalytical;
result.pressureGradient = pressureGradient;
result.continuumPressureGradient = continuumPressureGradient;
result.bulkVelocity = bulkVelocity;
result.bulkReynoldsNumber = bulkVelocity*Ly*Re;
result.relativeL2Error = norm(uProfile-uAnalytical,2) ...
    /max(norm(uAnalytical,2),eps);
result.maximumAbsoluteError = max(abs(uProfile-uAnalytical));
result.periodicityError = max(abs(u(:,end)-u(:,1)),[],'all');
result.history = history;
result.iterations = nIterations;
result.converged = converged;
result.finalResiduals = struct( ...
    'momentumX',residualU, ...
    'momentumY',residualV, ...
    'continuity',residualContinuity);

if options.verbose
    fprintf(['Finished periodic channel after %d iterations (converged: %d). ', ...
             'Relative L2 profile error = %.3e.\n'], ...
        nIterations,converged,result.relativeL2Error);
end
end

function [u,v] = apply_periodic_boundaries(u,v,Nx)
% No-slip walls plus duplicate/ghost values for periodicity.

u(1,1:Nx) = -u(2,1:Nx);
u(end,1:Nx) = -u(end-1,1:Nx);
u(:,end) = u(:,1);

v(1,:) = 0;
v(end,:) = 0;
v(:,1) = v(:,end-1);
v(:,end) = v(:,2);
end
