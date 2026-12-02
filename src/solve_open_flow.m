function result = solve_open_flow(caseType,userOptions)
%SOLVE_OPEN_FLOW Solve an inlet/outlet channel or flat-plate case.
%   RESULT = SOLVE_OPEN_FLOW(CASETYPE,OPTIONS) supports:
%     'channel'    - no-slip walls at y = 0 and y = Ly
%     'flat-plate' - no-slip at y = 0 and free-slip at y = Ly
%
%   A uniform velocity is prescribed at the inlet and a pressure outlet is
%   imposed through zero pressure correction outside the last cell. The
%   solver uses a staggered finite-volume grid and SIMPLE coupling.

if nargin < 1 || isempty(caseType)
    caseType = 'channel';
end
if nargin < 2
    userOptions = struct();
end

defaults = struct( ...
    'Lx',5, ...
    'Ly',1, ...
    'Nx',100, ...
    'Ny',20, ...
    'Re',1000, ...
    'inletU',1, ...
    'inletV',0, ...
    'outletPressure',0, ...
    'pressureRelaxation',0.8, ...
    'velocityRelaxation',0.4, ...
    'continuityTolerance',1e-7, ...
    'momentumTolerance',1e-5, ...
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
validateattributes(options.inletU,{'numeric'},{'scalar','real','finite'});
validateattributes(options.inletV,{'numeric'},{'scalar','real','finite'});
validateattributes(options.outletPressure,{'numeric'}, ...
    {'scalar','real','finite'});

caseType = lower(char(caseType));
if ~any(strcmp(caseType,{'channel','flat-plate'}))
    error('simpleFVM:UnknownOpenFlowCase', ...
        'caseType must be ''channel'' or ''flat-plate''.');
end

Lx = options.Lx;
Ly = options.Ly;
Nx = options.Nx;
Ny = options.Ny;
Re = options.Re;
Uin = options.inletU;
Vin = options.inletV;
alphaP = options.pressureRelaxation;
alphaU = options.velocityRelaxation;
dx = Lx/Nx;
dy = Ly/Ny;

u = Uin*ones(Ny+2,Nx+1);
v = zeros(Ny+1,Nx+2);
uPredicted = u;
vPredicted = v;
p = zeros(Ny,Nx);
pCorrection = zeros(Ny+2,Nx+2);
pCorrectionNew = pCorrection;
aPu = zeros(size(u));
aPv = zeros(size(v));

[u,v] = apply_open_boundaries(u,v,caseType,Uin,Vin,true);

momentumX = zeros(options.maximumIterations,1);
momentumY = zeros(options.maximumIterations,1);
continuity = zeros(options.maximumIterations,1);

iteration = 1;
while iteration <= options.maximumIterations
    %% x-momentum equation
    uEastFluxVelocity = 0.5*(u(2:end-1,2:end-1)+u(2:end-1,3:end));
    uWestFluxVelocity = 0.5*(u(2:end-1,1:end-2)+u(2:end-1,2:end-1));
    vSouthFluxVelocity = 0.5*(v(1:end-1,3:end-1)+v(1:end-1,2:end-2));
    vNorthFluxVelocity = 0.5*(v(2:end,3:end-1)+v(2:end,2:end-2));

    Fe = uEastFluxVelocity*dy;
    Fw = uWestFluxVelocity*dy;
    Fn = vNorthFluxVelocity*dx;
    Fs = vSouthFluxVelocity*dx;

    aE = max(0,-Fe)+dy/(Re*dx);
    aW = max(0, Fw)+dy/(Re*dx);
    aN = max(0,-Fn)+dx/(Re*dy);
    aS = max(0, Fs)+dx/(Re*dy);
    aPInternalU = aE+aW+aN+aS+Fe+Fn-Fw-Fs;
    aPu(2:end-1,2:end-1) = aPInternalU;

    rhsU = aE.*u(2:end-1,3:end) ...
         + aN.*u(3:end,2:end-1) ...
         + aW.*u(2:end-1,1:end-2) ...
         + aS.*u(1:end-2,2:end-1) ...
         + (p(:,1:end-1)-p(:,2:end))*dy;

    uPredicted(2:end-1,2:end-1) = rhsU./aPInternalU;
    [uPredicted,~] = apply_open_boundaries( ...
        uPredicted,vPredicted,caseType,Uin,Vin,true);

    denominatorU = sum(abs(aPInternalU.*u(2:end-1,2:end-1)),'all');
    residualU = sum(abs(rhsU-aPInternalU.*u(2:end-1,2:end-1)),'all') ...
        /max(denominatorU,eps);

    %% y-momentum equation
    uWestFluxVelocity = 0.5*(u(3:end-1,1:end-1)+u(2:end-2,1:end-1));
    uEastFluxVelocity = 0.5*(u(3:end-1,2:end)+u(2:end-2,2:end));
    vNorthFluxVelocity = 0.5*(v(2:end-1,2:end-1)+v(3:end,2:end-1));
    vSouthFluxVelocity = 0.5*(v(1:end-2,2:end-1)+v(2:end-1,2:end-1));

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

    rhsV = aE.*v(2:end-1,3:end) ...
         + aN.*v(3:end,2:end-1) ...
         + aW.*v(2:end-1,1:end-2) ...
         + aS.*v(1:end-2,2:end-1) ...
         + (p(1:end-1,:)-p(2:end,:))*dx;

    vPredicted(2:end-1,2:end-1) = rhsV./aPInternalV;
    [~,vPredicted] = apply_open_boundaries( ...
        uPredicted,vPredicted,caseType,Uin,Vin,true);

    denominatorV = sum(abs(aPInternalV.*v(2:end-1,2:end-1)),'all');
    residualV = sum(abs(rhsV-aPInternalV.*v(2:end-1,2:end-1)),'all') ...
        /max(denominatorV,eps);

    %% Pressure-correction equation with a fixed-pressure outlet
    dUInternal = dy^2./max(aPInternalU,eps);
    aPOutlet = max(aPu(2:end-1,end-1),eps);
    dUOutlet = dy^2./aPOutlet;

    aEastP = zeros(Ny,Nx);
    aWestP = zeros(Ny,Nx);
    aEastP(:,1:end-1) = dUInternal;
    aEastP(:,end) = dUOutlet;
    aWestP(:,2:end) = dUInternal;

    dVInternal = dx^2./max(aPInternalV,eps);
    aNorthP = zeros(Ny,Nx);
    aSouthP = zeros(Ny,Nx);
    aNorthP(1:end-1,:) = dVInternal;
    aSouthP(2:end,:) = dVInternal;
    aPressure = aEastP+aWestP+aNorthP+aSouthP;

    massImbalance = (uPredicted(2:end-1,1:end-1) ...
                    -uPredicted(2:end-1,2:end))*dy ...
                  + (vPredicted(1:end-1,2:end-1) ...
                    -vPredicted(2:end,2:end-1))*dx;

    pCorrection(:) = 0;
    pCorrectionNew(:) = 0;
    for sweep = 1:options.maximumPressureSweeps
        pCorrectionNew(2:end-1,2:end-1) = ( ...
              aEastP.*pCorrection(2:end-1,3:end) ...
            + aNorthP.*pCorrection(3:end,2:end-1) ...
            + aWestP.*pCorrection(2:end-1,1:end-2) ...
            + aSouthP.*pCorrection(1:end-2,2:end-1) ...
            + massImbalance)./aPressure;

        if sweep >= options.minimumPressureSweeps ...
                && mod(sweep,options.pressureCheckInterval) == 0
            change = max(abs(pCorrectionNew(2:end-1,2:end-1) ...
                           -pCorrection(2:end-1,2:end-1)),[],'all');
            scale = max(abs(pCorrectionNew(2:end-1,2:end-1)),[],'all');
            pressureConverged = change <= options.pressureAbsoluteTolerance ...
                + options.pressureRelativeTolerance*scale;
        else
            pressureConverged = false;
        end

        pCorrection = alphaP*pCorrectionNew+(1-alphaP)*pCorrection;
        if pressureConverged
            break
        end
    end

    residualContinuity = sum(abs(massImbalance),'all');

    %% SIMPLE corrections
    p = p+pCorrection(2:end-1,2:end-1);
    p = p-mean(p(:,end),'all')+options.outletPressure;

    uCorrection = zeros(size(u));
    uCorrection(2:end-1,2:end-1) = ( ...
        pCorrection(2:end-1,2:end-2) ...
       -pCorrection(2:end-1,3:end-1))*dy./aPInternalU;
    % The pressure correction outside the outlet is zero.
    uCorrection(2:end-1,end) = ( ...
        pCorrection(2:end-1,end-1)-pCorrection(2:end-1,end)) ...
        .*dy./aPOutlet;
    uPredicted = uPredicted+uCorrection;
    u = alphaU*uPredicted+(1-alphaU)*u;

    vCorrection = zeros(size(v));
    vCorrection(2:end-1,2:end-1) = ( ...
        pCorrection(2:end-2,2:end-1) ...
       -pCorrection(3:end-1,2:end-1))*dx./aPInternalV;
    vPredicted = vPredicted+vCorrection;
    v = alphaU*vPredicted+(1-alphaU)*v;

    [u,v] = apply_open_boundaries(u,v,caseType,Uin,Vin,false);

    momentumX(iteration) = residualU;
    momentumY(iteration) = residualV;
    continuity(iteration) = residualContinuity;

    inletFlow = sum(u(2:end-1,1))*dy;
    outletFlow = sum(u(2:end-1,end))*dy;
    if options.verbose && (iteration == 1 || mod(iteration,100) == 0)
        fprintf(['Iter = %5d | continuity = %9.3e | x-momentum = %9.3e | ', ...
                 'y-momentum = %9.3e | Qin-Qout = %9.3e | ', ...
                 'pressure sweeps = %4d\n'], ...
            iteration,residualContinuity,residualU,residualV, ...
            inletFlow-outletFlow,sweep);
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
inletFlow = sum(u(2:end-1,1))*dy;
outletFlow = sum(u(2:end-1,end))*dy;

result.caseName = caseType;
result.options = options;
result.u = u;
result.v = v;
result.p = p;
result.xU = 0:dx:Lx;
result.yU = (dy/2:dy:Ly-dy/2).';
result.xV = (dx/2:dx:Lx-dx/2).';
result.yV = 0:dy:Ly;
result.inletFlow = inletFlow;
result.outletFlow = outletFlow;
result.relativeFlowImbalance = abs(inletFlow-outletFlow)/max(abs(inletFlow),eps);
result.history = history;
result.iterations = nIterations;
result.converged = converged;
result.finalResiduals = struct( ...
    'momentumX',residualU, ...
    'momentumY',residualV, ...
    'continuity',residualContinuity);

if options.verbose
    fprintf(['Finished %s case after %d iterations (converged: %d). ', ...
             'Qin = %.8f, Qout = %.8f.\n'], ...
        caseType,nIterations,converged,inletFlow,outletFlow);
end
end

function [u,v] = apply_open_boundaries(u,v,caseType,Uin,Vin,setOutletGuess)
% Tangential velocities use dummy values at the horizontal boundaries.

u(1,:) = -u(2,:);
if strcmp(caseType,'channel')
    u(end,:) = -u(end-1,:);
else
    u(end,:) = u(end-1,:);
end
u(2:end-1,1) = Uin;
if setOutletGuess
    u(2:end-1,end) = u(2:end-1,end-1);
end

v(1,:) = 0;
v(end,:) = 0;
v(:,1) = 2*Vin-v(:,2);
v(:,end) = v(:,end-1);
end
