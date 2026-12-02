function result = solve_driven_cavity(formulation,userOptions)
%SOLVE_DRIVEN_CAVITY Solve the square lid-driven cavity with SIMPLE.
%   RESULT = SOLVE_DRIVEN_CAVITY(FORMULATION,OPTIONS) uses a staggered
%   finite-volume grid, first-order upwind convection, central diffusion,
%   and SIMPLE pressure-velocity coupling.
%
%   FORMULATION is one of:
%     'ghost-cell'  - mirrored dummy-cell tangential wall values
%     'source-term' - wall diffusion incorporated in aP and the source
%
%   OPTIONS is a scalar structure. See the defaults below for supported
%   fields. RESULT contains the staggered fields, native centerline data,
%   convergence history, configuration, and final residuals.

if nargin < 1 || isempty(formulation)
    formulation = 'ghost-cell';
end
if nargin < 2
    userOptions = struct();
end

defaults = struct( ...
    'Lx',1, ...
    'Ly',1, ...
    'Nx',40, ...
    'Ny',40, ...
    'Re',1000, ...
    'lidVelocity',1, ...
    'pressureRelaxation',0.8, ...
    'velocityRelaxation',0.4, ...
    'continuityTolerance',1e-7, ...
    'momentumTolerance',1e-5, ...
    'minimumIterations',100, ...
    'maximumIterations',10000, ...
    'maximumPressureSweeps',1000, ...
    'minimumPressureSweeps',20, ...
    'pressureCheckInterval',10, ...
    'pressureAbsoluteTolerance',1e-8, ...
    'pressureRelativeTolerance',1e-3, ...
    'verbose',true);

options = merge_options(defaults,userOptions);
validate_common_options(options);
validateattributes(options.lidVelocity,{'numeric'}, ...
    {'scalar','real','finite','positive'});

formulation = lower(char(formulation));
validFormulations = {'ghost-cell','source-term'};
if ~any(strcmp(formulation,validFormulations))
    error('simpleFVM:UnknownWallFormulation', ...
        'Formulation must be ''ghost-cell'' or ''source-term''.');
end

Lx = options.Lx;
Ly = options.Ly;
Nx = options.Nx;
Ny = options.Ny;
Re = options.Re;
uLid = options.lidVelocity;
alphaP = options.pressureRelaxation;
alphaU = options.velocityRelaxation;
dx = Lx/Nx;
dy = Ly/Ny;

% Staggered arrays include the boundary faces and required padding.
u = zeros(Ny+2,Nx+1);
v = zeros(Ny+1,Nx+2);
uPredicted = u;
vPredicted = v;
p = zeros(Ny,Nx);
pCorrection = zeros(Ny+2,Nx+2);
pCorrectionNew = pCorrection;
aPu = zeros(size(u));
aPv = zeros(size(v));

[u,v] = apply_cavity_boundaries(u,v,formulation,uLid);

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

    if strcmp(formulation,'source-term')
        aSouthWall = aS(1,:);
        aNorthWall = aN(end,:);
        aS(1,:) = 0;
        aN(end,:) = 0;

        aPInternalU = aE+aW+aN+aS+Fe+Fn-Fw-Fs;
        aPInternalU(1,:) = aPInternalU(1,:)+2*aSouthWall;
        aPInternalU(end,:) = aPInternalU(end,:)+2*aNorthWall;

        wallSourceU = zeros(size(aE));
        wallSourceU(end,:) = 2*aNorthWall*uLid;
    else
        aPInternalU = aE+aW+aN+aS+Fe+Fn-Fw-Fs;
        wallSourceU = zeros(size(aE));
    end
    aPu(2:end-1,2:end-1) = aPInternalU;

    rhsU = aE.*u(2:end-1,3:end) ...
         + aN.*u(3:end,2:end-1) ...
         + aW.*u(2:end-1,1:end-2) ...
         + aS.*u(1:end-2,2:end-1) ...
         + (p(:,1:end-1)-p(:,2:end))*dy ...
         + wallSourceU;

    uPredicted(2:end-1,2:end-1) = rhsU./aPInternalU;
    [uPredicted,~] = apply_cavity_boundaries( ...
        uPredicted,vPredicted,formulation,uLid);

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

    if strcmp(formulation,'source-term')
        aWestWall = aW(:,1);
        aEastWall = aE(:,end);
        aW(:,1) = 0;
        aE(:,end) = 0;

        aPInternalV = aE+aW+aN+aS+Fe+Fn-Fw-Fs;
        aPInternalV(:,1) = aPInternalV(:,1)+2*aWestWall;
        aPInternalV(:,end) = aPInternalV(:,end)+2*aEastWall;
        wallSourceV = zeros(size(aE));
    else
        aPInternalV = aE+aW+aN+aS+Fe+Fn-Fw-Fs;
        wallSourceV = zeros(size(aE));
    end
    aPv(2:end-1,2:end-1) = aPInternalV;

    rhsV = aE.*v(2:end-1,3:end) ...
         + aN.*v(3:end,2:end-1) ...
         + aW.*v(2:end-1,1:end-2) ...
         + aS.*v(1:end-2,2:end-1) ...
         + (p(1:end-1,:)-p(2:end,:))*dx ...
         + wallSourceV;

    vPredicted(2:end-1,2:end-1) = rhsV./aPInternalV;
    [~,vPredicted] = apply_cavity_boundaries( ...
        uPredicted,vPredicted,formulation,uLid);

    denominatorV = sum(abs(aPInternalV.*v(2:end-1,2:end-1)),'all');
    residualV = sum(abs(rhsV-aPInternalV.*v(2:end-1,2:end-1)),'all') ...
        /max(denominatorV,eps);

    %% Pressure-correction equation
    aEastP = dy^2./max(aPu(2:end-1,2:end),eps);
    aWestP = dy^2./max(aPu(2:end-1,1:end-1),eps);
    aNorthP = dx^2./max(aPv(2:end,2:end-1),eps);
    aSouthP = dx^2./max(aPv(1:end-1,2:end-1),eps);

    aEastP(:,end) = 0;
    aWestP(:,1) = 0;
    aNorthP(end,:) = 0;
    aSouthP(1,:) = 0;

    massImbalance = (uPredicted(2:end-1,1:end-1) ...
                    -uPredicted(2:end-1,2:end))*dy ...
                  + (vPredicted(1:end-1,2:end-1) ...
                    -vPredicted(2:end,2:end-1))*dx;

    pCorrection(:) = 0;
    pCorrectionNew(:) = 0;
    aPressure = aEastP+aWestP+aNorthP+aSouthP;

    for sweep = 1:options.maximumPressureSweeps
        pCorrectionNew(2:end-1,2:end-1) = ( ...
              aEastP.*pCorrection(2:end-1,3:end) ...
            + aNorthP.*pCorrection(3:end,2:end-1) ...
            + aWestP.*pCorrection(2:end-1,1:end-2) ...
            + aSouthP.*pCorrection(1:end-2,2:end-1) ...
            + massImbalance)./aPressure;

        % The closed-domain pressure requires one reference value.
        pCorrectionNew(2,2) = 0;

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
        pCorrection(2,2) = 0;
        if pressureConverged
            break
        end
    end

    residualContinuity = sum(abs(massImbalance),'all');

    %% SIMPLE corrections and under-relaxation
    p = p+pCorrection(2:end-1,2:end-1);
    p = p-p(1,1);

    uCorrection = zeros(size(u));
    uCorrection(2:end-1,2:end-1) = ( ...
        pCorrection(2:end-1,2:end-2) ...
       -pCorrection(2:end-1,3:end-1))*dy./aPInternalU;
    uPredicted = uPredicted+uCorrection;
    u = alphaU*uPredicted+(1-alphaU)*u;

    vCorrection = zeros(size(v));
    vCorrection(2:end-1,2:end-1) = ( ...
        pCorrection(2:end-2,2:end-1) ...
       -pCorrection(3:end-1,2:end-1))*dx./aPInternalV;
    vPredicted = vPredicted+vCorrection;
    v = alphaU*vPredicted+(1-alphaU)*v;

    [u,v] = apply_cavity_boundaries(u,v,formulation,uLid);

    momentumX(iteration) = residualU;
    momentumY(iteration) = residualV;
    continuity(iteration) = residualContinuity;

    if options.verbose && (iteration == 1 || mod(iteration,100) == 0)
        fprintf(['Iter = %5d | continuity = %9.3e | x-momentum = %9.3e | ', ...
                 'y-momentum = %9.3e | pressure sweeps = %4d\n'], ...
            iteration,residualContinuity,residualU,residualV,sweep);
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

xU = 0:dx:Lx;
yU = (dy/2:dy:Ly-dy/2).';
xV = (dx/2:dx:Lx-dx/2).';
yV = 0:dy:Ly;
jMidU = max(1,min(Nx+1,round(0.5*Lx/dx)+1));
iMidV = max(1,min(Ny+1,round(0.5*Ly/dy)+1));

result.caseName = 'lid-driven cavity';
result.formulation = formulation;
result.options = options;
result.u = u;
result.v = v;
result.p = p;
result.xU = xU;
result.yU = yU;
result.xV = xV;
result.yV = yV;
result.uCenterlineCoordinates = [0;yU/Ly;1];
result.uCenterline = [0;u(2:end-1,jMidU)/uLid;1];
result.vCenterlineCoordinates = [0;xV/Lx;1];
result.vCenterline = [0;v(iMidV,2:end-1).'/uLid;0];
result.uCenterlineLocation = xU(jMidU)/Lx;
result.vCenterlineLocation = yV(iMidV)/Ly;
result.history = history;
result.iterations = nIterations;
result.converged = converged;
result.finalResiduals = struct( ...
    'momentumX',residualU, ...
    'momentumY',residualV, ...
    'continuity',residualContinuity);

if options.verbose
    fprintf('Finished %s formulation after %d iterations (converged: %d).\n', ...
        formulation,nIterations,converged);
end
end

function [u,v] = apply_cavity_boundaries(u,v,formulation,uLid)
% Apply physical and padding values for the selected wall treatment.

u(:,1) = 0;
u(:,end) = 0;
v(1,:) = 0;
v(end,:) = 0;

if strcmp(formulation,'ghost-cell')
    u(1,:) = -u(2,:);
    u(end,:) = 2*uLid-u(end-1,:);
    u(:,1) = 0;
    u(:,end) = 0;

    v(:,1) = -v(:,2);
    v(:,end) = -v(:,end-1);
    v(1,:) = 0;
    v(end,:) = 0;
else
    % These values are padding only; wall effects enter the source/diagonal.
    u(1,2:end-1) = 0;
    u(end,2:end-1) = uLid;
    v(2:end-1,1) = 0;
    v(2:end-1,end) = 0;
end
end
