function validation = validate_flat_plate(result,profileFractions)
%VALIDATE_FLAT_PLATE Compare numerical profiles with Blasius similarity.

if nargin < 2 || isempty(profileFractions)
    profileFractions = [0.25 0.50 0.75 0.95];
end
validateattributes(profileFractions,{'numeric'}, ...
    {'vector','real','finite','>',0,'<=',1});

Uinf = result.options.inletU;
validateattributes(Uinf,{'numeric'},{'scalar','real','finite','positive'});
nu = Uinf*result.options.Ly/result.options.Re;
Nx = result.options.Nx;
profileIndices = max(2,min(Nx+1,round(profileFractions*Nx)+1));

profiles = repmat(struct( ...
    'x',[], 'eta',[], 'numerical',[], 'analytical',[], ...
    'relativeL2Error',[], 'maximumAbsoluteError',[]), ...
    numel(profileIndices),1);

for k = 1:numel(profileIndices)
    index = profileIndices(k);
    x = result.xU(index);
    eta = result.yU*sqrt(Uinf/(nu*x));
    numerical = result.u(2:end-1,index)/Uinf;
    analytical = blasius_profile(eta);

    profiles(k).x = x;
    profiles(k).eta = eta;
    profiles(k).numerical = numerical;
    profiles(k).analytical = analytical;
    profiles(k).relativeL2Error = norm(numerical-analytical,2) ...
        /max(norm(analytical,2),eps);
    profiles(k).maximumAbsoluteError = max(abs(numerical-analytical));
end

validation.profiles = profiles;
validation.meanRelativeL2Error = mean([profiles.relativeL2Error]);
validation.maximumAbsoluteError = max([profiles.maximumAbsoluteError]);
validation.relativeFlowImbalance = result.relativeFlowImbalance;
validation.reference = 'Classical zero-pressure-gradient Blasius solution';
end
