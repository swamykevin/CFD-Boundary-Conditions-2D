function uOverUinf = blasius_profile(etaQuery)
%BLASIUS_PROFILE Evaluate the classical Blasius similarity profile.
%   UOVERUINF = BLASIUS_PROFILE(ETA) returns f'(eta), where
%       f''' + 0.5*f*f'' = 0,
%       f(0) = f'(0) = 0,  f'(infinity) = 1.
%   The standard shooting value f''(0) = 0.332057336215196 is used.

validateattributes(etaQuery,{'numeric'},{'real','finite','nonnegative'});
queryShape = size(etaQuery);
etaQuery = etaQuery(:);
if isempty(etaQuery)
    uOverUinf = reshape(etaQuery,queryShape);
    return
end

etaMaximum = max(12,max(etaQuery));
initialState = [0;0;0.332057336215196];
odeOptions = odeset('RelTol',1e-10,'AbsTol',1e-12);
[eta,state] = ode45(@blasius_ode,[0 etaMaximum],initialState,odeOptions);
uOverUinf = interp1(eta,state(:,2),etaQuery,'pchip');
uOverUinf = reshape(uOverUinf,queryShape);
end

function derivative = blasius_ode(~,state)
derivative = [state(2);state(3);-0.5*state(1)*state(3)];
end
