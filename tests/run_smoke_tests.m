function run_smoke_tests()
%RUN_SMOKE_TESTS Fast shape, finiteness, and helper checks.

testRoot = fileparts(mfilename('fullpath'));
projectRoot = fileparts(testRoot);
addpath(fullfile(projectRoot,'src'),fullfile(projectRoot,'validation'));

quick = struct( ...
    'Nx',6, ...
    'Ny',6, ...
    'minimumIterations',0, ...
    'maximumIterations',3, ...
    'minimumPressureSweeps',0, ...
    'maximumPressureSweeps',4, ...
    'pressureCheckInterval',1, ...
    'verbose',false);

ghost = solve_driven_cavity('ghost-cell',quick);
source = solve_driven_cavity('source-term',quick);
assert(all(isfinite(ghost.u(:))) && all(isfinite(ghost.v(:))));
assert(all(isfinite(source.u(:))) && all(isfinite(source.v(:))));

openQuick = quick;
openQuick.Nx = 10;
channel = solve_open_flow('channel',openQuick);
flatPlate = solve_open_flow('flat-plate',openQuick);
assert(all(isfinite(channel.u(:))) && all(isfinite(channel.p(:))));
assert(all(isfinite(flatPlate.u(:))) && all(isfinite(flatPlate.p(:))));

periodic = solve_periodic_channel(quick);
assert(all(isfinite(periodic.u(:))) && isfinite(periodic.relativeL2Error));

eta = [0 1 5 10];
profile = blasius_profile(eta);
assert(abs(profile(1)) < 1e-12);
assert(profile(end) > 0.99 && all(diff(profile) >= 0));

fprintf('All smoke tests passed.\n');
end
