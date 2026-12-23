function slices(smoke)
%SLICES Phase landscapes along three slices of the reduced parameter space
%   (Sec. 6.3, Stage 2; plan of 2026-12-18), rho = 1 (B0 = B1 = 50 m),
%   72 grid phases (5 deg) with golden refinement:
%     'theta75'  Theta 0 ... 170 deg (2.5 deg), psi0 = 75 deg (the switch)
%     'theta150' Theta 0 ... 170 deg (2.5 deg), psi0 = 150 deg (neutral)
%     'psi140'   psi0 0 ... 175 deg (5 deg), Theta = 140 deg
%   Per point: the landscape (J, chi per phase, collision-free values), its
%   local minima, the refined optimum, and the 36-phase check: the parabola
%   optimum of every second phase (the 10 deg table grid) evaluated
%   exactly, and its loss against the refined optimum.
%   Writes results/lut/slices/{slices.log, slices.mat}.
if nargin < 1, smoke = false; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'slices');
if smoke, out = [out '_smoke']; end
if ~isfolder(out), mkdir(out); end
diary(fullfile(out, 'slices.log')); cleanup = onCleanup(@() diary('off'));
p = lifeParameters();
ref = propagateReference(p, p.tf);
st = p7Settings(p);
st.grid.dphi = -pi + (0:71)*2*pi/72;
th = deg2rad(0:2.5:170); ps = deg2rad(0:5:175);
if smoke, th = deg2rad([10 150]); ps = deg2rad(90); p.par.nWorkers = 3; end
S = struct('name', {'theta75', 'theta150', 'psi140'}, ...
    'Theta', {th, th, deg2rad(140)*ones(size(ps))}, ...
    'psi0', {deg2rad(75)*ones(size(th)), deg2rad(150)*ones(size(th)), ps});
jobs = {};
for a = 1:numel(S)
    for k = 1:numel(S(a).Theta), jobs{end + 1} = [a, k, S(a).Theta(k), S(a).psi0(k)]; end %#ok<AGROW>
end
fprintf('== slices: %d landscapes x %d phases  %s\n', numel(jobs), numel(st.grid.dphi), char(datetime('now')));
pool = fleetPool(p);
t0 = tic;
F = parallel.FevalFuture.empty;
for m = 1:numel(jobs), F(m) = parfeval(pool, @task, 1, jobs{m}(3), jobs{m}(4), st, p, ref); end
R = cell(1, numel(jobs));
for m = 1:numel(jobs)
    [i, r] = fetchNext(F); R{i} = r;
    if mod(m, 20) == 0, fprintf('  %d/%d after %.1f min\n', m, numel(jobs), toc(t0)/60); end
end
for a = 1:numel(S)
    sel = cellfun(@(j) j(1) == a, jobs);
    S(a).res = [R{sel}];
    ok = arrayfun(@(r) isempty(r.error), S(a).res);
    for r = S(a).res(~ok), fprintf('  error %s: %s\n', S(a).name, r.error); end
    l36 = [S(a).res(ok).loss36];
    fprintf('[%s] %d points, 36-phase parabola loss: max %.3f %%, mean %.3f %%; verified %d/%d\n', ...
        S(a).name, numel(ok), 100*max(l36), 100*mean(l36), sum([S(a).res(ok).ver]), sum(ok));
end
save(fullfile(out, 'slices.mat'), 'S', 'st');
fprintf('== done in %.1f min\n', toc(t0)/60);
end

function r = task(Theta, psi0, st, p, ref)
r = struct('Theta', Theta, 'psi0', psi0, 'error', '');
try
    t = tic;
    rc = canonicalPlacement(Theta, psi0, 50, 50, p, ref);
    o = p7Optimum(rc, ref, st, p);
    r.land = o.land; r.minima = o.minima;
    r.J = o.J; r.dphi = o.dphi; r.chi = o.chi; r.ver = o.ver.pass;
    % the 10 deg table grid: every second phase
    k = 1:2:numel(st.grid.dphi);
    q = treeMin(st.grid.dphi(k), o.land.J(k), o.land.chi(k));
    r.J36 = p7EvalAt(o.prob, rc.toPhiTau(q.dphi, p.tf), q.chi, st.opt);
    r.dphi36 = q.dphi; r.loss36 = r.J36/o.J - 1;
    r.time = toc(t);
catch e
    r.error = e.message;
end
end
