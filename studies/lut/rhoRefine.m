function rhoRefine(smoke)
%RHOREFINE Extra rho rows at small slews (2026-12-19). After the
%   offset-in-metres fix and round 3, all remaining certification failures
%   (max 0.96 %) lie at Theta < 12 deg and rho = 2^(+-0.25), midway between
%   the rho nodes 1 and 2^(+-0.5). Splitting in (Theta, psi0) did not reduce
%   them: the error is in the rho direction, where the optimal offset
%   changes fastest near rho = 1 (delta_5 ~ |rho - 1| at small Theta).
%   This adds the rows rho = 2^(+-0.25) to every node with Theta <= the
%   coarse grid line 15.45 deg (cells never straddle it; treeLandscape uses
%   the rows where all four corners have them) and certifies every cell in
%   that band at the four new rho midpoints 2^(+-0.125), 2^(+-0.375)
%   (8 tests per cell at its quarter points; exact optimum with golden
%   refinement, loss of the table there). The tests are appended to T.tests;
%   requery.m then gives the per-cell maxima over all stored points.
%   rhoRefine(true): smoke run (2 nodes, 2 tests, serial, no save).
if nargin < 1, smoke = false; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'adaptive');
fT = fullfile(out, 'tree.mat');
L = load(fT, 'T'); T = L.T;
p = lifeParameters(); ref = propagateReference(p, p.tf); st = p7Settings(p);
rhoX = 2.^[-0.25 0.25];
rhoT = 2.^[-0.375 -0.125 0.125 0.375];
QP = [0.25 0.25 1; 0.25 0.25 3; 0.75 0.25 2; 0.75 0.25 4; ...   % [u v rhoT index]
      0.25 0.75 4; 0.25 0.75 2; 0.75 0.75 3; 0.75 0.75 1];
cut = deg2rad(170)*1/11 + 1e-9;                       % coarse Theta grid line (170/11 deg)
thN = [T.nodes.Theta];
assert(any(abs(thN - deg2rad(170)/11) < 1e-9), 'cut is not a node line');
iN = find(thN <= cut);
iL = find(T.L(:, 2) <= cut);
if smoke, iN = iN(1:2); iL = iL(1); QP = QP(1:2, :); end
fprintf('== rhoRefine: %d nodes x 2 rho rows, %d cells x %d tests  %s\n', numel(iN), numel(iL), ...
    size(QP, 1), char(datetime('now')));
if ~smoke
    copyfile(fT, fullfile(out, 'tree_round3.mat'));
    pool = fleetPool(p);
    wait(parfevalOnAll(pool, @addpath, 0, fullfile(root, 'studies', 'lut')));
end
%% node rows
jobs = {};
for i = iN, for r = rhoX, jobs{end + 1} = {T.nodes(i).Theta, T.nodes(i).psi0, r}; end, end %#ok<AGROW>
R = run(@nodeTask, jobs, st, p, ref, smoke);
nFail = 0;
for m = 1:numel(iN)
    i = iN(m); rr = R(2*m - 1:2*m);
    if any(~cellfun(@(r) isempty(r.error), rr)) || any(cellfun(@(r) ~r.ver, rr))
        nFail = nFail + 1;
        for r = rr, if ~isempty(r{1}.error), fprintf('  node error: %s\n', r{1}.error); end, end
        T.nodes(i).rhoX = []; T.nodes(i).Jx = []; T.nodes(i).chix = []; T.nodes(i).d5x = [];
        continue
    end
    Jx = [rr{1}.J; rr{2}.J]; cx = [rr{1}.chi; rr{2}.chi]; cf = [rr{1}.chiFree; rr{2}.chiFree];
    for j = 1:2
        bad = ~isfinite(Jx(j, :));
        Jx(j, bad) = max(Jx(j, ~bad)); nc = isnan(cx(j, :)); cx(j, nc) = cf(j, nc);
    end
    T.nodes(i).rhoX = rhoX; T.nodes(i).Jx = Jx; T.nodes(i).chix = cx;
    T.nodes(i).d5x = [rr{1}.d5, rr{2}.d5];
end
for i = setdiff(1:numel(T.nodes), iN)
    T.nodes(i).rhoX = []; T.nodes(i).Jx = []; T.nodes(i).chix = []; T.nodes(i).d5x = [];
end
fprintf('[rhoRefine] node rows: %d/%d nodes complete\n', numel(iN) - nFail, numel(iN));
%% certification at the new rho midpoints
Tq = rmfield(T, 'tests');
if smoke, K = Tq; else, K = parallel.pool.Constant(Tq); end
jobs = {};
for k = iL(:)'
    c = T.L(k, :);
    for m = 1:size(QP, 1)
        jobs{end + 1} = {k, c(1) + QP(m, 1)*(c(2) - c(1)), c(3) + QP(m, 2)*(c(4) - c(3)), rhoT(QP(m, 3)), K}; %#ok<AGROW>
    end
end
R = run(@testTask, jobs, st, p, ref, smoke);
R = [R{:}];
ok = cellfun(@isempty, {R.error});
for r = R(~ok), fprintf('  test error: %s\n', r.error); end
l = [R(ok).loss];
fprintf('[rhoRefine] %d tests: %d ok, %d verified; loss p50 %.2e p99 %.2e max %.2e; > eps/2: %d\n', ...
    numel(R), sum(ok), sum([R(ok).ver]), prctile(l, 50), prctile(l, 99), max(l), sum(l > st.eps/2));
if smoke, return, end
for r = R(ok)
    T.tests(end + 1) = struct('leaf', r.leaf, 'level', -1, 'Theta', r.Theta, 'psi0', r.psi0, ...
        'rho', r.rho, 'loss', r.loss, 'J', r.J, 'Jq', r.Jq, 'dphi', r.dphi, 'chi', r.chi, ...
        'dphiQ', r.dphiQ, 'chiQ', r.chiQ, 'ver', r.ver, 'time', r.time);
end
T.rhoX = rhoX; T.rhoXcut = cut;
save(fT, 'T', '-v7.3');
fprintf('== rhoRefine done %s\n', char(datetime('now')));
end

function R = run(fun, jobs, st, p, ref, serial)
R = cell(1, numel(jobs));
if serial
    for m = 1:numel(jobs), R{m} = fun(jobs{m}{:}, st, p, ref); end
    return
end
F = parallel.FevalFuture.empty; pool = gcp();
for m = 1:numel(jobs), F(m) = parfeval(pool, fun, 1, jobs{m}{:}, st, p, ref); end
t0 = tic;
for m = 1:numel(jobs)
    [i, r] = fetchNext(F); R{i} = r;
    if mod(m, 200) == 0 || m == numel(jobs), fprintf('  %d/%d after %.1f min\n', m, numel(jobs), toc(t0)/60); end
end
end

function r = nodeTask(th, ps, rho, st, p, ref)
r = struct('error', '', 'J', [], 'chi', [], 'chiFree', [], 'd5', NaN, 'ver', false);
try
    B0 = lutB0Node(rho);
    rc = canonicalPlacement(th, ps, B0, rho*B0, p, ref);
    lm = p7LinearCached(th, rc, ref, st);
    sn = st; sn.maxEval = 0;
    o = p7Optimum(rc, ref, sn, p, lm);
    r.J = o.land.J; r.chi = o.land.chi; r.chiFree = o.land.chiFree; r.d5 = norm(rc.delta5);
    r.ver = o.ver.pass;
catch e
    r.error = sprintf('(%.2f, %.2f, %.3f): %s', rad2deg(th), rad2deg(ps), rho, e.message);
end
end

function r = testTask(k, th, ps, rho, K, st, p, ref)
r = struct('leaf', k, 'Theta', th, 'psi0', ps, 'rho', rho, 'error', '', 'loss', NaN, 'J', NaN, ...
    'Jq', NaN, 'dphi', NaN, 'chi', NaN, 'dphiQ', NaN, 'chiQ', NaN, 'ver', false, 'time', NaN);
try
    t = tic;
    if isa(K, 'parallel.pool.Constant'), T = K.Value; else, T = K; end
    B0 = lutB0Node(rho);
    rc = canonicalPlacement(th, ps, B0, rho*B0, p, ref);
    lm = p7LinearCached(th, rc, ref, st);
    o = p7Optimum(rc, ref, st, p, lm);
    q = treeQuery(T, th, ps, rho, 'full', norm(rc.delta5)/B0);
    r.Jq = p7EvalAt(o.prob, rc.toPhiTau(q.dphi, p.tf), q.chi, st.opt);
    r.J = o.J; r.dphi = o.dphi; r.chi = o.chi; r.dphiQ = q.dphi; r.chiQ = q.chi;
    r.loss = r.Jq/o.J - 1; r.ver = o.ver.pass; r.time = toc(t);
catch e
    r.error = sprintf('(%.2f, %.2f, %.3f): %s', rad2deg(th), rad2deg(ps), rho, e.message);
end
end
