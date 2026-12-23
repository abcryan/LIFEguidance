function finalTests(smoke, seed, outName)
%FINALTESTS Independent confirmation of the adaptive look-up table (Sec.
%   6.3, Stages 5-6; plan of 2026-12-18, S3).
%   512 new Sobol test points (seed 7; random placement, B0 log-uniform),
%   each with its own landscape, golden refinement and verification. At
%   every point the loss (eq. (116)) of:
%     full      the adaptive table (results/lut/adaptive/tree.mat)
%     direct    interpolation of the node optima instead of the landscape
%     coarse    the coarse tensor table (results/lut/production)
%     noRho, noPsi, thetaOnly, const   tables that ignore inputs (Stage 6)
%     chi_c     the table phase with a constant chi (grid st.chiGrid)
%     geo       the kinematic phase predictor geoPhase, chi from the table
%   H1 (canonical vs random placement) on the first 128 points, H2 (node
%   B0 at fixed rho) on the first 64. The psi0 identity
%   J(psi0 + pi, Dphi) = J(psi0, Dphi) at 24 random table nodes.
%   finalTests(false, seed, outName): another Sobol seed into results/lut/<outName>;
%   with tree_round1.mat present, the round-1 table is scored too (loss.round1);
%   with tree_round4pre.mat, the table before round 4 (loss.pre4).
%   Writes results/lut/<outName>/{final.log, tests.mat, identity.mat}.
if nargin < 1, smoke = false; end
if nargin < 2 || isempty(seed), seed = 7; end
if nargin < 3 || isempty(outName), outName = 'final'; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', outName);
src = fullfile(root, 'results', 'lut', 'adaptive', 'tree.mat');
if smoke, out = [out '_smoke']; src = fullfile(root, 'results', 'lut', 'adaptive_smoke', 'tree.mat'); end
if ~isfolder(out), mkdir(out); end
diary(fullfile(out, 'final.log')); cleanup = onCleanup(@() diary('off'));
p = lifeParameters();
ref = propagateReference(p, p.tf);
st = p7Settings(p);
st.chiGrid = 0:0.02:0.12; st.nTest = 512; st.nH1 = 128; st.nH2 = 64; st.seed = seed; st.nId = 24;
if smoke, st.nTest = 3; st.nH1 = 1; st.nH2 = 1; st.nId = 2; p.par.nWorkers = 3; end
L = load(src, 'T'); T = L.T;
C = load(fullfile(root, 'results', 'lut', 'production', 'tables.mat'), 'T'); Tc = C.T;
f1 = fullfile(fileparts(src), 'tree_round1.mat'); T1 = [];       % round-1 table, if refined since
if isfile(f1), L1 = load(f1, 'T'); T1 = L1.T; end
f4 = fullfile(fileparts(src), 'tree_round4pre.mat'); T4 = [];    % table before round 4 (seed-8 failures)
if isfile(f4), L4 = load(f4, 'T'); T4 = L4.T; end
D = sobolDesign(st.nTest, st.seed, deg2rad(170), [25 100]);
if smoke    % keep the points inside the smoke tree's single cell
    for k = 1:numel(D)
        D(k).Theta = T.L(1, 1) + (D(k).Theta/deg2rad(170))*(T.L(1, 2) - T.L(1, 1));
        D(k).psi0 = T.L(1, 3) + (D(k).psi0/(2*pi))*(T.L(1, 4) - T.L(1, 3));
    end
end
fprintf('== final tests: %d points, tree with %d nodes / %d leaves  %s\n', st.nTest, numel(T.nodes), ...
    size(T.L, 1), char(datetime('now')));
pool = fleetPool(p);
K = parallel.pool.Constant(struct('T', T, 'Tc', Tc, 'T1', T1, 'T4', T4));
t0 = tic;
F = parallel.FevalFuture.empty;
for k = 1:st.nTest
    F(k) = parfeval(pool, @testTask, 1, k, D(k), K, st, p, ref, k <= st.nH1, k <= st.nH2);
end
% psi0 identity at random nodes
rs = RandStream('mt19937ar', 'Seed', 11);
idN = randperm(rs, numel(T.nodes), min(st.nId, numel(T.nodes))); idR = randi(rs, numel(T.rho), 1, st.nId);
G = parallel.FevalFuture.empty;
for m = 1:st.nId
    n = T.nodes(idN(m));
    G(m) = parfeval(pool, @identityTask, 1, n.Theta, n.psi0 + pi, T.rho(idR(m)), n.J(idR(m), :), st, p, ref);
end
tests = cell(1, st.nTest);
for m = 1:st.nTest
    [i, r] = fetchNext(F); tests{i} = r;
    if mod(m, 32) == 0 || m == st.nTest, fprintf('  %d/%d tests after %.1f min\n', m, st.nTest, toc(t0)/60); end
end
ident = fetchOutputs(G, 'UniformOutput', false); ident = [ident{:}];
save(fullfile(out, 'tests.mat'), 'tests', 'D', 'st', '-v7.3');
save(fullfile(out, 'identity.mat'), 'ident');
ok = cellfun(@(r) isempty(r.error), tests);
for r = tests(~ok), fprintf('  test error: %s\n', r{1}.error); end
R = [tests{ok}];
md = {'full', 'pre4', 'round1', 'direct', 'coarse', 'noRho', 'noPsi', 'thetaOnly', 'const', 'geo'};
for j = 1:numel(md)
    l = arrayfun(@(r) r.loss.(md{j}), R);
    fprintf('[loss] %-9s p50 %.2e  p90 %.2e  p99 %.2e  max %.2e  (< eps/2: %.1f %%)\n', md{j}, ...
        prctile(l, 50), prctile(l, 90), prctile(l, 99), max(l), 100*mean(l < st.eps/2));
    if any(isnan(l)), fprintf('         %d NaN (failed queries or evaluations)\n', sum(isnan(l))); end
end
fprintf('[verify] %d/%d test optima pass; identity over %d nodes: max |dJ|/J %.2e (all phases), %.2e (minimum)\n', ...
    sum(arrayfun(@(r) r.ver.pass, R)), numel(R), numel(ident), max([ident.relDiff]), max([ident.minDiff]));
fprintf('== done in %.1f min\n', toc(t0)/60);
end

function r = testTask(k, d, K, st, p, ref, doH1, doH2)
r = struct('k', k, 'error', '', 'modeErrors', {{}});
try
    T = K.Value.T; Tc = K.Value.Tc; opt = st.opt; tt = tic;
    rs = RandStream('mt19937ar', 'Seed', 5000 + k);
    rcA = randomPlacement(d.Theta, d.psi0, d.B0, d.B1, p, ref, rs);
    oA = p7Optimum(rcA, ref, st, p);
    r.J = oA.J; r.dphi = oA.dphi; r.chi = oA.chi; r.minima = oA.minima; r.land = oA.land;
    r.ver = struct('pass', oA.ver.pass, 'exactMin', min(oA.ver.exactMin));
    r.d5 = norm(rcA.delta5); r.tries = rcA.tries;
    d5q = norm(rcA.delta5)/rcA.B0;      % query offset scale (table offset in metres)
    ev = @(dphi, chi) p7EvalAt(oA.prob, rcA.toPhiTau(dphi, p.tf), chi, opt);
    md = {'full', 'direct', 'noRho', 'noPsi', 'thetaOnly', 'const'};
    for j = 1:numel(md)     % each mode on its own (a failure gives NaN, logged)
        try
            q = treeQuery(T, d.Theta, d.psi0, d.rho, md{j}, d5q);
            r.q.(md{j}) = [q.dphi, q.chi];
            r.loss.(md{j}) = ev(q.dphi, q.chi)/oA.J - 1;
        catch e
            r.q.(md{j}) = [NaN, NaN]; r.loss.(md{j}) = NaN;
            r.modeErrors{j} = sprintf('%s: %s', md{j}, e.message);
        end
    end
    r.loss.round1 = NaN;
    if ~isempty(K.Value.T1)
        q1 = treeQuery(K.Value.T1, d.Theta, d.psi0, d.rho, 'full', d5q);
        r.q.round1 = [q1.dphi, q1.chi]; r.loss.round1 = ev(q1.dphi, q1.chi)/oA.J - 1;
    end
    r.loss.pre4 = NaN;
    if isfield(K.Value, 'T4') && ~isempty(K.Value.T4)
        q4 = treeQuery(K.Value.T4, d.Theta, d.psi0, d.rho, 'full', d5q);
        r.q.pre4 = [q4.dphi, q4.chi]; r.loss.pre4 = ev(q4.dphi, q4.chi)/oA.J - 1;
    end
    qc = lutQuery(Tc, 'col', d.Theta, d.psi0, d.rho);
    r.q.coarse = [qc.dphi, qc.chi];
    r.loss.coarse = ev(qc.dphi, qc.chi)/oA.J - 1;
    % kinematic predictor (free double integrators), chi from the table
    qf = r.q.full;
    dg = geoPhase(rcA, p, qf(2));
    r.q.geo = [dg, qf(2)];
    r.loss.geo = ev(dg, qf(2))/oA.J - 1;
    r.chiCurve = arrayfun(@(c) ev(qf(1), c), st.chiGrid)/oA.J - 1;
    r.H1 = []; r.H2 = [];
    if doH1
        rcB = canonicalPlacement(d.Theta, d.psi0, d.B0, d.B1, p, ref);
        oB = p7Optimum(rcB, ref, st, p);
        r.H1 = struct('J', oB.J, 'dphi', oB.dphi, 'chi', oB.chi, 'loss', ev(oB.dphi, oB.chi)/oA.J - 1);
        if doH2
            B0n = min(max(50, 25/d.rho), 100/d.rho);
            rcC = canonicalPlacement(d.Theta, d.psi0, B0n, d.rho*B0n, p, ref);
            oC = p7Optimum(rcC, ref, st, p);
            JB = p7EvalAt(oB.prob, rcB.toPhiTau(oC.dphi, p.tf), oC.chi, opt);
            r.H2 = struct('J', oC.J, 'dphi', oC.dphi, 'chi', oC.chi, 'B0', B0n, 'loss', JB/oB.J - 1);
        end
    end
    r.time = toc(tt);
catch e
    r.error = sprintf('test %d: %s', k, getReport(e, 'basic'));
end
end

function r = identityTask(Theta, psi0, rho, Jnode, st, p, ref)
B0 = min(max(50, 25/rho), 100/rho);
rc = canonicalPlacement(Theta, psi0, B0, rho*B0, p, ref);
sn = st; sn.maxEval = 0;
o = p7Optimum(rc, ref, sn, p);
r = struct('Theta', Theta, 'psi0', psi0, 'rho', rho, 'J', o.land.J, 'Jnode', Jnode, ...
    'relDiff', max(abs(o.land.J - Jnode)./Jnode), 'minDiff', abs(min(o.land.J) - min(Jnode))/min(Jnode));
end
