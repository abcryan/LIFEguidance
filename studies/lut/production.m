function production(smoke)
%PRODUCTION Look-up tables of Problem 7 (Sec. 6.3) and their light
%   Stage 5/6 assessment.
%   Stage 4: coarse tensor table, Theta 12 nodes on [0, 170] deg, psi0 30 deg
%   (12), rho 5 log-spaced nodes on [1/4, 4] (B0 = 50 m where B0 and
%   B1 = rho B0 stay in [25, 100] m); N = 50; the 36-phase landscape per
%   node (10 deg grid in Delta phi), collision-free at every phase and with
%   collisions under the skip rule (p7SweepSkip; 2 passing-side starts, SCP
%   stop at 1e-4); no refinement at the nodes. The best phase of every node
%   is verified (p7Verify: all pairs at all check times, exact minima on
%   the propagated paths, arrival gates).
%   Stage 5: 128 Sobol test points (random placement, random B0) with
%   their own landscape and golden-section refinement; the loss l_int of
%   the collision table (collision problem) and of the collision-free table
%   (collision-free problem, and the collision problem).
%   Stage 6: best constant chi_c, placement residuals (H1: random vs
%   canonical placement), B0 dependence at fixed rho (H2: the first 32 test
%   points at the node B0), corner plot.
%   Writes results/lut/production/{run.log, nodes.mat, tables.mat,
%   tests.mat, summary.json, corner.png, loss.png}; README_lut.md is
%   written by hand from summary.json.
%   production(true): smoke run (2 x 2 x 2 nodes, 6 phases, 3 test points).
if nargin < 1, smoke = false; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'production');
if smoke, out = [out '_smoke']; end
if ~isfolder(out), mkdir(out); end
diary(fullfile(out, 'run.log')); cleanup = onCleanup(@() diary('off'));
tAll = tic;
p = lifeParameters();
ref = propagateReference(p, p.tf);

% Settings
st.N = 50; st.Mc = 5; st.Fmax = 17.12; st.eps = 0.01;
st.opt = struct('dmin', p.collision.dmin, 'margin', p.collision.margin, 'near', 2, 'maxIter', 30, ...
    'maxStarts', 2, 'chiFix', NaN, 'collision', true, 'relTolJ', 1e-4, 'skipBand', 0.01);
grid.Theta = linspace(0, deg2rad(170), 12);
grid.psi0 = (0:11)*pi/6;
grid.rho = 2.^(-2:2);
grid.dphi = -pi + (0:35)*2*pi/36;
st.nTest = 128; st.nH2 = 32; st.seed = 6; st.maxEval = 8;
st.chiGrid = 0:0.02:0.12;
if smoke
    grid.Theta = deg2rad([20 150]); grid.psi0 = [0 pi]; grid.rho = [0.5 2];
    grid.dphi = -pi + (0:5)*2*pi/6; st.nTest = 3; st.nH2 = 1; st.opt.maxIter = 6;
end
b0node = @(rho) min(max(50, 25/rho), 100/rho);
st.grid = grid;
fprintf('== Problem 7 look-up tables  %s\n', char(datetime('now')));
fprintf('N %d, Mc %d, %d x %d x %d nodes, %d phases, %d test points (H2 on %d)\n', st.N, st.Mc, ...
    numel(grid.Theta), numel(grid.psi0), numel(grid.rho), numel(grid.dphi), st.nTest, st.nH2);
pool = fleetPool(p);
wait(parfevalOnAll(pool, @addpath, 0, fullfile(root, 'studies', 'lut')));

%% Stage 4: table nodes
fNodes = fullfile(out, 'nodes.mat');
if isfile(fNodes)
    L = load(fNodes, 'nodes', 'tStage4'); nodes = L.nodes; tStage4 = L.tStage4;
    fprintf('[stage 4] loaded %d nodes from %s\n', numel(nodes), fNodes);
else
    nT = numel(grid.Theta); nPs = numel(grid.psi0); nR = numel(grid.rho);
    t4 = tic; F = parallel.FevalFuture.empty; idx = zeros(0, 3); tBuild = zeros(1, nT);
    for iT = 1:nT
        tB = tic;
        rc1 = canonicalPlacement(grid.Theta(iT), 0, 50, 50, p, ref);
        lm = linearModel(rc1.p, ref, st.N, st.Mc);
        base = p7SocpSetup(lm, rc1, st.Fmax);
        K = parallel.pool.Constant(struct('lm', lm, 'base', base));
        tBuild(iT) = toc(tB);
        for iP = 1:nPs
            for iR = 1:nR
                B0 = b0node(grid.rho(iR));
                rc = canonicalPlacement(grid.Theta(iT), grid.psi0(iP), B0, grid.rho(iR)*B0, p, ref);
                F(end+1) = parfeval(pool, @nodeTask, 1, K, rc, st, p); %#ok<AGROW>
                idx(end+1, :) = [iT, iP, iR]; %#ok<AGROW>
            end
        end
    end
    fprintf('[stage 4] %d linear models built (%.1f s each), %d node tasks submitted\n', nT, mean(tBuild), numel(F));
    nodes = cell(nT, nPs, nR);
    try
        for m = 1:numel(F)
            [i, r] = fetchNext(F);
            nodes{idx(i,1), idx(i,2), idx(i,3)} = r;
            if mod(m, 60) == 0 || m == numel(F)
                fprintf('[stage 4] %d/%d nodes after %.1f min\n', m, numel(F), toc(t4)/60);
            end
        end
    catch e
        cancel(F); fprintf('%s\n', getReport(e)); delete(pool); rethrow(e)
    end
    tStage4 = toc(t4);
    save(fNodes, 'nodes', 'tStage4', 'tBuild', 'st', '-v7.3');
end
nodes = nodes(:)';
err = cellfun(@(r) ~isempty(r.error), nodes);
fprintf('[stage 4] %.1f min wall; %d node errors\n', tStage4/60, sum(err));
for r = nodes(err), fprintf('  node error: %s\n', r{1}.error); end

%% Tables
sz = [numel(grid.Theta), numel(grid.psi0), numel(grid.rho), numel(grid.dphi)];
A = @(f) reshape(cell2mat(cellfun(@(r) r.(f)(:)', nodes, 'UniformOutput', false)'), [sz(1:3), sz(4)]);
Jc = A('J'); Xc = A('chi'); Jf = A('Jfree'); Xf = A('chiFree');
% phases whose SCP failed (every start infeasible or stalled): the node's
% largest finite cost, so they never carry the minimum; offset of the
% collision-free solution there
bad = ~isfinite(Jc); nBad = sum(bad(:));
Jmax = max(Jc.*~bad, [], 4);
Jc(bad) = 0; Jc = Jc + bad.*Jmax;
Xc(bad | isnan(Xc)) = Xf(bad | isnan(Xc));
fprintf('[tables] %d phases with a failed SCP set to the node maximum\n', nBad);
d5 = reshape(cellfun(@(r) r.d5, nodes), sz(1:3));
% chi is undefined where |delta_5| < 1 m (Theta = 0, rho = 1): mean of the
% neighbouring rho nodes (offset tables were tried: the optimal offset in
% metres is not smooth in rho, chi is)
[iT, iP, iR] = ind2sub(sz(1:3), find(d5 < 1));
for m = 1:numel(iT)
    nb = [iR(m) - 1, iR(m) + 1]; nb = nb(nb >= 1 & nb <= sz(3));
    Xc(iT(m), iP(m), iR(m), :) = mean(Xc(iT(m), iP(m), nb, :), 3);
    Xf(iT(m), iP(m), iR(m), :) = mean(Xf(iT(m), iP(m), nb, :), 3);
end
fprintf('[tables] %d degenerate nodes (|delta_5| < 1 m): chi from the neighbouring rho nodes\n', numel(iT));
T = lutBuild(grid, Jc, Xc, Jf, Xf);
save(fullfile(out, 'tables.mat'), 'T', 'grid', 'Jc', 'Xc', 'Jf', 'Xf', 'd5', 'st');

%% Stage 5/6: test points
D = sobolDesign(st.nTest, st.seed, deg2rad(170), [25 100]);
fTests = fullfile(out, 'tests.mat');
t5 = tic;
KT = parallel.pool.Constant(T);
F = parallel.FevalFuture.empty;
for k = 1:st.nTest
    F(k) = parfeval(pool, @testTask, 1, k, D(k), KT, st, p, ref, k <= st.nH2, b0node(D(k).rho));
end
tests = cell(1, st.nTest);
try
    for m = 1:st.nTest
        [i, r] = fetchNext(F);
        tests{i} = r;
        if mod(m, 16) == 0 || m == st.nTest
            fprintf('[stage 5] %d/%d test points after %.1f min\n', m, st.nTest, toc(t5)/60);
        end
    end
catch e
    cancel(F); fprintf('%s\n', getReport(e)); delete(pool); rethrow(e)
end
tStage5 = toc(t5);
save(fTests, 'tests', 'D', 'tStage5', '-v7.3');

%% Assessment
S = assess(nodes, tests, D, st, grid, out);
S.time = struct('stage4Min', tStage4/60, 'stage5Min', tStage5/60, 'totalMin', toc(tAll)/60);
S.settings = struct('N', st.N, 'Mc', st.Mc, 'Fmax', st.Fmax, 'eps', st.eps, 'opt', st.opt, ...
    'ThetaDeg', rad2deg(grid.Theta), 'psi0Deg', rad2deg(grid.psi0), 'rho', grid.rho, ...
    'B0node', arrayfun(b0node, grid.rho), 'dphiDeg', rad2deg(grid.dphi), 'nTest', st.nTest, ...
    'nH2', st.nH2, 'sobolSeed', st.seed, 'maxEval', st.maxEval, 'chiGrid', st.chiGrid);
fid = fopen(fullfile(out, 'summary.json'), 'w');
fprintf(fid, '%s', jsonencode(S, 'PrettyPrint', true, 'ConvertInfAndNaN', true)); fclose(fid);
fprintf('\n== done in %.1f min\n', toc(tAll)/60);
end

%% ---------------------------------------------------------------- tasks
function r = nodeTask(K, rc, st, p)
r = struct('error', '');
try
    prob = p7SocpSetup(K.Value.lm, rc, st.Fmax, K.Value.base);
    phis = rc.toPhiTau(st.grid.dphi, p.tf);
    sw = p7SweepSkip(prob, phis, st.opt);
    r = landscape(sw);
    r.error = '';
    r.Theta = rc.Theta; r.psi0 = rc.psi0; r.rho = rc.rho; r.d5 = norm(rc.delta5);
    r.dphiBest = rc.toDphi(phis(sw.kBest), p.tf); r.chiBest = sw.chi(sw.kBest);
    r.ver = verifySummary(p7Verify(prob, rc, sw.best, p, st.opt.dmin, st.opt.margin));
    r.vrel = maxRelSpeed(sw.best.R, prob);
    r.mcRuleOk = r.vrel*p.tf/(2*st.N*st.Mc) <= 3;
catch e
    r.error = sprintf('Theta %.1f psi0 %.1f rho %.2f: %s', rad2deg(rc.Theta), rad2deg(rc.psi0), ...
        rc.rho, e.message);
end
end

function r = landscape(sw)
r = struct('J', sw.J, 'chi', sw.chi, 'Jfree', sw.Jfree, 'chiFree', sw.chiFree, 'cross', sw.cross, ...
    'ncFree', sw.ncFree, 'solved', sw.solved, 'skipped', sw.skipped, 'nc', sw.nc, ...
    'tFree', sum(sw.tFree), 'tScp', sum(sw.tScp), 'time', sw.time, 'kBest', sw.kBest, ...
    'nFallback', sum(cellfun(@(s) sum([s.nFallback]), sw.starts(sw.solved))));
end

function v = verifySummary(v)
v = struct('pass', v.pass, 'passSampled', v.passSampled, 'passExact', v.passExact, ...
    'passGates', v.passGates, 'sampledMin', min(v.sampledMin), 'exactMin', min(v.exactMin), ...
    'er', max(v.er), 'ev', max(v.ev), 'dJ', v.dJ, 'time', v.time);
end

function r = testTask(k, d, KT, st, p, ref, doH2, B0n)
r = struct('k', k, 'error', '');
try
    T = KT.Value; opt = st.opt; tt = tic;
    rs = RandStream('mt19937ar', 'Seed', 1000 + k);
    rcA = randomPlacement(d.Theta, d.psi0, d.B0, d.B1, p, ref, rs);
    rcB = canonicalPlacement(d.Theta, d.psi0, d.B0, d.B1, p, ref);
    probA = p7SocpSetup(linearModel(rcA.p, ref, st.N, st.Mc), rcA, st.Fmax);
    lmB = linearModel(rcB.p, ref, st.N, st.Mc);
    probB = p7SocpSetup(lmB, rcB, st.Fmax);
    % (a) random placement: landscape, refinement, verification
    swA = p7SweepSkip(probA, rcA.toPhiTau(st.grid.dphi, p.tf), opt);
    gA = p7Golden(probA, swA, opt, false, st.maxEval);
    gAf = p7Golden(probA, swA, opt, true, st.maxEval);
    r.A = struct('J', gA.J, 'dphi', rcA.toDphi(gA.phi, p.tf), 'chi', gA.chi, 'Jfree', gAf.J, ...
        'dphiFree', rcA.toDphi(gAf.phi, p.tf), 'chiFree', gAf.chi, 'land', landscape(swA), ...
        'goldenTime', gA.time, 'Jgrid', gA.Jgrid, 'tries', rcA.tries);
    r.A.ver = verifySummary(p7Verify(probA, rcA, gA.s, p, opt.dmin, opt.margin));
    % (b) canonical placement, same B0: H1
    swB = p7SweepSkip(probB, rcB.toPhiTau(st.grid.dphi, p.tf), opt);
    gB = p7Golden(probB, swB, opt, false, st.maxEval);
    r.B = struct('J', gB.J, 'dphi', rcB.toDphi(gB.phi, p.tf), 'chi', gB.chi);
    r.H1loss = evalAt(probA, rcA.toPhiTau(r.B.dphi, p.tf), r.B.chi, opt)/gA.J - 1;
    % (c) canonical placement at the node B0: H2
    r.C = []; r.H2loss = NaN; r.kScale = d.B0/B0n;
    if doH2
        rcC = canonicalPlacement(d.Theta, d.psi0, B0n, d.rho*B0n, p, ref);
        probC = p7SocpSetup(lmB, rcC, st.Fmax, probB);
        swC = p7SweepSkip(probC, rcC.toPhiTau(st.grid.dphi, p.tf), opt);
        gC = p7Golden(probC, swC, opt, false, st.maxEval);
        r.C = struct('J', gC.J, 'dphi', rcC.toDphi(gC.phi, p.tf), 'chi', gC.chi, 'B0', B0n);
        r.H2loss = evalAt(probB, rcB.toPhiTau(r.C.dphi, p.tf), r.C.chi, opt)/gB.J - 1;
    end
    % table queries on (a)
    qc = lutQuery(T, 'col', d.Theta, d.psi0, d.rho);
    qf = lutQuery(T, 'free', d.Theta, d.psi0, d.rho);
    phc = rcA.toPhiTau(qc.dphi, p.tf); phf = rcA.toPhiTau(qf.dphi, p.tf);
    r.q = struct('dphiCol', qc.dphi, 'chiCol', qc.chi, 'dphiFree', qf.dphi, 'chiFree', qf.chi);
    r.lintCol = evalAt(probA, phc, qc.chi, opt)/gA.J - 1;
    r.lFreeOnCol = evalAt(probA, phf, qf.chi, opt)/gA.J - 1;
    sF = p7SocpSolve(probA, phf, qf.chi);
    r.lintFree = sF.J/gAf.J - 1;
    % constant chi: the collision problem at the table phase, the
    % collision-free problem at the free table phase
    r.chiCurveCol = arrayfun(@(c) evalAt(probA, phc, c, opt), st.chiGrid)/gA.J - 1;
    r.chiCurveFree = arrayfun(@(c) p7SocpSolve(probA, phf, c).J, st.chiGrid)/gAf.J - 1;
    r.time = toc(tt);
catch e
    r.error = sprintf('test %d: %s', k, getReport(e, 'basic'));
end
end

function J = evalAt(prob, phi, chi, opt)
% Problem 7 with phi and chi prescribed (collision SCP if a pair crosses)
s = p7SocpSolve(prob, phi, chi);
J = s.J;
if s.flag > 0
    o = opt; o.chiFix = chi;
    sc = p7Scp(prob, phi, s, o);
    if sc.nc > 0, J = sc.J; end
end
end

function v = maxRelSpeed(R, prob)
nK = prob.nK; t = prob.tChk; v = 0;
pairs = nchoosek(1:prob.nS, 2);
for q = 1:size(pairs, 1)
    d = reshape(R(:, pairs(q,1)) - R(:, pairs(q,2)), 3, nK);
    v = max(v, max(vecnorm(diff(d, 1, 2))./diff(t)));
end
end

%% ---------------------------------------------------------------- assessment
function S = assess(nodes, tests, D, st, grid, out)
ok = cellfun(@(r) isempty(r.error), tests);
for r = tests(~ok), fprintf('  test error: %s\n', r{1}.error); end
R = [tests{ok}]; Dk = D(ok);
eps = st.eps;
stat = @(x) struct('p50', prctile(x, 50), 'p90', prctile(x, 90), 'p99', prctile(x, 99), ...
    'max', max(x), 'mean', mean(x), 'min', min(x), 'fracBelowHalfEps', mean(x < eps/2), 'n', numel(x));
% nodes
nOk = cellfun(@(r) isempty(r.error), nodes); Nn = [nodes{nOk}];
vn = [Nn.ver];
S.nodes = struct('n', numel(nodes), 'errors', sum(~nOk), 'verifyPass', sum([vn.pass]), ...
    'verifyFailSampled', sum(~[vn.passSampled]), 'verifyFailExact', sum(~[vn.passExact]), ...
    'verifyFailGates', sum(~[vn.passGates]), 'minExactSep', min([vn.exactMin]), ...
    'maxEr', max([vn.er]), 'maxEv', max([vn.ev]), 'maxGateCorrectionDJ', max(abs([vn.dJ])), ...
    'mcRuleOk', sum([Nn.mcRuleOk]), 'failedScpPhases', sum(arrayfun(@(r) sum(r.solved & ~isfinite(r.J)), Nn)), ...
    'activePhases', mean(arrayfun(@(r) sum(r.cross), Nn)), ...
    'scpPhases', mean(arrayfun(@(r) sum(r.solved), Nn)), ...
    'skippedPhases', mean(arrayfun(@(r) sum(r.skipped), Nn)), ...
    'workerSecPerNode', mean([Nn.time]), 'fallbacks', sum([Nn.nFallback]), ...
    'bestIsCollisionConstrained', mean(arrayfun(@(r) r.cross(r.kBest), Nn)));
fprintf('\n[nodes] %d (%d errors); verification pass %d (sampled fail %d, exact fail %d, gates fail %d); min exact separation %.3f m\n', ...
    S.nodes.n, S.nodes.errors, S.nodes.verifyPass, S.nodes.verifyFailSampled, S.nodes.verifyFailExact, ...
    S.nodes.verifyFailGates, S.nodes.minExactSep);
fprintf('[nodes] per node: %.1f crossing phases, %.1f SCPs, %.1f skipped; %.1f worker s; best phase collision-constrained in %.0f %%\n', ...
    S.nodes.activePhases, S.nodes.scpPhases, S.nodes.skippedPhases, S.nodes.workerSecPerNode, ...
    100*S.nodes.bestIsCollisionConstrained);
% losses
S.lint.col = stat([R.lintCol]); S.lint.free = stat([R.lintFree]); S.lint.freeOnCol = stat([R.lFreeOnCol]);
S.lint.pass = S.lint.col.p99 < eps/2;
fprintf('[l_int] collision table:      p50 %.2e p90 %.2e p99 %.2e max %.2e (eps/2 = %.1e) -> %s\n', ...
    S.lint.col.p50, S.lint.col.p90, S.lint.col.p99, S.lint.col.max, eps/2, pf(S.lint.pass));
fprintf('[l_int] collision-free table: p50 %.2e p90 %.2e p99 %.2e max %.2e -> %s\n', ...
    S.lint.free.p50, S.lint.free.p90, S.lint.free.p99, S.lint.free.max, pf(S.lint.free.p99 < eps/2));
fprintf('[l_int] free table on the collision problem: p50 %.2e p90 %.2e p99 %.2e max %.2e\n', ...
    S.lint.freeOnCol.p50, S.lint.freeOnCol.p90, S.lint.freeOnCol.p99, S.lint.freeOnCol.max);
% test verification
va = arrayfun(@(r) r.A.ver, R);
S.tests = struct('n', numel(D), 'errors', sum(~ok), 'verifyPass', sum([va.pass]), ...
    'minExactSep', min([va.exactMin]), 'workerSecPerTest', mean([R.time]));
fprintf('[tests] %d (%d errors); verification pass %d; min exact separation %.3f m; %.0f worker s each\n', ...
    S.tests.n, S.tests.errors, S.tests.verifyPass, S.tests.minExactSep, S.tests.workerSecPerTest);
% constant chi
cg = st.chiGrid; cf = linspace(cg(1), cg(end), 241);
Lc = cell2mat(arrayfun(@(r) interp1(cg, r.chiCurveCol, cf), R(:), 'UniformOutput', false));
Lf = cell2mat(arrayfun(@(r) interp1(cg, r.chiCurveFree, cf), R(:), 'UniformOutput', false));
[~, ic] = min(mean(Lc, 1)); [~, iff] = min(mean(Lf, 1));
S.chiConst = struct('col', cf(ic), 'colLoss', stat(Lc(:, ic)'), 'free', cf(iff), 'freeLoss', stat(Lf(:, iff)'), ...
    'note', 'loss at the table phase with chi = chi_c, piecewise linear in chi between the grid values');
fprintf('[chi_c] collision: chi_c %.4f, loss mean %.2e p99 %.2e max %.2e; collision-free: chi_c %.4f, loss mean %.2e max %.2e\n', ...
    cf(ic), S.chiConst.colLoss.mean, S.chiConst.colLoss.p99, S.chiConst.colLoss.max, cf(iff), ...
    S.chiConst.freeLoss.mean, S.chiConst.freeLoss.max);
% H1, H2
A = [R.A]; B = [R.B];
wr = @(a) mod(a + pi, 2*pi) - pi;
S.H1 = struct('dphiDeg', stat(abs(rad2deg(wr([A.dphi] - [B.dphi])))), 'dchi', stat(abs([A.chi] - [B.chi])), ...
    'Jratio', stat([A.J]./[B.J] - 1), 'loss', stat([R.H1loss]));
fprintf('[H1] random vs canonical placement: |dDphi| p50 %.2f max %.2f deg; |dchi| max %.4f; J ratio - 1 in [%.3f, %.3f]; loss p50 %.2e max %.2e\n', ...
    S.H1.dphiDeg.p50, S.H1.dphiDeg.max, S.H1.dchi.max, S.H1.Jratio.min, S.H1.Jratio.max, S.H1.loss.p50, S.H1.loss.max);
h2 = arrayfun(@(r) ~isempty(r.C), R);
if any(h2)
    R2 = R(h2); B2 = [R2.B]; C2 = [R2.C]; k = [R2.kScale];
    S.H2 = struct('k', k, 'dphiDeg', stat(abs(rad2deg(wr([B2.dphi] - [C2.dphi])))), ...
        'dchi', stat(abs([B2.chi] - [C2.chi])), 'JoverKJ', stat([B2.J]./(k.*[C2.J]) - 1), ...
        'loss', stat([R2.H2loss]));
    fprintf('[H2] B0 at fixed rho (k = B0/B0node in [%.2f, %.2f]): |dDphi| max %.2f deg; |dchi| max %.4f; J/(k J_node) - 1 in [%.3f, %.3f]; loss max %.2e\n', ...
        min(k), max(k), S.H2.dphiDeg.max, S.H2.dchi.max, S.H2.JoverKJ.min, S.H2.JoverKJ.max, S.H2.loss.max);
end
% figures
corner(Dk, [R.lintCol], fullfile(out, 'corner.png'));
lossFigure(R, eps, fullfile(out, 'loss.png'));
S.perTest = arrayfun(@(r, d) struct('Theta', rad2deg(d.Theta), 'psi0', rad2deg(d.psi0), 'rho', d.rho, ...
    'B0', d.B0, 'J', r.A.J, 'dphi', rad2deg(r.A.dphi), 'chi', r.A.chi, 'lintCol', r.lintCol, ...
    'lintFree', r.lintFree, 'lFreeOnCol', r.lFreeOnCol, 'H1loss', r.H1loss, 'H2loss', r.H2loss), ...
    R, Dk, 'UniformOutput', false);
S.perTest = [S.perTest{:}];
end

function s = pf(b)
if b, s = 'PASS'; else, s = 'FAIL'; end
end

function corner(D, L, file)
% Corner plot of the test points over the inputs, coloured by l_int
X = [rad2deg([D.Theta]); rad2deg([D.psi0]); log2([D.rho]); [D.B0]]';
nm = {'\Theta [deg]', '\psi_0 [deg]', 'log_2 \rho', 'B_0 [m]'};
f = figure('Visible', 'off', 'Position', [0 0 1000 950]);
tl = tiledlayout(4, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
c = log10(max(L, 1e-6));
for i = 1:4
    for j = 1:4
        ax = nexttile(tl, (i - 1)*4 + j);
        if j > i, axis(ax, 'off'); continue, end
        if i == j
            scatter(ax, X(:,i), 100*L, 14, c, 'filled'); ylabel(ax, 'l_{int} [%]');
        else
            scatter(ax, X(:,j), X(:,i), 14, c, 'filled');
        end
        if i == 4, xlabel(ax, nm{j}); end
        if j == 1 && i ~= 1, ylabel(ax, nm{i}); end
        grid(ax, 'on'); colormap(ax, parula);
        clim(ax, [-6 max(-1, max(c))]);
    end
end
cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'log_{10} l_{int} (collision table)';
title(tl, 'Test points: loss of the collision table');
exportgraphics(f, file, 'Resolution', 150); close(f);
end

function lossFigure(R, eps, file)
f = figure('Visible', 'off', 'Position', [0 0 900 450]);
x = {[R.lintCol], [R.lintFree], [R.lFreeOnCol]};
nm = {'collision table, collision problem', 'free table, free problem', 'free table, collision problem'};
hold on
for i = 1:3
    v = sort(100*x{i}); plot(v, (1:numel(v))/numel(v), 'LineWidth', 1.5, 'DisplayName', nm{i});
end
xline(100*eps/2, '--', '\epsilon/2', 'HandleVisibility', 'off');
set(gca, 'XScale', 'log'); xlabel('loss [%]'); ylabel('fraction of test points'); grid on
legend('Location', 'southeast'); title('l_{int} on the test points (ECDF)');
exportgraphics(f, file, 'Resolution', 150); close(f);
end
