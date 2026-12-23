function adaptive(smoke, mode)
%ADAPTIVE Certified adaptive look-up table of Problem 7 (Sec. 6.3, Stages
%   4-5, plan of 2026-12-18): a quadtree over (Theta, psi0 mod pi) whose
%   nodes carry the full 36-phase landscape (J and chi per phase) at the 9
%   rho nodes 2^(-2:0.5:2), seeded with the coarse nodes of
%   results/lut/production (5 rho; the 4 rho midpoints are solved first;
%   psi0 0 ... 150 deg, the identity J(psi0 + pi, Dphi) = J(psi0, Dphi)
%   gives the rest). CHOICE: 9 rho nodes (factor sqrt 2), since the optimum
%   jumps by ~25 deg between rho = 1 and 2 at large Theta (smoke run).
%   Certification of a leaf cell: the exact optimum (landscape + golden
%   refinement) at its centre (Theta_c, psi0_c) at the 8 rho midpoints
%   2^(-1.75:0.5:1.75) (interpolation in all three inputs, where its
%   error peaks), and the loss l_int of the table there (eq. (116)).
%   The cell is certified if all 8 losses are below eps/2. Otherwise it
%   is split 2 x 2: the centre and the edge midpoints are new nodes, and
%   the four children are certified in the next level. Floor: level 2 (Theta 3.86 deg,
%   psi0 7.5 deg; level 3 would add ~10 h); cells failing there are reported as unresolved. CHOICE:
%   wall-time budget of 9 h from the first start (T.tStart, kept across
%   resumes): after it no cell is split (failing cells are unresolved).
%   Checkpoint after every level (results/lut/adaptive/tree.mat).
%   adaptive(true): smoke run (one cell at Theta 46-62 deg, threshold 1e-6
%   to force the split, level 1, 3 workers).
%   adaptive(false, 'recheck'): round 2 (2026-12-18, after the independent
%   test set of round 1 gave p99 l_int = 0.67 %, failures inside cells that
%   passed at their centre): every leaf is re-certified at its 4 quarter
%   points (2 of the 8 rho midpoints each, all 8 per cell), failing cells
%   split down to level 3, children certified the same way. The round-1
%   tree is kept as tree_round1.mat.
%   adaptive(false, 'split4'): round 4 (2026-12-19). The independent test
%   set of seed 8 (512 points) gave p99 l_int = 0.59 %; all 7 failing
%   points lie in cells whose corner nodes disagree: optimal phase spread
%   > 30 deg at some rho node (a jump or fast rotation of Delta phi inside
%   the cell, Theta > 100 deg) or offset spread > 0.03 in chi units
%   (chi |delta_5|/B0 over the corners divided by the mean |delta_5|/B0;
%   small Theta, rho 0.6 ... 1). Every such leaf above level 3 is split
%   once (splitRule, no solves needed for the rule); the children are
%   certified by requery.m over all stored test points and by a fresh
%   independent test set (no new certification solves). New nodes with
%   Theta <= 15.45 deg get the extra rho rows 2^(+-0.25) (rhoRefine.m).
%   The tree before is kept as tree_round4pre.mat.
if nargin < 1, smoke = false; end
if nargin < 2, mode = ''; end
Q = [0.25 0.25 1; 0.25 0.25 5; 0.75 0.25 2; 0.75 0.25 6; ...   % quarter points [u v rho index]
     0.25 0.75 3; 0.25 0.75 7; 0.75 0.75 4; 0.75 0.75 8];
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'adaptive');
if smoke, out = [out '_smoke']; end
if ~isfolder(out), mkdir(out); end
diary(fullfile(out, 'run.log')); cleanup = onCleanup(@() diary('off'));
p = lifeParameters();
ref = propagateReference(p, p.tf);
st = p7Settings(p);
maxLevel = 2; rhoTest = 2.^(-1.75:0.5:1.75);   % CHOICE (2026-12-18): level 2 is the last (time)
thr = st.eps/2;                         % certification threshold on l_int
budgetH = 9;                            % no further splits once this wall time [h] is used
fT = fullfile(out, 'tree.mat');
if isfile(fT)
    L = load(fT, 'T'); T = L.T;
    if ~isfield(T, 'tStart'), T.tStart = datetime(2026, 12, 18, 12, 9, 44); end   % first production start
    fprintf('[adaptive] resumed at level %d with %d nodes, %d leaves\n', T.level, numel(T.nodes), size(T.L, 1));
    if ~isfield(T.leaf, 'pts'), [T.leaf.pts] = deal([]); end
    if strcmp(mode, 'recheck')
        if ~isfield(T, 'round') || T.round < 2
            copyfile(fT, fullfile(out, 'tree_round1.mat'));
            for k = find(ismember([T.leaf.status], ["ok", "floor"]))
                T.leaf(k).status = "new"; T.leaf(k).pts = Q;
            end
            T.round = 2; T.tStart = datetime('now');
            fprintf('[adaptive] round 2: %d leaves re-certified at their quarter points\n', sum([T.leaf.status] == "new"));
        end
        if ~smoke, maxLevel = 3; end
    end
    if strcmp(mode, 'refine')
        % round 3 (2026-12-19): the cells that fail the re-certification at
        % all stored test points with the offset-in-metres rule (requery.m,
        % T.recheck.fail) are split once more (pts = -1: no new test, forced split)
        if ~isfield(T, 'round') || T.round < 3
            copyfile(fT, fullfile(out, 'tree_round2.mat'));
            for k = T.recheck.fail(:)'
                T.leaf(k).status = "new"; T.leaf(k).pts = -1;
            end
            T.round = 3; T.tStart = datetime('now');
            fprintf('[adaptive] round 3: %d failing leaves split\n', numel(T.recheck.fail));
        end
        maxLevel = 4;
    end
    if strcmp(mode, 'split4')
        if ~isfield(T, 'round') || T.round < 4
            copyfile(fT, fullfile(out, 'tree_round4pre.mat'));
            [fl, spP, spX] = splitRule(T);
            for k = fl(:)'
                T.leaf(k).status = "new"; T.leaf(k).pts = -1;
            end
            T.round = 4; T.tStart = datetime('now');
            fprintf('[adaptive] round 4: %d leaves split (phase spread > 30 deg: %d, offset spread > 0.03: %d)\n', ...
                numel(fl), nnz(spP(fl) > 30), nnz(spX(fl) > 0.03));
        end
        maxLevel = 4;
    end
    if strcmp(mode, 'split4b')
        % round 4b: children of round 4 that fail at stored points
        % (requery.m, T.recheck.fail) above the floor level 4 split once more
        if ~isfield(T, 'split4b')
            copyfile(fT, fullfile(out, 'tree_round4b_pre.mat'));
            fl = T.recheck.fail(:)'; fl = fl([T.leaf(fl).level] < 4);
            for k = fl
                T.leaf(k).status = "new"; T.leaf(k).pts = -1;
            end
            T.split4b = fl; T.tStart = datetime('now');
            fprintf('[adaptive] round 4b: %d leaves split\n', numel(fl));
        end
        maxLevel = 4;
    end
else
    T = initTree(fullfile(root, 'results', 'lut', 'production', 'nodes.mat'), st);
    if smoke
        T.L = T.L(20, :); T.leaf = T.leaf(20);   % Theta 46-62 deg (fast solves)
        maxLevel = 1; thr = 1e-6;              % forces the split
    end
    T.tStart = datetime('now');
    T.level = 0; T.tests = struct('leaf', {}, 'level', {}, 'Theta', {}, 'psi0', {}, 'rho', {}, ...
        'loss', {}, 'J', {}, 'Jq', {}, 'dphi', {}, 'chi', {}, 'dphiQ', {}, 'chiQ', {}, 'ver', {}, 'time', {});
    fprintf('[adaptive] initial tree: %d nodes, %d leaf cells\n', numel(T.nodes), size(T.L, 1));
end
usePool = true;
if smoke, p.par.nWorkers = 3; end
pool = fleetPool(p);
wait(parfevalOnAll(pool, @addpath, 0, fullfile(root, 'studies', 'lut')));
tAll = tic;
%% the coarse nodes at the 4 rho midpoints (once)
if isfield(T, 'coarse') && ~isempty(T.coarse)
    keys = {}; jobs = {};
    for k = 1:numel(T.coarse)
        cn = T.coarse(k);
        if smoke && ~(any(abs(cn.Theta - T.L(1, 1:2)) < 1e-9) && any(abs(cn.psi0 - mod(T.L(1, 3:4), pi)) < 1e-9)), continue, end
        keys{end + 1} = k; %#ok<AGROW>
        for r = T.rho(2:2:end), jobs{end + 1} = {cn.Theta, cn.psi0, r}; end %#ok<AGROW>
    end
    fprintf('[adaptive] %d coarse nodes: %d rho-midpoint solves  (%s)\n', numel(keys), numel(jobs), char(datetime('now')));
    Rn = runJobs(@nodeTask, jobs, st, p, ref, T.rho, usePool);
    for m = 1:numel(keys)
        cn = T.coarse(keys{m});
        rr = Rn(cellfun(@(r) abs(r.Theta - cn.Theta) < 1e-9 && abs(r.psi0 - cn.psi0) < 1e-9, Rn));
        rr = [cn.rr, arrayfun(@slim, [rr{:}])];
        [~, ord] = sort([rr.rho]); T = addNode(T, cn.Theta, cn.psi0, rr(ord), 'coarse');
    end
    T.coarse = [];
    T = finalize(T);
    save(fT, 'T', '-v7.3');
end
while true
    lev = T.level;
    new = find([T.leaf.status] == "new");
    if isempty(new), break, end
    if hours(datetime('now') - T.tStart) > budgetH && maxLevel > 0
        fprintf('[adaptive] wall-time budget of %.0f h used: no further splits (failing cells unresolved)\n', budgetH);
        maxLevel = 0;
    end
    %% certification tests of the new leaves
    jobs = {};
    for k = new
        c = T.L(k, :); thc = mean(c(1:2)); psc = mean(c(3:4));
        Cn = T.nodes(cornerIdx(T, c));
        CD = struct('J', {Cn.J}, 'chi', {Cn.chi}, 'd5', {Cn.d5});
        P = T.leaf(k).pts;
        if isequal(P, -1), continue, end      % forced split (round 3)
        if isempty(P), P = [0.5*ones(numel(rhoTest), 2), (1:numel(rhoTest))']; end   % centre, all 8 rho
        for m = 1:size(P, 1)
            u = P(m, 1); v = P(m, 2);
            jobs{end + 1} = {k, c(1) + u*(c(2) - c(1)), c(3) + v*(c(4) - c(3)), rhoTest(P(m, 3)), CD, u, v}; %#ok<AGROW>
        end
    end
    fprintf('[adaptive] level %d: %d new cells, %d certification solves  (%s)\n', lev, numel(new), numel(jobs), ...
        char(datetime('now')));
    R = runJobs(@cellTask, jobs, st, p, ref, T.rho, usePool);
    %% evaluate, split
    nodeJobs = {}; nodeKeys = {};
    for k = new
        rk = R(cellfun(@(r) r.leaf == k, R));
        rk = [rk{:}];
        if isempty(rk)          % forced split (round 3): no test results
            T.leaf(k).lossMax = Inf; T.leaf(k).losses = [];
            T.leaf(k).status = "split";
            c = T.L(k, :); thm = mean(c(1:2)); psm = mean(c(3:4));
            [nodeJobs, nodeKeys] = queueNode(T, thm, psm, nodeJobs, nodeKeys);
            for e = [thm c(3); thm c(4); c(1) psm; c(2) psm]'
                [nodeJobs, nodeKeys] = queueNode(T, e(1), e(2), nodeJobs, nodeKeys);
            end
            continue
        end
        ok = arrayfun(@(r) isempty(r.error), rk);
        for r = rk(~ok), fprintf('  cell %d error: %s\n', k, r.error); end
        loss = [rk.loss]; loss(~ok) = Inf;
        T.leaf(k).lossMax = max(loss);
        T.leaf(k).losses = loss;
        for r = rk(ok)
            T.tests(end + 1) = struct('leaf', k, 'level', lev, 'Theta', r.Theta, 'psi0', r.psi0, ...
                'rho', r.rho, 'loss', r.loss, 'J', r.Jbest, 'Jq', r.Jq, 'dphi', r.dphi, 'chi', r.chiBest, ...
                'dphiQ', r.dphiQ, 'chiQ', r.chiQ, 'ver', r.ver.pass, 'time', r.time);
        end
        if ~isempty(loss) && max(loss) <= thr
            T.leaf(k).status = "ok";
        elseif T.leaf(k).level >= maxLevel || hours(datetime('now') - T.tStart) > budgetH   % floor or budget used
            T.leaf(k).status = "floor";
        else
            T.leaf(k).status = "split";
            c = T.L(k, :); thm = mean(c(1:2)); psm = mean(c(3:4));
            [nodeJobs, nodeKeys] = queueNode(T, thm, psm, nodeJobs, nodeKeys);
            for e = [thm c(3); thm c(4); c(1) psm; c(2) psm]'
                [nodeJobs, nodeKeys] = queueNode(T, e(1), e(2), nodeJobs, nodeKeys);
            end
        end
    end
    %% new nodes
    if ~isempty(nodeJobs)
        fprintf('[adaptive] level %d: %d new node solves for %d nodes\n', lev, numel(nodeJobs), numel(nodeKeys));
        Rn = runJobs(@nodeTask, nodeJobs, st, p, ref, T.rho, usePool);
        for m = 1:numel(nodeKeys)
            th = nodeKeys{m}(1); ps = nodeKeys{m}(2);
            rr = Rn(cellfun(@(r) abs(r.Theta - th) < 1e-9 && abs(r.psi0 - ps) < 1e-9, Rn));
            rr = [rr{:}];
            if any(~arrayfun(@(r) isempty(r.error), rr))
                fprintf('  node (%.2f, %.2f) error: %s\n', rad2deg(th), rad2deg(ps), rr(1).error);
            end
            rr = arrayfun(@slim, rr);
            [~, ord] = sort([rr.rho]); T = addNode(T, th, ps, rr(ord));
        end
    end
    %% children
    for k = find([T.leaf.status] == "split")
        c = T.L(k, :); thm = mean(c(1:2)); psm = mean(c(3:4));
        kids = [c(1) thm c(3) psm; thm c(2) c(3) psm; c(1) thm psm c(4); thm c(2) psm c(4)];
        for j = 1:4
            T.L(end + 1, :) = kids(j, :);
            T.leaf(end + 1) = leafStruct(T.leaf(k).level + 1);
            if isfield(T, 'round') && T.round >= 4
                T.leaf(end).status = "ok";          % certified by requery.m and a new test set
            elseif isfield(T, 'round') && T.round >= 2
                T.leaf(end).pts = Q;
            end
        end
        T.leaf(k).status = "parent";
    end
    T.level = lev + 1;
    T = finalize(T);
    save(fT, 'T', '-v7.3');
    nOk = sum([T.leaf.status] == "ok"); nFl = sum([T.leaf.status] == "floor");
    fprintf('[adaptive] after level %d: %d nodes; leaves ok %d, floor %d, new %d; %.1f h\n', lev, ...
        numel(T.nodes), nOk, nFl, sum([T.leaf.status] == "new"), toc(tAll)/3600);
end
if isfield(T, 'round') && T.round >= 4 && isfield(T.nodes, 'rhoX')
    T = extraRows(T, st, p, ref, usePool);
end
% active leaves only
act = ~ismember([T.leaf.status], ["parent", "split"]);
T.L = T.L(act, :); T.leaf = T.leaf(act);
T = finalize(T);
save(fT, 'T', '-v7.3');
fid = fopen(fullfile(out, 'done.flag'), 'w'); fclose(fid);
fprintf('[adaptive] done: %d nodes, %d leaves (%d unresolved at the floor), %.1f h\n', numel(T.nodes), ...
    size(T.L, 1), sum([T.leaf.status] == "floor"), toc(tAll)/3600);
end

%% ------------------------------------------------------------------ tree
function T = initTree(file, st)
S = load(file, 'nodes', 'st');
sp = S.st; gT = sp.grid.Theta; gP = sp.grid.psi0; gR = sp.grid.rho;
T.rho = 2.^(-2:0.5:2); T.dphi = sp.grid.dphi; T.thetaRange = [gT(1), gT(end)];
assert(isequal(T.dphi, st.grid.dphi), 'Phase grid differs from p7Settings.');
assert(max(abs(T.rho(1:2:end) - gR)) < 1e-12, 'Coarse rho nodes are not every second fine node.');
T.map = containers.Map('KeyType', 'char', 'ValueType', 'double');
T.nodes = struct('Theta', {}, 'psi0', {}, 'J', {}, 'chi', {}, 'Jfree', {}, 'chiFree', {}, ...
    'dphiOpt', {}, 'chiOpt', {}, 'Jopt', {}, 'd5', {}, 'ver', {}, 'nMin', {}, 'src', {});
% coarse landscapes at the 5 rho nodes; the midpoints are solved in the
% driver before level 0
T.coarse = struct('Theta', {}, 'psi0', {}, 'rr', {});
iPs = find(gP < pi - 1e-9);
for iT = 1:numel(gT)
    for iP = iPs
        rr = struct('J', {}, 'chi', {}, 'Jfree', {}, 'chiFree', {}, 'd5', {}, 'ver', {}, 'error', {}, 'rho', {});
        for iR = 1:numel(gR)
            n = S.nodes{iT, iP, iR};
            rr(iR) = struct('J', n.J, 'chi', n.chi, 'Jfree', n.Jfree, 'chiFree', n.chiFree, 'd5', n.d5, ...
                'ver', struct('pass', n.ver.pass), 'error', n.error, 'rho', gR(iR));
        end
        T.coarse(end + 1) = struct('Theta', gT(iT), 'psi0', gP(iP), 'rr', rr);
    end
end
% leaves: the coarse cells, psi0 periodic over [0, pi]
pe = [gP(iPs), pi];
T.L = zeros(0, 4); T.leaf = leafStruct(0); T.leaf(1) = [];
for iT = 1:numel(gT) - 1
    for iP = 1:numel(pe) - 1
        T.L(end + 1, :) = [gT(iT), gT(iT + 1), pe(iP), pe(iP + 1)];
        T.leaf(end + 1) = leafStruct(0);
    end
end
end

function s = slim(r)
% the node-record fields of a node-task result
s = struct('J', r.J, 'chi', r.chi, 'Jfree', r.Jfree, 'chiFree', r.chiFree, 'd5', r.d5, ...
    'ver', struct('pass', r.ver.pass), 'error', r.error, 'rho', r.rho);
end

function s = leafStruct(level)
s = struct('level', level, 'status', "new", 'lossMax', NaN, 'losses', [], 'pts', []);
end

function T = addNode(T, th, ps, rr, src)
% node record from per-rho results rr (sorted by rho); failed phases get
% the row maximum, chi at |delta_5| < 1 m from the neighbouring rho rows
if nargin < 5, src = 'refine'; end
[idx, key] = treeKey(T, th, ps);
if idx > 0, return, end
nR = numel(rr); nF = numel(T.dphi);
J = zeros(nR, nF); chi = J; Jf = J; cf = J;
for i = 1:nR
    if isfield(rr(i), 'error') && ~isempty(rr(i).error)
        J(i, :) = NaN; chi(i, :) = NaN; Jf(i, :) = NaN; cf(i, :) = NaN; continue
    end
    J(i, :) = rr(i).J; chi(i, :) = rr(i).chi; Jf(i, :) = rr(i).Jfree; cf(i, :) = rr(i).chiFree;
end
bad = ~isfinite(J);
for i = 1:nR
    if all(bad(i, :)), continue, end
    J(i, bad(i, :)) = max(J(i, ~bad(i, :)));
    nc = isnan(chi(i, :)); chi(i, nc) = cf(i, nc);
end
d5 = [rr.d5];
for i = find(d5 < 1)
    nb = [i - 1, i + 1]; nb = nb(nb >= 1 & nb <= nR);
    chi(i, :) = mean(chi(nb, :), 1); cf(i, :) = mean(cf(nb, :), 1);
end
dOpt = zeros(1, nR); cOpt = dOpt; jOpt = dOpt; nMin = dOpt;
for i = 1:nR
    q = treeMin(T.dphi, J(i, :), chi(i, :));
    dOpt(i) = q.dphi; cOpt(i) = q.chi; jOpt(i) = q.J;
    nMin(i) = sum(J(i, :) <= circshift(J(i, :), 1) & J(i, :) <= circshift(J(i, :), -1));
end
ver = arrayfun(@(r) r.ver.pass, rr);
psn = mod(ps, pi); if abs(psn - pi) < 1e-9, psn = 0; end
nd = struct('Theta', th, 'psi0', psn, 'J', J, 'chi', chi, 'Jfree', Jf, 'chiFree', cf, ...
    'dphiOpt', dOpt, 'chiOpt', cOpt, 'Jopt', jOpt, 'd5', d5, 'ver', ver, 'nMin', nMin, 'src', src);
if isfield(T.nodes, 'rhoX')                % extra rho rows (rhoRefine.m), added by extraRows
    nd.rhoX = []; nd.Jx = []; nd.chix = []; nd.d5x = [];
end
T.nodes(end + 1) = nd;
T.map(key) = numel(T.nodes);
end

function [fl, spP, spX] = splitRule(T)
% round-4 split rule from the corner nodes of every leaf: optimal phase
% spread [deg] and offset spread in chi units (max over the rho nodes);
% leaves above level 3 with spread > 30 deg or > 0.03 are returned
nL = size(T.L, 1); spP = zeros(nL, 1); spX = spP; b = lutB0Node(T.rho);
for k = 1:nL
    C = T.nodes(cornerIdx(T, T.L(k, :)));
    P = reshape([C.dphiOpt], numel(T.rho), 4); z = exp(1i*P);
    spP(k) = rad2deg(max(max(abs(angle(z./z(:, 1))))));
    D5 = reshape([C.d5], numel(T.rho), 4)./b(:);
    M = reshape([C.chiOpt], numel(T.rho), 4).*D5;
    spX(k) = max((max(M, [], 2) - min(M, [], 2))./max(mean(D5, 2), 1e-3));
end
fl = find((spP > 30 | spX > 0.03) & [T.leaf.level]' < 3);
end

function T = extraRows(T, st, p, ref, usePool)
% extra rho rows 2^(+-0.25) at nodes with Theta <= 15.45 deg that lack them
rhoX = 2.^[-0.25 0.25]; cut = deg2rad(170)/11 + 1e-9;
iN = find([T.nodes.Theta] <= cut & arrayfun(@(n) isempty(n.Jx), T.nodes));
if isempty(iN), return, end
jobs = {};
for i = iN, for r = rhoX, jobs{end + 1} = {T.nodes(i).Theta, T.nodes(i).psi0, r}; end, end %#ok<AGROW>
fprintf('[adaptive] extra rho rows: %d solves for %d nodes\n', numel(jobs), numel(iN));
R = runJobs(@nodeTask, jobs, st, p, ref, T.rho, usePool);
nFail = 0;
for m = 1:numel(iN)
    i = iN(m); rr = R(2*m - 1:2*m);
    if any(~cellfun(@(r) isempty(r.error), rr)) || any(cellfun(@(r) ~r.ver.pass, rr))
        nFail = nFail + 1; continue
    end
    Jx = [rr{1}.J; rr{2}.J]; cx = [rr{1}.chi; rr{2}.chi]; cf = [rr{1}.chiFree; rr{2}.chiFree];
    for j = 1:2
        bad = ~isfinite(Jx(j, :)); Jx(j, bad) = max(Jx(j, ~bad));
        nc = isnan(cx(j, :)); cx(j, nc) = cf(j, nc);
    end
    T.nodes(i).rhoX = rhoX; T.nodes(i).Jx = Jx; T.nodes(i).chix = cx; T.nodes(i).d5x = [rr{1}.d5, rr{2}.d5];
end
fprintf('[adaptive] extra rho rows: %d/%d nodes complete\n', numel(iN) - nFail, numel(iN));
end

function [jobs, keys] = queueNode(T, th, ps, jobs, keys)
if treeKey(T, th, ps) > 0, return, end
psn = mod(ps, pi); if abs(psn - pi) < 1e-9, psn = 0; end
if any(cellfun(@(k) abs(k(1) - th) < 1e-9 && abs(k(2) - psn) < 1e-9, keys)), return, end
keys{end + 1} = [th, psn];
for r = T.rho, jobs{end + 1} = {th, psn, r}; end
end

function idx = cornerIdx(T, c)
idx = [treeKey(T, c(1), c(3)), treeKey(T, c(2), c(3)), treeKey(T, c(1), c(4)), treeKey(T, c(2), c(4))];
assert(all(idx > 0), 'Missing corner node.');
end

function T = finalize(T)
% the constant-table landscape (Stage 6 'const'): mean relative landscape
% over the node set of the active leaves' corners
Js = 0; cs = 0; n = 0;
for k = 1:numel(T.nodes)
    for i = 1:numel(T.rho)
        J = T.nodes(k).J(i, :);
        if all(isfinite(J)), Js = Js + J/min(J); cs = cs + T.nodes(k).chi(i, :); n = n + 1; end
    end
end
T.const = treeMin(T.dphi, Js/n, cs/n);
end

%% ------------------------------------------------------------------ tasks
function R = runJobs(fun, jobs, st, p, ref, rhoNodes, usePool)
R = cell(1, numel(jobs));
if ~usePool
    for m = 1:numel(jobs), R{m} = fun(jobs{m}{:}, st, p, ref, rhoNodes); end
    return
end
pool = gcp();
F = parallel.FevalFuture.empty;
for m = 1:numel(jobs), F(m) = parfeval(pool, fun, 1, jobs{m}{:}, st, p, ref, rhoNodes); end
t0 = tic;
for m = 1:numel(jobs)
    [i, r] = fetchNext(F); R{i} = r;
    if mod(m, 100) == 0 || m == numel(jobs)
        fprintf('  %d/%d after %.1f min\n', m, numel(jobs), toc(t0)/60);
    end
end
end

function r = cellTask(k, th, ps, rho, CD, u, v, st, p, ref, rhoNodes)
r = struct('leaf', k, 'Theta', th, 'psi0', ps, 'rho', rho, 'error', '', 'loss', NaN);
try
    t = tic;
    B0 = b0node(rho);
    rc = canonicalPlacement(th, ps, B0, rho*B0, p, ref);
    lm = p7LinearCached(th, rc, ref, st);
    o = p7Optimum(rc, ref, st, p, lm);
    [Jl, cl] = treeLandscape(CD, u, v, rho, rhoNodes, norm(rc.delta5)/B0);   % offset in metres
    q = treeMin(st.grid.dphi, Jl, cl);
    Jq = p7EvalAt(o.prob, rc.toPhiTau(q.dphi, p.tf), q.chi, st.opt);
    r = nodeFields(r, o, rc);
    r.Jq = Jq; r.loss = Jq/o.J - 1; r.dphiQ = q.dphi; r.chiQ = q.chi;
    r.time = toc(t);
catch e
    r.error = sprintf('(%.2f, %.2f, %.2f): %s', rad2deg(th), rad2deg(ps), rho, e.message);
end
end

function r = nodeTask(th, ps, rho, st, p, ref, ~)
r = struct('Theta', th, 'psi0', ps, 'rho', rho, 'error', '');
try
    t = tic;
    B0 = b0node(rho);
    rc = canonicalPlacement(th, ps, B0, rho*B0, p, ref);
    lm = p7LinearCached(th, rc, ref, st);
    sn = st; sn.maxEval = 0;
    o = p7Optimum(rc, ref, sn, p, lm);
    r = nodeFields(r, o, rc);
    r.time = toc(t);
catch e
    r.error = sprintf('(%.2f, %.2f, %.2f): %s', rad2deg(th), rad2deg(ps), rho, e.message);
    r.J = NaN(size(st.grid.dphi)); r.chi = r.J; r.Jfree = r.J; r.chiFree = r.J; r.d5 = NaN;
    r.ver = struct('pass', false);
end
end

function r = nodeFields(r, o, rc)
% landscape (J, chi per grid phase) for the node record; optimum separately
r.J = o.land.J; r.chi = o.land.chi; r.Jfree = o.land.Jfree; r.chiFree = o.land.chiFree;
r.d5 = norm(rc.delta5);
r.Jbest = o.J; r.dphi = o.dphi; r.chiBest = o.chi; r.minima = o.minima;
r.ver = struct('pass', o.ver.pass, 'exactMin', min(o.ver.exactMin));
end

function B0 = b0node(rho)
% node B0: 50 m, raised to 25/rho or lowered to 100/rho so that B0 and
% B1 = rho B0 stay in [25, 100] m (as the coarse table)
B0 = lutB0Node(rho);
end
