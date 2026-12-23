function requery(smoke)
%REQUERY Re-certify the final adaptive table at every stored certification
%   point (2026-12-19). The round-2 tree left 34 cells unresolved, all at
%   Theta < 12 deg, rho = 2^(+-0.25): the phase was right but chi was
%   interpolated in chi itself, which jumps where delta_5 -> 0 (rho = 1,
%   Theta -> 0). The table now interpolates the offset in metres
%   (treeLandscape). This script queries the final tree with that rule at
%   every point of T.tests (the exact optimum J there does not depend on the
%   table), evaluates J7 at the new table values where they changed
%   (p7EvalAt) and gives the loss per test and the maximum per leaf cell
%   (all tests inside the cell, from any level or round). Output:
%   results/lut/adaptive/requery.mat; the tree gets T.recheck.
%   requery(true): smoke run on 16 tests, serial, no save.
if nargin < 1, smoke = false; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'adaptive');
fT = fullfile(out, 'tree.mat');
L = load(fT, 'T'); T = L.T;
p = lifeParameters(); ref = propagateReference(p, p.tf); st = p7Settings(p);
X = T.tests;
if smoke
    th = [X.Theta]; [~, o] = sort(abs(th - deg2rad(3))); X = X(o(1:16));
end
n = numel(X);
fprintf('== requery: %d tests, tree %d nodes / %d leaves  %s\n', n, numel(T.nodes), size(T.L, 1), char(datetime('now')));
R = cell(1, n); t0 = tic;
if smoke
    for k = 1:n, R{k} = task(X(k), T, st, p, ref); end
else
    pool = gcp(); K = parallel.pool.Constant(T);
    F = parallel.FevalFuture.empty;
    for k = 1:n, F(k) = parfeval(pool, @taskK, 1, X(k), K, st, p, ref); end
    for m = 1:n
        [i, r] = fetchNext(F); R{i} = r;
        if mod(m, 250) == 0 || m == n, fprintf('  %d/%d after %.1f min\n', m, n, toc(t0)/60); end
    end
end
R = [R{:}];
bad = ~cellfun(@isempty, {R.error});
for r = R(bad), fprintf('  error: %s\n', r.error); end
loss = [R.loss]; loss(bad) = Inf;
% per leaf: every test point inside the cell
Lc = T.L; th = [R.Theta]; ps = mod([R.psi0], pi); tol = 1e-12;
leafMax = NaN(size(Lc, 1), 1); leafN = zeros(size(Lc, 1), 1);
for k = 1:size(Lc, 1)
    in = th >= Lc(k,1) - tol & th <= Lc(k,2) + tol & ps >= Lc(k,3) - tol & ps <= Lc(k,4) + tol;
    leafN(k) = sum(in);
    if any(in), leafMax(k) = max(loss(in)); end
end
fail = find(leafMax > st.eps/2);
fprintf('[requery] re-evaluated %d of %d (others unchanged); losses p50 %.2e p99 %.2e max %.2e\n', ...
    sum([R.reEval]), n, prctile(loss, 50), prctile(loss, 99), max(loss));
fprintf('[requery] leaves: %d, tested %d, failing %d (max %.3f %%)\n', size(Lc, 1), sum(leafN > 0), ...
    numel(fail), 100*max(leafMax));
for k = fail(:)'
    fprintf('   Theta %6.2f-%6.2f  psi0 %6.2f-%6.2f  level %d  max loss %.3f %%\n', rad2deg(Lc(k, :)), ...
        T.leaf(k).level, 100*leafMax(k));
end
fprintf('== done in %.1f min\n', toc(t0)/60);
if smoke, return, end
Rq = rmfield(R, 'error'); %#ok<NASGU>
for k = find(~bad)          % store the current table values, so a later requery re-evaluates only changes
    T.tests(k).dphiQ = R(k).dphiQ; T.tests(k).chiQ = R(k).chiQ; T.tests(k).Jq = R(k).Jq; T.tests(k).loss = R(k).loss;
end
save(fullfile(out, 'requery.mat'), 'Rq', 'leafMax', 'leafN', 'fail');
T.recheck = struct('leafMax', leafMax, 'leafN', leafN, 'fail', fail, 'date', datetime('now'), ...
    'rule', 'offset interpolated in metres (chi |delta5|/B0)');
save(fT, 'T', '-v7.3');
end

function r = taskK(x, K, st, p, ref)
r = task(x, K.Value, st, p, ref);
end

function r = task(x, T, st, p, ref)
r = struct('Theta', x.Theta, 'psi0', x.psi0, 'rho', x.rho, 'J', x.J, 'loss', NaN, 'dphiQ', NaN, ...
    'chiQ', NaN, 'Jq', NaN, 'lossOld', x.loss, 'chiOld', x.chiQ, 'reEval', false, 'error', '');
try
    B0 = lutB0Node(x.rho);
    rc = canonicalPlacement(x.Theta, x.psi0, B0, x.rho*B0, p, ref);
    q = treeQuery(T, x.Theta, x.psi0, x.rho, 'full', norm(rc.delta5)/B0);
    r.dphiQ = q.dphi; r.chiQ = q.chi;
    if abs(angle(exp(1i*(q.dphi - x.dphiQ)))) < 1e-9 && abs(q.chi - x.chiQ) < 1e-6
        r.Jq = x.Jq;
    else
        lm = p7LinearCached(x.Theta, rc, ref, st);
        prob = p7SocpSetup(lm, rc, st.Fmax, lm.base);
        r.Jq = p7EvalAt(prob, rc.toPhiTau(q.dphi, p.tf), q.chi, st.opt);
        r.reEval = true;
    end
    r.loss = r.Jq/x.J - 1;
catch e
    r.error = sprintf('(%.2f, %.2f, %.2f): %s', rad2deg(x.Theta), rad2deg(x.psi0), x.rho, e.message);
end
end
