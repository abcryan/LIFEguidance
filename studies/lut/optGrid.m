function optGrid(smoke, th, tag, nWorkers)
%OPTGRID Exact Problem 7 optima (Delta phi*, chi*) on the grid of the
%   paper's Fig. 3: rho in {1/4, 1, 4} (B0 = lutB0Node(rho)), psi0 =
%   15:30:165 deg, Theta = [0.25 0.5 1 1.5 2 3 4, 5:2.5:170] deg, canonical
%   placement. For rho = 1 and Theta <= 5 deg also the cost at chi = 0 and
%   chi = 1 at the optimal phase. Mechanism case (rho = 1, psi0 = 15 deg,
%   Theta = 0 and 1 deg): per-spacecraft impulses at chi = 0, chi*, 1.
%   Writes results/lut/optGrid/optgrid.mat. tag: folder suffix (e.g.
%   '_coarse' for the exact check points of the revision, Theta =
%   10:10:170), nWorkers: pool size (default p.par.nWorkers).
if nargin < 1, smoke = false; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'optGrid'); if smoke, out = [out '_smoke']; end
if nargin >= 3 && ~isempty(tag), out = [out tag]; end
if ~isfolder(out), mkdir(out); end
diary(fullfile(out, 'optgrid.log')); cleanup = onCleanup(@() diary('off'));
p = lifeParameters(); ref = propagateReference(p, p.tf); st = p7Settings(p);
rv = [0.25 1 4]; psd = 15:30:165;
if nargin < 2 || isempty(th), th = [0.25 0.5 1 1.5 2 3 4, 5:2.5:170]; end
if nargin >= 4 && ~isempty(nWorkers), p.par.nWorkers = nWorkers; end
if smoke, rv = 1; psd = [15 75]; th = [1 20]; p.par.nWorkers = 3; end
[I, K, R] = ndgrid(1:numel(th), 1:numel(psd), 1:numel(rv)); n = numel(I);
fprintf('== optGrid: %d optima  %s\n', n, char(datetime('now')));
pool = fleetPool(p); t0 = tic;
F = parallel.FevalFuture.empty;
for m = 1:n
    F(m) = parfeval(pool, @task, 1, th(I(m)), psd(K(m)), rv(R(m)), st, p, ref);
end
res = cell(n, 1);
for j = 1:n
    [m, r] = fetchNext(F); res{m} = r;
    if mod(j, 50) == 0 || j == n, fprintf('[optGrid] %d/%d  %.1f min\n', j, n, toc(t0)/60); end
end
Q = [res{:}];
sz = [numel(th), numel(psd), numel(rv)];
G.Theta = th; G.psi0 = psd; G.rho = rv;
G.dphi = reshape([Q.dphi], sz); G.chi = reshape([Q.chi], sz); G.J = reshape([Q.J], sz);
G.pass = reshape([Q.pass], sz); G.d5 = reshape([Q.d5], sz);
G.J0 = reshape([Q.J0], sz); G.J1 = reshape([Q.J1], sz);
fprintf('[optGrid] %d/%d optima verified, %d non-finite\n', nnz(G.pass), n, nnz(~isfinite(G.J)));
% mechanism: per-spacecraft impulse (collectors 1-4, combiner 5)
B0 = lutB0Node(1); M = struct('Theta', {}, 'chi', {}, 'Ji', {}, 'chiOpt', {});
for t = [0 1]
    rc = canonicalPlacement(deg2rad(t), deg2rad(15), B0, B0, p, ref);
    o = p7Optimum(rc, ref, st, p);
    for c = [0 o.chi 1]
        s = p7SocpSolve(o.prob, o.phiTau, c);
        M(end + 1) = struct('Theta', t, 'chi', c, 'Ji', s.Ji, 'chiOpt', o.chi); %#ok<AGROW>
        fprintf('[mech] Theta %g  chi %.3f  J %.3f  Ji %s\n', t, c, s.J, mat2str(s.Ji, 4));
    end
end
save(fullfile(out, 'optgrid.mat'), 'G', 'M');
fprintf('== done in %.1f min\n', toc(t0)/60);
end

function r = task(Theta, psi0, rho, st, p, ref)
r = struct('dphi', NaN, 'chi', NaN, 'J', NaN, 'pass', false, 'd5', NaN, 'J0', NaN, 'J1', NaN);
try
    B0 = lutB0Node(rho);
    rc = canonicalPlacement(deg2rad(Theta), deg2rad(psi0), B0, rho*B0, p, ref);
    o = p7Optimum(rc, ref, st, p);
    r.dphi = o.dphi; r.chi = o.chi; r.J = o.J; r.pass = o.ver.pass; r.d5 = norm(rc.delta5);
    if rho == 1 && Theta <= 5
        r.J0 = p7EvalAt(o.prob, o.phiTau, 0, st.opt);
        r.J1 = p7EvalAt(o.prob, o.phiTau, 1, st.opt);
    end
catch e
    fprintf('[optGrid] Theta %g psi0 %g rho %g failed: %s\n', Theta, psi0, rho, e.message);
end
end
