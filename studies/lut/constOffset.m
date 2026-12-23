function constOffset(smoke)
%CONSTOFFSET Loss of a constant centre offset in metres, d = chi*|delta_5|,
%   on the 512 independent test points of finalTests (seed 9, results/lut/
%   final3), at the table phase. Counterpart of the constant chi_c of
%   plotLutReport/figChi: per test point chi = min(d/|delta_5|, 1) on the
%   grid dGrid. Where chi lies inside the stored chi grid (st.chiGrid) the
%   stored loss curve r.chiCurve is interpolated (same as for chi_c);
%   otherwise Problem 7 is evaluated at (table phase, chi). Writes
%   results/lut/constOffset/constd.mat with the loss matrix Ld (test x d).
if nargin < 1, smoke = false; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'constOffset'); if smoke, out = [out '_smoke']; end
if ~isfolder(out), mkdir(out); end
diary(fullfile(out, 'constd.log')); cleanup = onCleanup(@() diary('off'));
S = load(fullfile(root, 'results', 'lut', 'final3', 'tests.mat'));
tests = S.tests; D = S.D; st = S.st; cg = st.chiGrid; st.check = smoke;
p = lifeParameters(); ref = propagateReference(p, p.tf);
dGrid = 0:10:200;
ok = find(cellfun(@(r) isempty(r.error), tests));
if smoke   % the three smallest |delta_5| (need fresh solves) plus one ordinary point
    [~, o] = sort(cellfun(@(r) r.d5, tests(ok))); ok = ok([o(1:3), o(end)]); p.par.nWorkers = 3;
end
fprintf('== constant offset: %d tests, d = %s m  %s\n', numel(ok), mat2str(dGrid), char(datetime('now')));
pool = fleetPool(p); t0 = tic;
F = parallel.FevalFuture.empty;
for j = 1:numel(ok)
    F(j) = parfeval(pool, @task, 1, ok(j), tests{ok(j)}, D(ok(j)), st, p, ref, dGrid, cg);
end
res = cell(numel(ok), 1);
for j = 1:numel(ok)
    [i, r] = fetchNext(F); res{i} = r;
    if mod(j, 32) == 0 || j == numel(ok)
        fprintf('[constd] %d/%d  %.1f min\n', j, numel(ok), toc(t0)/60);
    end
end
R = [res{:}];
Ld = cell2mat({R.L}'); d5 = [R.d5]'; k = [R.k]'; nEval = sum([R.nEval]);
bad = any(~isfinite(Ld), 2);
fprintf('[constd] %d evaluations, %d tests with a non-finite loss\n', nEval, nnz(bad));
if smoke, fprintf('[constd] check fresh - stored loss: %s\n', mat2str([R.check], 3)); disp(Ld); end
save(fullfile(out, 'constd.mat'), 'Ld', 'dGrid', 'd5', 'k', 'nEval');
fprintf('== done in %.1f min\n', toc(t0)/60);
end

function r = task(k, t, d, st, p, ref, dGrid, cg)
r = struct('k', k, 'd5', t.d5, 'L', NaN(1, numel(dGrid)), 'nEval', 0, 'check', NaN);
X = min(dGrid/t.d5, 1);
in = X <= cg(end);
r.L(in) = interp1(cg, t.chiCurve, X(in));
if all(in) && ~st.check, return, end
rs = RandStream('mt19937ar', 'Seed', 5000 + k);
rc = randomPlacement(d.Theta, d.psi0, d.B0, d.B1, p, ref, rs);
assert(abs(norm(rc.delta5) - t.d5) < 1e-9*max(1, t.d5), 'placement of test %d not reproduced', k);
prob = p7SocpSetup(linearModel(rc.p, ref, st.N, st.Mc), rc, st.Fmax, []);
phi = rc.toPhiTau(t.q.full(1), p.tf);
if st.check   % fresh solve against the stored curve at one stored grid point
    r.check = p7EvalAt(prob, phi, cg(4), st.opt)/t.J - 1 - t.chiCurve(4);
end
for j = find(~in)
    if j > 1 && X(j) == X(j - 1) && isfinite(r.L(j - 1)), r.L(j) = r.L(j - 1); continue, end
    try
        r.L(j) = p7EvalAt(prob, phi, X(j), st.opt)/t.J - 1; r.nEval = r.nEval + 1;
    catch
        r.L(j) = NaN;
    end
end
end
