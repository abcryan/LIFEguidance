function dropRescore(outName, nMax)
%DROPRESCORE Re-score the input-dropping tables (noRho, noPsi, thetaOnly) of
%   a finished finalTests run after the reduced-table offset was changed to
%   average chi itself (treeQuery/avgMin). Serial (no pool), so it can run
%   next to a Problem 6 solve. Rebuilds each test's placement from its seed
%   (as finalTests/testTask), queries the table, solves Problem 7 at the
%   queried (Delta phi, chi) and overwrites loss/q of the three modes in
%   results/lut/<outName>/tests.mat (original kept as tests_preRescore.mat).
if nargin < 1 || isempty(outName), outName = 'final3'; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', outName);
f = fullfile(out, 'tests.mat'); fb = fullfile(out, 'tests_preRescore.mat');
if ~isfile(fb), copyfile(f, fb); end
S = load(fb); tests = S.tests; D = S.D; st = S.st;
if nargin < 2 || isempty(nMax), nMax = numel(tests); end
L = load(fullfile(root, 'results', 'lut', 'adaptive', 'tree.mat'), 'T'); T = L.T;
p = lifeParameters(); ref = propagateReference(p, p.tf);
md = {'noRho', 'noPsi', 'thetaOnly'}; opt = st.opt; t0 = tic;
for k = 1:nMax
    r = tests{k};
    if ~isempty(r.error), continue, end
    d = D(k);
    rs = RandStream('mt19937ar', 'Seed', 5000 + k);
    rc = randomPlacement(d.Theta, d.psi0, d.B0, d.B1, p, ref, rs);
    lm = linearModel(rc.p, ref, st.N, st.Mc);
    prob = p7SocpSetup(lm, rc, st.Fmax, []);
    d5q = norm(rc.delta5)/rc.B0;
    assert(abs(d5q - r.d5/rc.B0) < 1e-9*max(1, d5q), 'placement of test %d not reproduced', k);
    for j = 1:numel(md)
        q = treeQuery(T, d.Theta, d.psi0, d.rho, md{j}, d5q);
        r.q.(md{j}) = [q.dphi, q.chi];
        r.loss.(md{j}) = p7EvalAt(prob, rc.toPhiTau(q.dphi, p.tf), q.chi, opt)/r.J - 1;
    end
    tests{k} = r;
    if mod(k, 32) == 0, fprintf('  %d/%d after %.1f min\n', k, nMax, toc(t0)/60); end
end
S.tests = tests;
save(f, '-struct', 'S', '-v7.3');
R = [tests{1:nMax}];
for j = 1:numel(md)
    l = arrayfun(@(r) r.loss.(md{j}), R);
    fprintf('[loss] %-9s p50 %.2e  p99 %.2e  max %.2e  (< eps/2: %.1f %%)\n', md{j}, median(l), ...
        prctile(l, 99), max(l), 100*mean(l < st.eps/2));
end
fprintf('== rescored %d tests in %.1f min\n', nMax, toc(t0)/60);
end
