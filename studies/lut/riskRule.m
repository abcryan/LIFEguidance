function riskRule(nMax)
%RISKRULE Check of the table self-diagnosis treeRisk (final pass, plan of
%   2026-12-21). The thresholds were chosen on the seed-9 test set
%   (results/lut/final3), where they flag all six points with
%   l_int >= eps/2. Here they are tested on the independent seed-8 set
%   (results/lut/final2, 512 points), re-scored against the FINAL table:
%   one cone program per point at the final table values (p7EvalAt; the
%   stored J7* of each point is unchanged). Pipeline loss: a flagged query
%   falls back to solving Problem 7 (loss 0 by definition of l_int), an
%   unflagged one keeps the table loss.
%   Writes results/lut/riskRule/{risk.mat, risk.log}. Runs alongside the
%   Problem 6 chain (3 threads, no pool).
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
maxNumCompThreads(3);
out = fullfile(root, 'results', 'lut', 'riskRule'); if ~isfolder(out), mkdir(out); end
diary(fullfile(out, 'risk.log')); cleanup = onCleanup(@() diary('off'));
L = load(fullfile(root, 'results', 'lut', 'adaptive', 'tree.mat'), 'T'); T = L.T;
p = lifeParameters(); ref = propagateReference(p, p.tf);
sets = {'final3', 'final2'}; res = struct();
for s = 1:2
    S = load(fullfile(root, 'results', 'lut', sets{s}, 'tests.mat'), 'tests', 'D', 'st');
    n = numel(S.tests); if nargin >= 1 && ~isempty(nMax), n = min(n, nMax); end
    Z = struct('k', num2cell(1:n), 'Theta', NaN, 'loss', NaN, 'gap12', NaN, 'phaseSpread', NaN, ...
        'chiSpread', NaN, 'flag', false, 'ok', false);
    t0 = tic;
    for k = 1:n
        r = S.tests{k}; d = S.D(k);
        if ~isempty(r.error), continue, end
        d5q = r.d5/d.B0;
        z = treeRisk(T, d.Theta, d.psi0, d.rho, d5q);
        Z(k).Theta = rad2deg(d.Theta); Z(k).gap12 = z.gap12; Z(k).phaseSpread = z.phaseSpread;
        Z(k).chiSpread = z.chiSpread; Z(k).flag = z.flag; Z(k).ok = true;
        if s == 1
            Z(k).loss = r.loss.full;                       % seed 9 was scored on the final table
        else
            rs = RandStream('mt19937ar', 'Seed', 5000 + k);
            rc = randomPlacement(d.Theta, d.psi0, d.B0, d.B1, p, ref, rs);
            assert(abs(norm(rc.delta5) - r.d5) < 1e-6*max(1, r.d5), 'placement of test %d not reproduced', k);
            prob = p7SocpSetup(linearModel(rc.p, ref, S.st.N, S.st.Mc), rc, S.st.Fmax, []);
            q = treeQuery(T, d.Theta, d.psi0, d.rho, 'full', d5q);
            Z(k).loss = p7EvalAt(prob, rc.toPhiTau(q.dphi, p.tf), q.chi, S.st.opt)/r.J - 1;
        end
        if mod(k, 64) == 0, fprintf('  %s: %d/%d after %.1f min\n', sets{s}, k, n, toc(t0)/60); end
    end
    Z = Z([Z.ok]); l = [Z.loss]; f = [Z.flag]; fail = l >= 0.005;
    lp = l; lp(f) = 0;
    fprintf('[risk] %s: %d points; flagged %.1f %%; table l_int p99 %.3f %%, max %.3f %%, %d >= eps/2; caught %d/%d; unflagged max %.3f %%; pipeline p99 %.3f %%, max %.3f %%\n', ...
        sets{s}, numel(Z), 100*mean(f), 100*prctile(l, 99), 100*max(l), sum(fail), sum(fail & f), sum(fail), ...
        100*max(l(~f)), 100*prctile(lp, 99), 100*max(lp));
    res.(sets{s}) = Z;
end
save(fullfile(out, 'risk.mat'), 'res');
end
