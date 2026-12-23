function splitLoss()
%SPLITLOSS Splits l_int of the 12 worst test points (production) into the
%   phase part (table phase, optimal chi) and the chi part (optimal phase,
%   table chi); writes results/lut/production/worstSplit.json.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
p = lifeParameters(); ref = propagateReference(p, p.tf);
out = fullfile(root, 'results/lut/production');
L = load(fullfile(out, 'tests.mat')); D = L.D; R = [L.tests{:}];
S = load(fullfile(out, 'tables.mat'), 'st', 'T'); T = S.T; st = S.st; opt = st.opt;
lc = [R.lintCol]; [~, o] = sort(lc, 'descend'); o = o(1:12);
rows = [];
fprintf('  k   Theta   psi0    rho    B0 |  l_int  l_dphi  l_chi | dDphi[deg] chi_tab chi*\n');
for k = o
    d = D(k); r = R(k);
    rs = RandStream('mt19937ar', 'Seed', 1000 + k);
    rcA = randomPlacement(d.Theta, d.psi0, d.B0, d.B1, p, ref, rs);
    probA = p7SocpSetup(linearModel(rcA.p, ref, st.N, st.Mc), rcA, st.Fmax);
    phT = rcA.toPhiTau(r.q.dphiCol, p.tf); phS = rcA.toPhiTau(r.A.dphi, p.tf);
    lPh = evalAt(probA, phT, r.A.chi, opt)/r.A.J - 1;
    lCh = evalAt(probA, phS, r.q.chiCol, opt)/r.A.J - 1;
    dd = rad2deg(angle(exp(1i*(r.q.dphiCol - r.A.dphi))));
    fprintf('%3d %7.1f %6.1f %6.2f %5.1f | %6.4f %6.4f %6.4f | %8.2f %7.3f %6.3f\n', k, rad2deg(d.Theta), ...
        rad2deg(d.psi0), d.rho, d.B0, lc(k), lPh, lCh, dd, r.q.chiCol, r.A.chi);
    rows = [rows; struct('k', k, 'ThetaDeg', rad2deg(d.Theta), 'psi0Deg', rad2deg(d.psi0), 'rho', d.rho, ...
        'B0', d.B0, 'lint', lc(k), 'lPhaseOnly', lPh, 'lChiOnly', lCh, 'dDphiDeg', dd, ...
        'chiTable', r.q.chiCol, 'chiOpt', r.A.chi)]; %#ok<AGROW>
end
fid = fopen(fullfile(out, 'worstSplit.json'), 'w'); fprintf(fid, '%s', jsonencode(rows, 'PrettyPrint', true)); fclose(fid);
end

function J = evalAt(prob, phi, chi, opt)
s = p7SocpSolve(prob, phi, chi); J = s.J;
if s.flag > 0
    o = opt; o.chiFix = chi; sc = p7Scp(prob, phi, s, o);
    if sc.nc > 0, J = sc.J; end
end
end
