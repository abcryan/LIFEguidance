function stage7Correct(names)
%STAGE7CORRECT Online certificate and one-step correction for Problem 6F
%   at the precomputed shared variables (final pass, plan of 2026-12-21).
%   Operational setting: only Problem 6F is solved, at the table values
%   x0 = (phiTau, chi). Its bound multipliers give the gradient
%   g = dJ6F/dx at x0 (solveProblem6F). With the curvature of the
%   Problem 7 cost at x0 as a proxy for that of Problem 6,
%       H6 ~ (J6F/J7) H7,   H7 from a quadratic fit of p7EvalAt on a
%       5 x 5 grid (phiTau +-2, +-4 deg; chi +-0.01, +-0.02),
%   the first-order loss estimate (Sec. 6.2; lossCertificate) is
%       lhat = 1/2 g' H6^-1 g / J6F(x0),
%   available without solving Problem 6. A case is flagged if
%   lhat > eps/2 (factor-2 margin to the budget eps); a flagged case gets
%   one corrective Problem 6F at x1 = x0 - H6^-1 g (step limited to
%   15 deg in phase, chi in [0, 1]). For a fair reference, the free
%   Problem 6 is also started from x1 (a further local-optimum guard): the
%   loss after correction is measured against the best Problem 6 found
%   over all starts, not against the corrected point itself.
%   x0 is the Problem 7 optimum (operational pipeline: Problem 7 is solved
%   online, median 3 s, then Problem 6F; the doc's estimate uses the Hessian
%   at the Problem 7 optimum). The table values are not used here: the local
%   certificate cannot see a better basin far away (on S069 the table phase
%   lay 29 deg off, between two basins; estimate 0.25 % against 1.65 %
%   observed, see <name>_corr_tab), and the table self-diagnosis treeRisk,
%   tuned on seed 9, caught only 1 of 4 failures on seed 8
%   (studies/lut/riskRule.m). treeRisk is still recorded (W.risk).
%   The estimate is compared with the observed loss on every case (no
%   false negatives is the acceptance criterion).
%   Writes results/lut/stage7/<name>_corr.{mat,json,log}; resumable.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'stage7');
p = lifeParameters(); ref = propagateReference(p, p.tf); st = p7Settings(p);
C = stage7Cases(p, ref);
L = load(fullfile(root, 'results', 'lut', 'adaptive', 'tree.mat'), 'T'); T = L.T;
if nargin < 1 || isempty(names), names = {C.name}; end
dp = [-4 -2 0 2 4]; dc = [-0.02 -0.01 0 0.01 0.02];
for k = 1:numel(C)
    cs = C(k);
    if ~ismember(cs.name, names), continue, end
    f0 = fullfile(out, [cs.name '.mat']); fT = fullfile(out, [cs.name '_table.mat']);
    f = fullfile(out, [cs.name '_corr.mat']);
    if ~isfile(fT) || isfile(f), continue, end
    diary(fullfile(out, [cs.name '_corr.log']));
    fprintf('== Stage 7 certificate/correction %s  %s\n', cs.name, char(datetime('now')));
    try
        S = load(f0, 'R', 'P7s'); R = S.R; P7 = S.P7s;
        Lu = load(fT, 'U'); U = Lu.U;
        rc = cs.rc; pc = p;
        if isfield(R, 'sunMarginDeg') && R.sunMarginDeg ~= p.sun.marginDeg
            pc.sun.marginDeg = R.sunMarginDeg; Cm = stage7Cases(pc, ref); rc = Cm(k).rc;
        end
        prob = p7SocpSetup(linearModel(rc.p, ref, st.N, st.Mc), rc, st.Fmax);
        P7.prob = prob;
        W = struct('name', cs.name);
        W.risk = treeRisk(T, rc.Theta, rc.psi0, rc.rho, norm(rc.delta5)/rc.B0);
        x0 = [R.phiTau7Deg, R.chi7]; g = R.g(:); J0 = R.J6F; W.at = 'P7 optimum';
        g = g(:).*[pi/180; 1];                 % per deg, per unit chi
        [A, B] = ndgrid(dp, dc); Jg = zeros(size(A));
        for m = 1:numel(A)
            Jg(m) = p7EvalAt(prob, deg2rad(x0(1) + A(m)), max(0, x0(2) + B(m)), st.opt);
        end
        ct = lossCertificate(dp, dc, Jg, g, J0, R.J7_50);
        H7 = ct.H7; dx = ct.dx; W.fitRes = ct.fitRes; W.H7pd = ct.pd;
        W.x0 = x0; W.g = g'; W.H7 = H7; W.J0 = J0;
        W.lhat = ct.lhat;
        W.lObs = J0/U.J6best - 1;              % observed loss of 6F at x0 (before this step)
        W.flag = W.lhat > st.eps/2;
        sc = min(1, 15/abs(dx(1))); dx = sc*dx;
        x1 = [x0(1) + dx(1), min(1, max(0, x0(2) + dx(2)))];
        W.x1 = x1; W.stepScale = sc;
        fprintf('[cert] at %s: x0 = (%.2f deg, %.4f), g = (%.3f N s/deg, %.2f N s), H7 eig %s (fit %.1e)\n', ...
            W.at, x0, g, mat2str(eig(H7)', 3), W.fitRes);
        fprintf('[cert] estimate %.3f %%, observed %.3f %%, flagged %d; Newton step (%.2f deg, %.4f)\n', ...
            100*W.lhat, 100*W.lObs, W.flag, dx);
        W.Jc = NaN; W.lCorr = NaN;
        if W.flag
            Fc = solveProblem6F(rc, ref, P7, deg2rad(x1(1)), x1(2), struct('free', true));
            W.Jc = Fc.sixF.J; W.valC = Fc.sixF.val; W.gC = Fc.sixF.g;
            W.J6free = NaN;
            if isfield(Fc, 'free') && Fc.free.success && all(Fc.free.val.accepted)
                W.J6free = Fc.free.J; W.phiTau6Deg = rad2deg(Fc.free.phiTau); W.chi6 = Fc.free.chi;
            end
            W.J6best = min([U.J6best, W.Jc, W.J6free], [], 'omitnan');
            W.lCorr = W.Jc/W.J6best - 1;
            fprintf('[corr] 6F at x1: J %.4f N s (before %.4f), free P6 from x1 %.4f; loss %.3f %% (before %.3f %%), validated %d\n', ...
                W.Jc, J0, W.J6free, 100*W.lCorr, 100*(J0/W.J6best - 1), all(W.valC.accepted));
        end
        save(f, 'W');
        fid = fopen(fullfile(out, [cs.name '_corr.json']), 'w');
        fprintf(fid, '%s', jsonencode(rmfield(W, intersect(fieldnames(W), {'valC'})), 'PrettyPrint', true)); fclose(fid);
    catch e
        fprintf('[stage7C] %s FAILED: %s\n', cs.name, getReport(e, 'extended'));
    end
    diary('off');
end
end
