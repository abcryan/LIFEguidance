function stage7Table(names)
%STAGE7TABLE Second part of Stage 7 (Sec. 6.4; plan of 2026-12-18, S4
%   steps 4-5), after stage7 and the adaptive table:
%   4. the table values (Delta phi, chi) of every case (treeQuery on
%      results/lut/adaptive/tree.mat) and their Problem 7 loss l_int; where
%      they differ from the Problem 7 optimum by more than 1 deg or 0.005,
%      Problem 6F at the table values (l_tab = J6F(table)/J6best - 1);
%      otherwise l_tab = l_sur (stated as such);
%   5. local-optimum guard: where the Problem 7 landscape has a second
%      local minimum within 2 % of the best, Problem 6F + free Problem 6
%      from that phase (and its landscape chi); J6best is the best free
%      Problem 6 cost over both starts.
%   Writes results/lut/stage7/<name>_table.{mat,json,log}; resumable.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'stage7');
p = lifeParameters();
ref = propagateReference(p, p.tf);
st = p7Settings(p);
C = stage7Cases(p, ref);
L = load(fullfile(root, 'results', 'lut', 'adaptive', 'tree.mat'), 'T'); T = L.T;
if nargin < 1 || isempty(names), names = {C.name}; end
wr = @(a) mod(a + pi, 2*pi) - pi;
for k = 1:numel(C)
    cs = C(k);
    if ~ismember(cs.name, names), continue, end
    f0 = fullfile(out, [cs.name '.mat']); f = fullfile(out, [cs.name '_table.mat']);
    if ~isfile(f0) || isfile(f), continue, end
    S = load(f0, 'R', 'P7s');
    if ~isfield(S, 'R'), continue, end
    % Sun angle dipping between collocation points (validation gate
    % unchanged): re-solve the case with a larger NLP back-off, keep the old
    if ~svOk(S.R)
        fOld = fullfile(out, sprintf('%s_margin%03d.mat', cs.name, round(100*marginOf(S.R))));
        movefile(f0, fOld);
        fprintf('[stage7T] %s failed the Sun validation; re-solving with a 0.2 deg margin (old: %s)\n', cs.name, fOld);
        stage7({cs.name}, 0.2);
        S = load(f0, 'R', 'P7s');
        if ~svOk(S.R), fprintf('[stage7T] %s still fails the validation at 0.2 deg\n', cs.name); end
    end
    diary(fullfile(out, [cs.name '_table.log']));
    fprintf('== Stage 7 table/guard %s  %s\n', cs.name, char(datetime('now')));
    try
        rc = cs.rc; R = S.R; P7 = S.P7s;
        if marginOf(R) ~= p.sun.marginDeg      % the case was solved with a larger Sun back-off
            pm = p; pm.sun.marginDeg = marginOf(R); Cm = stage7Cases(pm, ref); rc = Cm(k).rc;
        end
        U = struct('name', cs.name);
        % 4. table values
        q = treeQuery(T, rc.Theta, rc.psi0, rc.rho, 'full', norm(rc.delta5)/rc.B0);
        phT = rc.toPhiTau(q.dphi, p.tf);
        prob = p7SocpSetup(linearModel(rc.p, ref, st.N, st.Mc), rc, st.Fmax);
        P7.prob = prob;                          % solveProblem6F needs the check times (not saved by stage7)
        U.dphiTabDeg = rad2deg(q.dphi); U.chiTab = q.chi;
        U.lint = p7EvalAt(prob, phT, q.chi, st.opt)/R.J7_50 - 1;
        U.dPhiTabDeg = rad2deg(wr(phT - P7.phiTau)); U.dChiTab = q.chi - P7.chi;
        fprintf('[table] Dphi %.2f deg (P7 %.2f), chi %.4f (P7 %.4f); l_int %.3f %%\n', U.dphiTabDeg, ...
            rad2deg(P7.dphi), q.chi, P7.chi, 100*U.lint);
        U.solved6Ftab = abs(U.dPhiTabDeg) > 1 || abs(U.dChiTab) > 0.005;
        U.J6Ftab = NaN;
        if U.solved6Ftab
            Ft = solveProblem6F(rc, ref, P7, phT, q.chi, struct('free', false));
            U.J6Ftab = Ft.sixF.J; U.val6Ftab = Ft.sixF.val;
            U.gTab = Ft.sixF.g;                  % [dJ/dphiTau per rad, dJ/dchi] at the table values (stage7Correct)
        end
        % 5. second Problem 7 minimum within 2 %
        m = P7.minima; U.J6alt = NaN; U.altDphiDeg = NaN;
        if numel(m.J) > 1 && m.J(2)/m.J(1) - 1 < 0.02
            [~, kk] = min(abs(wr(P7.land.dphi - m.dphi(2))));
            phA = rc.toPhiTau(m.dphi(2), p.tf); chA = P7.land.chi(kk);
            fprintf('[guard] second minimum at %.0f deg (+%.2f %%): Problem 6 from there\n', ...
                rad2deg(m.dphi(2)), 100*(m.J(2)/m.J(1) - 1));
            Fa = solveProblem6F(rc, ref, P7, phA, chA, struct('free', true));
            U.altDphiDeg = rad2deg(m.dphi(2)); U.J6Falt = Fa.sixF.J;
            if isfield(Fa, 'free') && Fa.free.success
                U.J6alt = Fa.free.J; U.phiTau6altDeg = rad2deg(Fa.free.phiTau); U.chi6alt = Fa.free.chi;
                U.valAlt = Fa.free.val;
            end
        end
        U.J6best = min([R.J6, R.J6F, U.J6alt, U.J6Ftab], [], 'omitnan');
        U.lSur = R.J6F/U.J6best - 1;
        if U.solved6Ftab, U.lTab = U.J6Ftab/U.J6best - 1; else, U.lTab = U.lSur; end
        U.PiAttRel = (U.J6best - R.J7_400)/U.J6best;
        save(f, 'U');
        fid = fopen(fullfile(out, [cs.name '_table.json']), 'w');
        fprintf(fid, '%s', jsonencode(rmfieldIf(U, {'val6Ftab', 'valAlt'}), 'PrettyPrint', true)); fclose(fid);
        fprintf('[stage7T] %s: l_int %.3f %%, l_tab %.3f %% (6F at table values: %d), l_sur %.3f %%, J6best %.2f N s\n', ...
            cs.name, 100*U.lint, 100*U.lTab, U.solved6Ftab, 100*U.lSur, U.J6best);
    catch e
        fprintf('[stage7T] %s FAILED: %s\n', cs.name, getReport(e, 'extended'));
    end
    diary('off');
end
end

function ok = svOk(R)
ok = all(R.val6F.accepted) && (~isfield(R, 'valFree') || all(R.valFree.accepted));
end

function s = rmfieldIf(s, f)
s = rmfield(s, intersect(fieldnames(s), f));
end

function m = marginOf(R)
m = 0.05;
if isfield(R, 'sunMarginDeg'), m = R.sunMarginDeg; end
end
