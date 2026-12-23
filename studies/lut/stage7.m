function stage7(names, sunMarginDeg)
%STAGE7 Validation of the translation-only surrogate against the full
%   attitude x translation problem (Sec. 6.4, Stage 7) on six
%   reconfigurations (user decision): the benchmark (Theta 160 deg, slew
%   through the anti-Sun keep-out), targets A (88 deg) and B (48 deg) of
%   Sec. 5.1 (inside the band), and three canonical table points at
%   Theta 15, 40, 120 deg with different psi0 and rho (the 120 deg slew
%   crosses the keep-out). Per case:
%   1. Problem 7 optimum at N = 50 (p7Optimum, as the tables) and its cost
%      at N = 400 with chi re-optimized at the same phase (fair Pi_att);
%   2. Problem 6F at the exact Problem 7 optimum (l_sur, gradient g);
%   3. free Problem 6 warm-started from 2 (J6*, phiTau6*, chi6*);
%   all via solveProblem6F, validated (arrival gates, Sun angle, exact
%   separation minima of all ten pairs).
%   With results/lut/stage7/skip_p7fine.flag present, step 1's N = 400
%   cost is left to stage7Fine (run alongside; R.J7_400 = NaN here).
%   Resumable: a case whose results/lut/stage7/<name>.mat exists is
%   skipped. stage7({'bench'}) runs one case. sunMarginDeg: back-off of the
%   Sun band in the NLP [deg] (default p.sun.marginDeg = 0.05; larger where
%   the propagated Sun angle dips between collocation points). 6F at the table values runs
%   later (stage7Table) where they differ from the Problem 7 optimum.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'stage7');
if ~isfolder(out), mkdir(out); end
p = lifeParameters();
if nargin >= 2 && ~isempty(sunMarginDeg), p.sun.marginDeg = sunMarginDeg; end
ref = propagateReference(p, p.tf);
st = p7Settings(p);
C = stage7Cases(p, ref);
if nargin < 1 || isempty(names), names = {C.name}; end
for k = 1:numel(C)
    cs = C(k);
    if ~ismember(cs.name, names), continue, end
    f = fullfile(out, [cs.name '.mat']);
    if isfile(f), fprintf('[stage7] %s exists, skipped\n', cs.name); continue, end
    diary(fullfile(out, [cs.name '.log']));
    fprintf('== Stage 7 case %s (%s)  %s; Sun margin %.2f deg\n', cs.name, cs.label, char(datetime('now')), p.sun.marginDeg);
    try
        rc = cs.rc;
        fprintf('Theta %.2f deg, psi0 %.2f deg, rho %.3f, B0 %.1f m, B1 %.1f m, |delta5| %.1f m\n', ...
            rad2deg(rc.Theta), rad2deg(rc.psi0), rc.rho, rc.B0, rc.B1, norm(rc.delta5));
        % 1. Problem 7
        P7 = p7Optimum(rc, ref, st, p);
        fprintf('[P7] N = %d: J %.4f N s, phiTau %.3f deg, dphi %.3f deg, chi %.4f (%.1f s), verified %d\n', ...
            st.N, P7.J, rad2deg(P7.phiTau), rad2deg(P7.dphi), P7.chi, P7.time, P7.ver.pass);
        fprintf('[P7] landscape minima: %s\n', strjoin(arrayfun(@(d, j) sprintf('%.0f deg %.2f', ...
            rad2deg(d), j), P7.minima.dphi, P7.minima.J, 'UniformOutput', false), ', '));
        if isfile(fullfile(out, 'skip_p7fine.flag'))   % N = 400 cost computed alongside by stage7Fine
            P7.J400 = struct('J', NaN, 'chi', NaN, 'nc', 0);
            fprintf('[P7] N = 400 cost deferred to stage7Fine\n');
        else
            P7.J400 = p7Fine(rc, ref, st, p, P7.phiTau);
            fprintf('[P7] N = 400 at the same phase (chi free): J %.4f N s, chi %.4f\n', P7.J400.J, P7.J400.chi);
        end
        % 2./3. Problem 6F at the Problem 7 optimum, free Problem 6
        F = solveProblem6F(rc, ref, P7, P7.phiTau, P7.chi, struct('free', true));
        P7s = rmfield(P7, {'prob'});
        save(f, 'F', 'P7s', '-v7.3');
        R = summarizeCase(cs, rc, P7, F, p);
        save(f, 'R', '-append');
        fid = fopen(fullfile(out, [cs.name '.json']), 'w');
        fprintf(fid, '%s', jsonencode(R, 'PrettyPrint', true)); fclose(fid);
        fprintf('[stage7] %s: J7(400) %.2f, J6F %.2f, J6 %.2f N s; l_sur %.3f %%, Pi_att %.2f %%\n', ...
            cs.name, R.J7_400, R.J6F, R.J6, 100*R.lSur, 100*R.PiAttRel);
    catch e
        fprintf('[stage7] %s FAILED: %s\n', cs.name, getReport(e, 'extended'));
    end
    diary('off');
end
end

function R = summarizeCase(cs, rc, P7, F, p)
wr = @(a) mod(a + pi, 2*pi) - pi;
R = struct('name', cs.name, 'label', cs.label, 'ThetaDeg', rad2deg(rc.Theta), ...
    'psi0Deg', rad2deg(rc.psi0), 'rho', rc.rho, 'B0', rc.B0, 'B1', rc.B1, ...
    'crossesKeepOut', cs.crosses, 'd5', norm(rc.delta5));
R.J7_50 = P7.J; R.J7_400 = P7.J400.J;
R.phiTau7Deg = rad2deg(P7.phiTau); R.dphi7Deg = rad2deg(P7.dphi); R.chi7 = P7.chi;
R.J6F = F.sixF.J; R.J6F_i = F.sixF.Ji; R.g = F.sixF.g;
R.J6 = NaN; R.phiTau6Deg = NaN; R.chi6 = NaN; R.J6_i = NaN(1, 5);
if isfield(F, 'free') && F.free.success
    R.J6 = F.free.J; R.J6_i = F.free.Ji; R.phiTau6Deg = rad2deg(F.free.phiTau); R.chi6 = F.free.chi;
end
J6 = min(R.J6, R.J6F);                     % free P6 can only improve on 6F
R.lSur = R.J6F/J6 - 1;
R.PiAtt = J6 - R.J7_400; R.PiAttRel = R.PiAtt/J6;
R.dPhiDeg = rad2deg(wr(deg2rad(R.phiTau6Deg - R.phiTau7Deg))); R.dChi = R.chi6 - R.chi7;
R.val6F = F.sixF.val; if isfield(F, 'free'), R.valFree = F.free.val; end
R.status6F = F.sixF.status; if isfield(F, 'free'), R.statusFree = F.free.status; end
R.time6F_min = F.sixF.time_s/60; if isfield(F, 'free'), R.timeFree_min = F.free.time_s/60; end
R.pairs = F.pairs; R.continuation = F.continuation;
R.tf = p.tf; R.sunMarginDeg = p.sun.marginDeg;
end

function o = p7Fine(rc, ref, st, p, phi)
% Problem 7 at N = 400 at a fixed phase, chi free (collision SCP if needed)
lm = linearModel(rc.p, ref, 400, 1);
prob = p7SocpSetup(lm, rc, st.Fmax);
s = p7SocpSolve(prob, phi, NaN);
o = struct('J', s.J, 'chi', s.chi, 'nc', 0);
if s.flag > 0
    sc = p7Scp(prob, phi, s, st.opt);
    if sc.nc > 0, o.J = sc.J; o.chi = sc.best.chi; o.nc = sc.nc; end
end
end
