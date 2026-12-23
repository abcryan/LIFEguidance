function stage7Guard(names)
%STAGE7GUARD Local-optimum guard for the free Problem 6 of Stage 7 (final
%   pass, plan of 2026-12-21). l_sur and l_tab are measured against the
%   best free Problem 6 found. stage7 warm-starts it from Problem 6F at the
%   Problem 7 optimum, and the corrective step of stage7Correct showed (on
%   target A) that this can end in a worse local optimum: the attitude-path
%   class of each spacecraft is fixed by the subproblems at the start phase
%   and the free Problem 6 cannot leave it. Here every case gets more
%   starts: Problem 6F at phiTau7 + o (chi of the Problem 7 landscape at
%   that phase), then the free Problem 6 from there, with
%     o = -20 deg * sign(dJ6F/dphiTau)         for every case (downhill);
%     o = +20 deg * sign(dJ6F/dphiTau) as well  for the 8 risk cases: the
%       four largest l_sur, and the four keep-out crossing cases whose
%       second Problem 7 landscape minimum is closest in cost to the first.
%   Risk cases run first. l_sur here uses the best Problem 6 known so far
%   (stage7Table and stage7Correct included). If results/lut/stage7/
%   guard_deadline.txt holds a time (yyyy-MM-dd HH:mm), no new case is
%   started after it (the remaining cases are reported as unguarded).
%   Cases with a stage7Table result but no current corrective step
%   (<name>_corr: first version only, _corr_v1, or the pure-table version
%   before treeRisk, _corr_tab) get stage7Correct first, so that the guard
%   compares against the best Problem 6 known.
%   Writes results/lut/stage7/<name>_guard.{mat,json,log}; resumable.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'stage7');
p = lifeParameters(); ref = propagateReference(p, p.tf); st = p7Settings(p);
C = stage7Cases(p, ref);
redo = {C(arrayfun(@(c) isfile(fullfile(out, [c.name '_table.mat'])) && ~isfile(fullfile(out, [c.name '_corr.mat'])), C)).name};
if ~isempty(redo), fprintf('[stage7G] corrective step first: %s\n', strjoin(redo, ', ')); stage7Correct(redo); end
[order, risk] = guardOrder(C, out);
if nargin >= 1 && ~isempty(names), order = order(ismember({C(order).name}, names)); end
fprintf('[stage7G] order: %s (risk: %s)\n', strjoin({C(order).name}, ', '), strjoin({C(risk).name}, ', '));
wr = @(a) mod(a + pi, 2*pi) - pi;
dl = NaT; fd = fullfile(out, 'guard_deadline.txt');
if isfile(fd), dl = datetime(strtrim(fileread(fd)), 'InputFormat', 'yyyy-MM-dd HH:mm'); end
for k = order
    cs = C(k);
    if ~isnat(dl) && datetime('now') > dl
        fprintf('[stage7G] deadline %s reached: %s and later cases not guarded\n', char(dl), cs.name); break
    end
    f = fullfile(out, [cs.name '_guard.mat']);
    if isfile(f), continue, end
    diary(fullfile(out, [cs.name '_guard.log']));
    fprintf('== Stage 7 guard %s  %s\n', cs.name, char(datetime('now')));
    try
        S = load(fullfile(out, [cs.name '.mat']), 'R', 'P7s'); R = S.R; P7 = S.P7s;
        rc = cs.rc;
        if isfield(R, 'sunMarginDeg') && R.sunMarginDeg ~= p.sun.marginDeg
            pc = p; pc.sun.marginDeg = R.sunMarginDeg; Cm = stage7Cases(pc, ref); rc = Cm(k).rc;
        end
        P7.prob = p7SocpSetup(linearModel(rc.p, ref, st.N, st.Mc), rc, st.Fmax);
        sg = sign(R.g(1)); if sg == 0, sg = 1; end
        off = -20*sg; if ismember(k, risk), off = [off, 20*sg]; end %#ok<AGROW>
        nS = numel(off);
        G = struct('name', cs.name, 'risk', ismember(k, risk), 'offsetDeg', off, 'J6F', NaN(1, nS), ...
            'J6', NaN(1, nS), 'phiTau6Deg', NaN(1, nS), 'chi6', NaN(1, nS), 'valid', false(1, nS));
        for j = 1:nS
            dphi = wr(P7.dphi + deg2rad(off(j)));
            [~, kk] = min(abs(wr(P7.land.dphi - dphi)));
            chi = P7.land.chi(kk);
            fprintf('[guard] start %d: Dphi %.1f deg (P7 %.1f), chi %.4f\n', j, rad2deg(dphi), rad2deg(P7.dphi), chi);
            try
                Fg = solveProblem6F(rc, ref, P7, rc.toPhiTau(dphi, p.tf), chi, struct('free', true));
                G.J6F(j) = Fg.sixF.J;
                if isfield(Fg, 'free') && Fg.free.success
                    G.J6(j) = Fg.free.J; G.phiTau6Deg(j) = rad2deg(Fg.free.phiTau); G.chi6(j) = Fg.free.chi;
                    G.valid(j) = all(Fg.free.val.accepted);
                end
            catch e
                fprintf('[guard] start %d failed: %s\n', j, e.message);
            end
        end
        G.J6known = bestKnown(out, cs.name);
        G.better = G.valid & G.J6 < G.J6known*(1 - 1e-3);    % > 0.1 % better than the best known before
        save(f, 'G');
        fid = fopen(fullfile(out, [cs.name '_guard.json']), 'w');
        fprintf(fid, '%s', jsonencode(G, 'PrettyPrint', true)); fclose(fid);
        fprintf('[stage7G] %s: best known J6 %.2f vs guard %s N s; better: %s\n', cs.name, G.J6known, ...
            mat2str(G.J6, 6), mat2str(G.better));
    catch e
        fprintf('[stage7G] %s FAILED: %s\n', cs.name, getReport(e, 'extended'));
    end
    diary('off');
end
end

function J = bestKnown(out, name)
% best valid Problem 6 cost known from stage7Table and stage7Correct
L = load(fullfile(out, [name '_table.mat']), 'U'); J = L.U.J6best;
for fc = {fullfile(out, [name '_corr.mat']), fullfile(out, [name '_corr_v1.mat'])}   % v1: first corrective step (6F only)
    if isfile(fc{1}), W = load(fc{1}, 'W'); W = W.W; if isfield(W, 'J6best'), J = min(J, W.J6best); end, end
end
end

function [order, risk] = guardOrder(C, out)
n = numel(C); lS = -inf(1, n); gap = inf(1, n); cr = [C.crosses];
for k = 1:n
    fT = fullfile(out, [C(k).name '_table.mat']);
    if ~isfile(fT), continue, end
    S = load(fullfile(out, [C(k).name '.mat']), 'R', 'P7s');
    lS(k) = S.R.J6F/bestKnown(out, C(k).name) - 1;
    m = S.P7s.minima;
    if numel(m.J) > 1, gap(k) = m.J(2)/m.J(1) - 1; end
end
have = find(isfinite(lS));
[~, o] = sort(lS(have), 'descend'); risk = have(o(1:min(4, numel(o))));
c = find(cr & isfinite(lS) & ~ismember(1:n, risk));
[~, o] = sort(gap(c)); risk = [risk, c(o(1:min(4, numel(o))))];
rest = have(~ismember(have, risk));
[~, o] = sort(lS(rest), 'descend');
order = [risk, rest(o)];
end
