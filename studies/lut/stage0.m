function stage0()
%STAGE0 Remaining model checks of Problem 7 (Sec. 6.4, Stage 0; plan of
%   2026-12-18), serial:
%   1. mesh: J7 of the benchmark at its optimum phase for N = 50, 100,
%      200, 400 (collision SCP, chi free; Mc = 5, Mc = 1 at N = 400);
%   2. tau* = tf: J7* (landscape + golden) at tau = 0.8, 0.9, 1.0 tf for
%      four reconfigurations; J7* must decrease with tau;
%   3. 1-D offset: the collision-free SOCP with a free 3-D formation-
%      centre offset delta (chi along delta5 in [-1, 2] plus two free
%      components normal to delta5) vs chi in [0, 1], at the best of the 36
%      grid phases of each problem; relative cost gain and the normal part;
%   4. epoch: canonical placements started a quarter halo period later
%      (shiftEpoch); loss of the epoch-0 optimum (Dphi, chi) in the shifted
%      problem, which must stay below eps/10.
%   Writes results/lut/stage0/{stage0.log, stage0.mat, stage0.json}.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'stage0');
if ~isfolder(out), mkdir(out); end
diary(fullfile(out, 'stage0.log')); cleanup = onCleanup(@() diary('off'));
p = lifeParameters();
ref = propagateReference(p, p.tf);
st = p7Settings(p);
C = stage7Cases(p, ref);
R = struct();
fprintf('== Stage 0 checks  %s\n', char(datetime('now')));

%% 1. mesh
bench = C(strcmp({C.name}, 'bench')).rc;
o50 = p7Optimum(bench, ref, st, p);
Ns = [50 100 200 400]; Jm = zeros(size(Ns)); chim = Jm; tm = Jm;
for k = 1:numel(Ns)
    t = tic;
    Mc = st.Mc; if Ns(k) >= 400, Mc = 1; end   % as stage7 (p7Fine): Mc = 5 at N = 400 takes > 20 min
    lm = linearModel(bench.p, ref, Ns(k), Mc);
    prob = p7SocpSetup(lm, bench, st.Fmax);
    s = p7SocpSolve(prob, o50.phiTau);
    sc = p7Scp(prob, o50.phiTau, s, st.opt);
    Jm(k) = sc.J; chim(k) = sc.best.chi; tm(k) = toc(t);
    fprintf('[mesh] N %3d: J %.4f N s, chi %.4f, %.1f s\n', Ns(k), Jm(k), chim(k), tm(k));
end
R.mesh = struct('N', Ns, 'J', Jm, 'chi', chim, 'time', tm, 'relToN400', Jm/Jm(end) - 1);

%% 2. tau
names = {'bench', 'A', 'T40', 'T120'}; fr = [0.8 0.9 1.0];
Jt = zeros(numel(names), numel(fr));
for a = 1:numel(names)
    rc0 = C(strcmp({C.name}, names{a})).rc;
    for b = 1:numel(fr)
        pt = p; pt.tf = fr(b)*p.tf;
        rc = rc0; rc.p.tf = pt.tf;
        o = p7Optimum(rc, ref, st, pt);
        Jt(a, b) = o.J;
    end
    fprintf('[tau] %-5s J7*(0.8, 0.9, 1.0 tf) = %s N s\n', names{a}, mat2str(Jt(a,:), 6));
end
R.tau = struct('names', {names}, 'frac', fr, 'J', Jt, 'decreasing', all(diff(Jt, 1, 2) < 0, 2)');

%% 3. free 3-D offset (collision-free)
R.offset = struct('name', {}, 'J1', {}, 'J3', {}, 'gain', {}, 'chi', {}, 'chi3', {}, 'dNormal', {}, 'd5', {});
for a = 1:numel(C)
    rc = C(a).rc;
    lm = linearModel(rc.p, ref, st.N, st.Mc);
    prob = p7SocpSetup(lm, rc, st.Fmax);
    phis = rc.toPhiTau(st.grid.dphi, p.tf);
    J1 = inf; k1 = 1;
    for k = 1:numel(phis)
        s = p7SocpSolve(prob, phis(k));
        if s.J < J1, J1 = s.J; k1 = k; s1 = s; end
    end
    [p3, E] = offsetProblem(prob, rc.delta5);
    best3 = inf;
    for k = mod(k1 + (-2:2) - 1, numel(phis)) + 1      % the best phase and its neighbours
        s = p7SocpSolve(p3, phis(k));
        if s.J < best3, best3 = s.J; s3 = s; end
    end
    dN = norm(E*s3.x(end-1:end));
    R.offset(end + 1) = struct('name', C(a).name, 'J1', J1, 'J3', best3, 'gain', 1 - best3/J1, ...
        'chi', s1.chi, 'chi3', s3.chi, 'dNormal', dN, 'd5', norm(rc.delta5));
    fprintf('[offset] %-5s |delta5| %6.1f m: J(chi) %.3f, J(3-D) %.3f N s (gain %.3f %%), chi %.4f -> %.4f, normal %.2f m\n', ...
        C(a).name, norm(rc.delta5), J1, best3, 100*(1 - best3/J1), s1.chi, s3.chi, dN);
end

%% 4. epoch
pe = shiftEpoch(p, p.haloPeriodDays*86400/4);
refE = propagateReference(pe, pe.tf);
cases = [15 90 50 25; 40 30 30 60; 120 135 40 60; 160 75 25 80];   % Theta, psi0 [deg], B0, B1
R.epoch = struct('Theta', {}, 'psi0', {}, 'J0', {}, 'JE', {}, 'JEat0', {}, 'loss', {}, 'dDphi', {}, 'dChi', {});
for a = 1:size(cases, 1)
    c = cases(a, :);
    rc0 = canonicalPlacement(deg2rad(c(1)), deg2rad(c(2)), c(3), c(4), p, ref);
    rcE = canonicalPlacement(deg2rad(c(1)), deg2rad(c(2)), c(3), c(4), pe, refE);
    o0 = p7Optimum(rc0, ref, st, p);
    oE = p7Optimum(rcE, refE, st, pe);
    JEat0 = p7EvalAt(oE.prob, rcE.toPhiTau(o0.dphi, pe.tf), o0.chi, st.opt);
    loss = JEat0/oE.J - 1;
    R.epoch(end + 1) = struct('Theta', c(1), 'psi0', c(2), 'J0', o0.J, 'JE', oE.J, 'JEat0', JEat0, ...
        'loss', loss, 'dDphi', rad2deg(angle(exp(1i*(oE.dphi - o0.dphi)))), 'dChi', oE.chi - o0.chi);
    fprintf('[epoch] Theta %3d psi0 %3d: J* %.3f -> %.3f N s, Dphi* %+.2f deg, chi* %+.4f, loss %.4f %% (%s)\n', ...
        c(1), c(2), o0.J, oE.J, R.epoch(end).dDphi, R.epoch(end).dChi, 100*loss, ...
        passStr(loss < st.eps/10));
end
save(fullfile(out, 'stage0.mat'), 'R');
fid = fopen(fullfile(out, 'stage0.json'), 'w'); fprintf(fid, '%s', jsonencode(R, 'PrettyPrint', true)); fclose(fid);
fprintf('== done  %s\n', char(datetime('now')));
end

function [q, E] = offsetProblem(prob, d5)
% the SOCP with two extra variables: offset components along the unit
% vectors E (3 x 2) normal to delta5 (|.| <= 200 m); chi in [-1, 2]
u = d5/norm(d5);
E = null(u');
nS = prob.nS; D = prob.D;
cols = zeros(6*nS, 2);
for j = 1:2, cols(:, j) = repmat(-D.*[E(:, j); zeros(3, 1)], nS, 1); end
q = prob;
q.Aeq = [prob.Aeq, sparse(cols)];
q.nq = full(sqrt(sum(q.Aeq.^2, 2))); q.AeqS = q.Aeq./q.nq;
q.fobj = [prob.fobj; 0; 0]; q.fobjS = [prob.fobjS; 0; 0];
q.lb = [prob.lb; -200; -200]; q.ub = [prob.ub; 200; 200];
q.lb(prob.iChi) = -1; q.ub(prob.iChi) = 2;
q.nv = prob.nv + 2;
for k = 1:numel(q.socs)
    q.socs(k).A = [q.socs(k).A, sparse(3, 2)];
    q.socs(k).d = [q.socs(k).d; 0; 0];
end
q.Ppos = prob.Ppos;     % positions use f only
end

function s = passStr(ok)
if ok, s = 'PASS'; else, s = 'FAIL'; end
end
