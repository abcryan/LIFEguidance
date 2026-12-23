function F = solveProblem6F(rc, ref, P7, phiFix, chiFix, opt)
%SOLVEPROBLEM6F Problem 6F (Sec. 6.2: Problem 6 with the arrival phase and
%   the centre offset prescribed) and, optionally, the free Problem 6
%   warm-started from it, for an arbitrary reconfiguration rc
%   (reconfiguration / canonicalPlacement). Sec. 6.5 initialization,
%   generalized from the benchmark-only warm start of stage0b:
%   1. Subproblems: every spacecraft as a single-spacecraft problem at
%      (tf, phiFix, chiFix) without collision avoidance, from the three
%      attitude guesses of initialGuess (via = -1, 0, +1; 0 is the direct
%      slerp, needed for small slews), on the pool; the best is kept
%      (attitude-path class per spacecraft, as in the Problem 4 sweep).
%   2. Joint NLP (buildFleetOcp with collision rows and chi) on the pairs
%      that come within dmin + opt.pairBand (50 m) in the Problem 7
%      solution P7 (p7Optimum) or in the assembled start. Each crossing
%      pair of the start (closer than dmin + margin) is displaced along
%      +-z_* (problem5Solve) with the passing side of the Problem 7
%      solution at the time of closest approach. CHOICE: the other side
%      combinations are tried only if this start fails (each joint solve
%      takes 10-20 min); last fallback: continuation dmin = 5, 10, 15, 20.
%   3. opt.free: Problem 6 with phiTau and chi free (tau free throughout),
%      from the 6F solution, on the same compiled NLP (bounds only).
%   4. Validation (validateFleet, problem 6) of every solution and the
%      exact separation minima of all ten pairs on the propagated paths.
%   phiFix: arrival phase in the target pointing frame of rc.p [rad].
%   Returns F.sixF and F.free (J, Ji, phiTau, chi, tau, status, gradient
%   g = [dJ/dphiTau, dJ/dchi] from the bound multipliers, validation),
%   the subproblem table and the start log.
if nargin < 6, opt = struct(); end
opt = withDefaults(opt, struct('free', true, 'pairBand', 50, 'vias', [-1 0 1]));
p = rc.p;
cp = p.collision; dmin = cp.dmin; mg = cp.margin;
nS = numel(p.fleet.point); all10 = nchoosek(1:nS, 2);
delta5 = centreLine(p);
p.centreOffset = chiFix*delta5;
F.phiFix = phiFix; F.chiFix = chiFix; F.delta5 = delta5;

%% 1. Subproblems on the pool
tS = tic;
cont = continuationOptions();
pc = p; pc.ocp.ipopt.print_level = 0;
pool = fleetPool(pc);
C = parallel.pool.Constant(@() buildOcp(pc, ref, 3, true, true));
nV = numel(opt.vias); jobs = zeros(0, 2);
for i = 1:nS
    for v = opt.vias
        jobs(end + 1, :) = [i v]; %#ok<AGROW>
        Fs(size(jobs, 1)) = parfeval(pool, @fleetWorker, 1, C, pc, ref, i, phiFix, p.tf, ...
            struct('phi', phiFix, 'via', v)); %#ok<AGROW>
    end
end
R = fetchOutputs(Fs, 'UniformOutput', false);
clear C
delete(pool);
subs = cell(1, nS); tab = zeros(nS, nV);
for i = 1:nS
    rows = find(jobs(:, 1) == i);
    Ji = inf(1, nV);
    for m = 1:nV
        r = R{rows(m)};
        if r.success, Ji(m) = r.J; end
    end
    tab(i, :) = Ji;
    [Jb, mb] = min(Ji);
    if ~isfinite(Jb)                      % none converged: keep the least bad
        Jall = cellfun(@(r) r.J, R(rows)); [~, mb] = min(Jall);
    end
    subs{i} = R{rows(mb)};
end
F.sub = struct('vias', opt.vias, 'J', tab, 'time_s', toc(tS));
fprintf('[6F] subproblems (vias %s) in %.1f min; best J_i %s N s\n', mat2str(opt.vias), ...
    toc(tS)/60, mat2str(min(tab, [], 2)', 6));

%% 2. Joint NLP
tB = tic;
sepP7 = pairMinimaP7(P7, all10);
c = ocpFunctions(p, ref, true);
[sepStart, kMin] = pairMinimaSubs(c, subs, p, all10);
pairs = all10(sepP7 < dmin + opt.pairBand | sepStart < dmin + opt.pairBand, :);
cross = find(sepStart < dmin + mg);
crossPairs = all10(cross, :);
fo = buildFleetOcp(p, ref, cont, pairs, true);
fo = setCollision(fo, dmin, mg);
w0 = assemble(fo, subs, phiFix, chiFix);
F.buildTime = toc(tB);
F.pairs = pairs; F.sepP7 = sepP7'; F.sepStart = sepStart';
% passing sides from the Problem 7 solution at the start's closest approach
sides7 = ones(1, numel(cross));
for m = 1:numel(cross)
    tc = kMin(cross(m));
    d7 = p7Relative(P7, all10(cross(m), :), tc);
    if abs(d7(3)) > 1e-6, sides7(m) = sign(d7(3)); end
end
F.crossing = crossPairs; F.sides7 = sides7;
fprintf('[6F] joint NLP: %d variables, %d collision rows on pairs %s (built %.1f s); crossing %s, P7 sides %s\n', ...
    fo.nW, numel(fo.iCol), mat2str(pairs), F.buildTime, mat2str(crossPairs), mat2str(sides7));
fx = fo;
fx.lbx(2) = phiFix/pi; fx.ubx(2) = phiFix/pi;
fx.lbx(fo.iChi) = chiFix; fx.ubx(fo.iChi) = chiFix;
nc = numel(cross);
combos = 1 - 2*(dec2bin(0:2^nc - 1, max(nc, 1)) - '0'); combos = combos(:, 1:nc);
if nc > 0
    combos = [sides7; combos(~ismember(combos, sides7, 'rows'), :)];
end
F.starts = struct('sides', {}, 'J', {}, 'status', {}, 'iter', {}, 'time_s', {});
best = [];
for k = 1:max(1, size(combos, 1))
    if nc > 0
        r = problem5Solve(fx, p, w0, dmin, combos(k, :), crossPairs);
        sd = combos(k, :);
    else
        r = problem5Solve(fx, p, w0, dmin); sd = [];
    end
    in = r.info;
    F.starts(end + 1) = struct('sides', sd, 'J', in.J, 'status', in.status, 'iter', in.iter, ...
        'time_s', in.wallTime);
    fprintf('[6F] start %d (sides %s): J %.4f N s, %s (%d it., %.1f min)\n', k, mat2str(sd), ...
        in.J, in.status, in.iter, in.wallTime/60);
    if in.success, best = r; break, end
end
F.continuation = false;
if isempty(best)
    steps = unique([5:5:dmin, dmin]);
    fprintf('[6F] no start converged; continuation in dmin %s\n', mat2str(steps));
    rc5 = problem5Solve(fx, p, w0, steps);
    F.continuation = true;
    F.starts(end + 1) = struct('sides', [], 'J', rc5(end).info.J, 'status', rc5(end).info.status, ...
        'iter', sum(arrayfun(@(r) r.info.iter, rc5)), 'time_s', sum(arrayfun(@(r) r.info.wallTime, rc5)));
    if rc5(end).info.success, best = rc5(end); end
end
if isempty(best)
    error('LIFE:no6F', 'Problem 6F did not converge.');
end
sx = best.sols; ix = best.info;
F.sixF = summary(ix, p);
F.sixF.g = [-p.ocp.Jscale*ix.lamX(2)/pi, ix.dJdchi];   % [N s/rad, N s]
fprintf('[6F] J6F %.4f N s (J_i %s), g = [%.3f N s/deg, %.3f N s]\n', ix.J, mat2str(ix.Ji, 6), ...
    F.sixF.g(1)*pi/180, F.sixF.g(2));

%% 3. Free Problem 6 from the 6F solution
sf = []; inf6 = [];
if opt.free
    ff = fo;
    ff.lbx(2) = phiFix/pi - 0.5; ff.ubx(2) = phiFix/pi + 0.5;     % +-90 deg window, periodic cost
    ff.lbx(fo.iChi) = 0; ff.ubx(fo.iChi) = 1;
    ff = setCollision(ff, dmin, mg);
    [sf, inf6] = solveFleetOcp(ff, fo.solver, ix.x, [], p);
    F.free = summary(inf6, p);
    fprintf('[P6] free: J6 %.4f N s at phiTau %.3f deg, chi %.4f (J_i %s), %s (%d it., %.1f min)\n', ...
        inf6.J, rad2deg(inf6.phiTau), inf6.chi, mat2str(inf6.Ji, 6), inf6.status, inf6.iter, inf6.wallTime/60);
end
F.x6F = ix.x;
if ~isempty(inf6), F.xFree = inf6.x; end
clear fo fx ff

%% 4. Validation and exact separation minima of all ten pairs
F.sixF.val = validate(sx, ix, ref, p, all10, dmin);
if ~isempty(sf), F.free.val = validate(sf, inf6, ref, p, all10, dmin); end
F.sols6F = sx; F.solsFree = sf;
end

%% ------------------------------------------------------------------ helpers
function s = summary(in, p)
s = struct('J', in.J, 'Ji', in.Ji, 'phiTau', in.phiTau, 'chi', in.chi, 'tau', in.tau, ...
    'status', in.status, 'success', in.success, 'iter', in.iter, 'time_s', in.wallTime, ...
    'tauAtUpper', in.tauAtUpper, 'dJdphi', in.dJdphi, 'boundViolation', in.boundViolation);
s.tf = p.tf;
end

function v = validate(sols, info, ref, p, all10, dmin)
try
    v = validateOnce(sols, info, ref, p, all10, dmin);
catch e
    v = struct('error', getReport(e, 'basic'), 'allAccepted', false, 'collisionOk', false);
    fprintf('[val] FAILED: %s\n', v.error);
end
end

function v = validateOnce(sols, info, ref, p, all10, dmin)
[res, tV] = validateFleet(sols, info, ref, p, 6);
S = separationMinima(res, p, all10);
dMin = arrayfun(@(q) q.dMin, S);
acc = cellfun(@(r) r.accepted, res);
sunPass = cellfun(@(r) r.sun.pass, res);
lamSun = cellfun(@(s) max(abs(s.lamSun)), sols);
v = struct('accepted', acc, 'allAccepted', all(acc), 'pairMinima', dMin, ...
    'collisionOk', all(dMin >= dmin), 'sunPass', sunPass, 'maxLamSun', lamSun, 'time_s', tV);
fprintf('[val] accepted %s, pair minima >= %.3f m (dmin %.1f), %.1f min\n', mat2str(acc), ...
    min(dMin), dmin, tV/60);
end

function w0 = assemble(fo, subs, phi, chi)
% joint start: the subproblem blocks side by side, tau = tf, phi, chi
w0 = zeros(fo.nW, 1);
w0(1) = 1; w0(2) = phi/pi; w0(fo.iChi) = chi;
for i = 1:fo.nS
    v = fo.view(i);
    w0(v.ix.X(1):v.ix.U(end)) = subs{i}.w(2:end-1);
end
end

function [dmin, tMin] = pairMinimaSubs(c, subs, p, pairs)
% sampled pair minima of the assembled subproblem solutions at the
% collocation points (single-spacecraft layout w = [tau; X; XC; U; phi])
nC = c.N*c.d; nX = c.nx*(c.N + 1);
pos = cell(1, numel(subs));
for i = 1:numel(subs)
    w = subs{i}.w;
    XC = reshape(w(1 + nX + (1:c.nx*nC)), c.nx, nC);
    pos{i} = XC(8:10, :).*c.S(8:10);
end
t = p.tf*c.sColl(:)';
dmin = zeros(size(pairs, 1), 1); tMin = dmin;
for q = 1:size(pairs, 1)
    d = vecnorm(pos{pairs(q,1)} - pos{pairs(q,2)});
    [dmin(q), k] = min(d); tMin(q) = t(k);
end
end

function dmin = pairMinimaP7(P7, pairs)
R = P7.s.R; nK = size(R, 1)/3;
dmin = zeros(size(pairs, 1), 1);
for q = 1:size(pairs, 1)
    dmin(q) = min(vecnorm(reshape(R(:, pairs(q,1)) - R(:, pairs(q,2)), 3, nK)));
end
end

function d = p7Relative(P7, pr, t)
% relative position r_i - r_j of the Problem 7 solution at time t
R = P7.s.R; nK = size(R, 1)/3; tk = P7.prob.tChk(:)';
a = reshape(R(:, pr(1)) - R(:, pr(2)), 3, nK);
d = interp1(tk, a', t, 'linear', 'extrap')';
end

function o = withDefaults(o, d)
for f = fieldnames(d)'
    if ~isfield(o, f{1}), o.(f{1}) = d.(f{1}); end
end
end
