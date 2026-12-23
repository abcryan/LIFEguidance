function probeTiming(smoke)
%PROBETIMING Timing probe for the Problem 7 look-up tables (Sec. 6): the
%   parallel pool, F_max, the benchmark (linear model, one SOCP, one SCP,
%   36-phase sweeps with and without collisions, refinement), three
%   canonical random reconfigurations, N = 50 and N = 400, the logged
%   Problem 6 comparison, one forward propagation with the arrival gates,
%   the speed levers and the projected wall time of the table sizes.
%   Writes results/lut/probe/{probe.log, probe.json, probe.mat}.
%   probeTiming(true): a quick smoke run of the pipeline (6 phases, 3 SCP
%   iterations, N = 150 instead of 400) into results/lut/probe_smoke.
if nargin < 1, smoke = false; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'probe');
if smoke, out = [out '_smoke']; end
if ~isfolder(out), mkdir(out); end
logFile = fullfile(out, 'probe.log');
if isfile(logFile), delete(logFile); end
diary(logFile); cleanup = onCleanup(@() diary('off'));
tProbe = tic;
p = lifeParameters();
ref = propagateReference(p, p.tf);
J6 = 1386.88; phi6 = deg2rad(-20.77); chi6 = 0.0316;   % logged Problem 6, unvalidated
Fmax = 17.12;
% CHOICE: rows where the previous separation is below dmin + 2 m (doc: + 50 m);
% the converged cost agreed within 5e-3 N s for 50, 10, 5 and 2 m on the
% benchmark and rand1, and 2 m is 1.2-3.5x faster per SCP (fewer dense rows).
opt = struct('dmin', p.collision.dmin, 'margin', 0.5, 'near', 2, 'maxIter', 30, ...
    'maxStarts', 4, 'chiFix', NaN, 'collision', true, 'relTolJ', 1e-5);
optFree = opt; optFree.collision = false;
dphis = -pi + (0:35)*2*pi/36;            % Delta phi grid, 10 deg
nHi = 400; nTp = 16;
if smoke
    dphis = -pi + (0:5)*2*pi/6; opt.maxIter = 3; nHi = 150; nTp = 8;
end
vrel0 = 0.0883;                          % [m/s] benchmark, collision-free, phi = 0
mcRule = @(N) max(1, ceil(vrel0*p.tf/(2*N*3)));
fprintf('== Problem 7 timing probe  %s\n', char(datetime('now')));
fprintf('settings: d_min %.1f + %.1f m, near %.0f m, maxIter %d, starts <= %d, stop 1e-6 & 1 mm or rel %.0e twice\n', ...
    opt.dmin, opt.margin, opt.near, opt.maxIter, opt.maxStarts, opt.relTolJ);
fprintf('rate*tf = %.4f deg\n', rad2deg(p.target.rate*p.tf));
P = struct();

%% 1. Parallel pool
tP = tic;
try
    pool = fleetPool(p);
    wait(parfevalOnAll(pool, @addpath, 0, fullfile(root, 'studies', 'lut')));
    P.pool = struct('ok', true, 'workers', pool.NumWorkers, 'startTime', toc(tP), 'error', '');
catch e
    pool = [];
    P.pool = struct('ok', false, 'workers', 0, 'startTime', toc(tP), 'error', e.message);
end
fprintf('\n[pool] ok %d, workers %d, start %.1f s %s\n', P.pool.ok, P.pool.workers, P.pool.startTime, P.pool.error);

%% 2. F_max: largest force over the 2^20 on/off thruster vertices
tF = tic;
bits = double(dec2bin(0:2^p.nThr - 1, p.nThr) == '1')';
FmaxEnum = max(vecnorm(p.Tmax*p.Bf*bits));
clear bits
P.Fmax = struct('enumerated', FmaxEnum, 'used', Fmax, 'time', toc(tF));
fprintf('[Fmax] max |sum T_k d_k| over vertices %.4f N (doc 17.12 N) in %.1f s\n', FmaxEnum, P.Fmax.time);

%% 3. Benchmark, serial in the client
rcB = reconfiguration(p.init.sky, p.target.sky, 0, 25, 80, p);
e0 = 0;
for i = 1:5
    x0 = initialRelativeState(spacecraftParams(p, i));
    e0 = max(e0, norm(x0(8:13) - rcB.y0(:,i)));
end
fprintf('\n[bench] Theta %.3f deg, psi0 %.3f deg, phi_sl %.3f deg, rho %.3f, |y0 - Table 3| %.1e\n', ...
    rad2deg(rcB.Theta), rad2deg(rcB.psi0), rad2deg(rcB.phiSl), rcB.rho, e0);
tB = tic; lmB = linearModel(rcB.p, ref, 100, mcRule(100)); tLm = toc(tB);
tB = tic; baseB = p7SocpSetup(lmB, rcB, Fmax); tBase = toc(tB);
tB = tic; probB = p7SocpSetup(lmB, rcB, Fmax, baseB); tPer = toc(tB);
fprintf('[bench] linear model N 100 Mc %d: %.2f s (integration %.2f s); cone data %.2f s; per reconfiguration %.3f s\n', ...
    lmB.Mc, tLm, lmB.integrationTime, tBase, tPer);
ts = zeros(1, 5);
for r = 1:5, s0 = p7SocpSolve(probB, 0); ts(r) = s0.time; end
fprintf('[bench] SOCP at phi_tau 0: J %.4f chi %.4f flag %d ipm %d, time median %.3f s (min %.3f)\n', ...
    s0.J, s0.chi, s0.flag, s0.iter, median(ts), min(ts));
sc0 = p7Scp(probB, 0, s0, opt);
fprintf('[bench] SCP at phi_tau 0: n_c %d, J %.4f, %.1f s\n', sc0.nc, sc0.J, sc0.time);
printStarts(sc0.starts);
P.bench = struct('Theta', rad2deg(rcB.Theta), 'psi0', rad2deg(rcB.psi0), 'phiSl', rad2deg(rcB.phiSl), ...
    'rho', rcB.rho, 'y0err', e0, 'tLinearModel', tLm, 'tIntegration', lmB.integrationTime, ...
    'tConeData', tBase, 'tPerReconfiguration', tPer, 'tSocp', median(ts), 'Jsocp0', s0.J, ...
    'tScp0', sc0.time, 'Jscp0', sc0.J, 'nc0', sc0.nc, ...
    'scpIter0', [sc0.starts.iter], 'scpTime0', [sc0.starts.time]);
tB = tic; swFreeB = p7Sweep(probB, rcB.toPhiTau(dphis, p.tf), optFree); T1 = toc(tB);
fprintf('[bench] collision-free 36-phase sweep (client): %.2f s\n', T1);

%% 4. Pool throughput: 16 collision-free sweeps on the pool vs one serial sweep
if P.pool.ok
    phisB = rcB.toPhiTau(dphis, p.tf);
    tw = zeros(1, nTp);
    parfor k = 1:pool.NumWorkers, sweepTime(probB, phisB, optFree); end   % warm-up
    tW = tic;
    parfor k = 1:nTp, tw(k) = sweepTime(probB, phisB, optFree); end
    W16 = toc(tW);
    S = nTp*T1/W16;
    P.throughput = struct('serialSweep', T1, 'wall16', W16, 'workerSweepMean', mean(tw), ...
        'speedup', S, 'workerSlowdown', mean(tw)/T1);
    fprintf('[pool] %d sweeps in %.2f s wall (worker sweep %.2f s vs serial %.2f s): throughput speed-up %.2f\n', ...
        nTp, W16, mean(tw), T1, S);
else
    S = 1;
    P.throughput = struct('serialSweep', T1, 'wall16', NaN, 'workerSweepMean', T1, 'speedup', 1, 'workerSlowdown', 1);
end

%% 5. Reference sweeps with collisions: benchmark, three random, benchmark N = 50
rng(1);
lu = @() exp(log(25) + rand*log(4));
spec = struct('name', {}, 'Theta', {}, 'psi0', {}, 'B0', {}, 'B1', {}, 'N', {}, 'bench', {});
spec(1) = struct('name', 'bench', 'Theta', NaN, 'psi0', NaN, 'B0', 25, 'B1', 80, 'N', 100, 'bench', true);
ranges = [5 15; 30 50; 120 170];
for q = 1:3
    Th = deg2rad(ranges(q,1) + rand*diff(ranges(q,:)));
    ps = 2*pi*rand; b0 = lu(); b1 = lu();
    spec(end+1) = struct('name', sprintf('rand%d', q), 'Theta', Th, 'psi0', ps, ...
        'B0', b0, 'B1', b1, 'N', 100, 'bench', false); %#ok<AGROW>
end
spec(end+1) = struct('name', 'bench50', 'Theta', NaN, 'psi0', NaN, 'B0', 25, 'B1', 80, 'N', 50, 'bench', true);
for j = 1:numel(spec)
    fprintf('[case %s] Theta %.2f deg psi0 %.2f deg B0 %.1f B1 %.1f N %d\n', spec(j).name, ...
        rad2deg(spec(j).Theta), rad2deg(spec(j).psi0), spec(j).B0, spec(j).B1, spec(j).N);
end
% Builds in the client; then one pool task per (case, phase), a refinement
% task per case once its phases are in, and N = 400 after the benchmark.
nC = numel(spec); nP = numel(dphis);
PR = cell(1, nC); RC = cell(1, nC); Cs = cell(1, nC);
for j = 1:nC
    tB = tic;
    if spec(j).bench
        rc = reconfiguration(p.init.sky, p.target.sky, 0, spec(j).B0, spec(j).B1, p);
    else
        rc = canonicalPlacement(spec(j).Theta, spec(j).psi0, spec(j).B0, spec(j).B1, p, ref);
    end
    lm = linearModel(rc.p, ref, spec(j).N, mcRule(spec(j).N));
    PR{j} = p7SocpSetup(lm, rc, Fmax); RC{j} = rc;
    Cs{j} = struct('name', spec(j).name, 'N', spec(j).N, 'Mc', lm.Mc, 'Theta', rad2deg(rc.Theta), ...
        'psi0', rad2deg(rc.psi0), 'rho', rc.rho, 'B0', spec(j).B0, 'B1', spec(j).B1, 'tBuild', toc(tB));
end
SW = cell(1, nC); RF = cell(1, nC); RFF = cell(1, nC); C400 = [];
tJobs = tic;
if P.pool.ok
    KC = cellfun(@(x) parallel.pool.Constant(x), PR, 'UniformOutput', false);
    F = parallel.FevalFuture.empty; meta = zeros(0, 3);   % [case, phase, type]
    for k = 1:nP
        for j = 1:nC
            F(end+1) = parfeval(pool, @phaseTask, 1, KC{j}, RC{j}.toPhiTau(dphis(k), p.tf), opt); %#ok<AGROW>
            meta(end+1, :) = [j, k, 1]; %#ok<AGROW>
        end
    end
    PH = repmat({cell(1, nP)}, 1, nC); nDone = zeros(1, nC);
    try
        while any(~[F.Read])
            [i, res] = fetchNext(F);
            j = meta(i, 1);
            switch meta(i, 3)
                case 1
                    PH{j}{meta(i, 2)} = res; nDone(j) = nDone(j) + 1;
                    if nDone(j) == nP
                        SW{j} = p7SweepCollect([PH{j}{:}]);
                        fprintf('[case %s] sweep done after %.1f s wall\n', spec(j).name, toc(tJobs));
                        F(end+1) = parfeval(pool, @refineTask, 1, KC{j}, SW{j}, opt); %#ok<AGROW>
                        meta(end+1, :) = [j, 0, 2]; %#ok<AGROW>
                        F(end+1) = parfeval(pool, @refineTask, 1, KC{j}, freeSweep(SW{j}), optFree); %#ok<AGROW>
                        meta(end+1, :) = [j, 0, 3]; %#ok<AGROW>
                    end
                case 2
                    RF{j} = res;
                    fprintf('[case %s] refinement done after %.1f s wall\n', spec(j).name, toc(tJobs));
                    if j == 1
                        [phiB, patB] = bestOf(SW{1}, RF{1});
                        F(end+1) = parfeval(pool, @runN400, 1, p, ref, opt, Fmax, phiB, patB, ...
                            RF{1}.chi, mcRule(nHi), nHi, mcRule(200)); %#ok<AGROW>
                        meta(end+1, :) = [1, 0, 4]; %#ok<AGROW>
                    end
                case 3
                    RFF{j} = res;
                case 4
                    C400 = res;
                    fprintf('[N400] done after %.1f s wall\n', toc(tJobs));
            end
        end
    catch e
        % cancel outstanding tasks before rethrowing (a -batch exit with
        % running tasks crashes the client and hides the error)
        cancel(F);
        for i = 1:numel(F)
            if ~isempty(F(i).Error), fprintf('%s\n', getReport(F(i).Error)); break, end
        end
        fprintf('%s\n', getReport(e));
        delete(pool);
        rethrow(e)
    end
else
    for j = 1:nC
        SW{j} = p7Sweep(PR{j}, RC{j}.toPhiTau(dphis, p.tf), opt);
        RF{j} = p7Refine(PR{j}, SW{j}, opt);
        RFF{j} = p7Refine(PR{j}, freeSweep(SW{j}), optFree);
    end
    [phiB, patB] = bestOf(SW{1}, RF{1});
    C400 = runN400(p, ref, opt, Fmax, phiB, patB, RF{1}.chi, mcRule(nHi), nHi, mcRule(200));
end
P.jobsWall = toc(tJobs);
fprintf('[jobs] all reference cases and N = %d in %.1f s wall\n', nHi, P.jobsWall);
C = cell(1, nC);
for j = 1:nC
    C{j} = finishCase(Cs{j}, SW{j}, RF{j}, RFF{j}, PR{j}, RC{j}, opt, p);
end
for j = 1:numel(C), reportCase(C{j}); end

%% 6. N = 400 (A1), N = 50 loss, Problem 6 comparison (A3)
cB = C{1}; c50 = C{end};
fprintf('\n[N400] N %d free at phi* %.3f deg: J400 %.4f (%.1f s, build %.1f s) vs J100 %.4f: J100/J400 - 1 = %.3e (eps/20 = 5e-4)\n', ...
    C400.N, rad2deg(C400.phi), C400.Jfree, C400.tFree, C400.tBuild, cB.sFreeStar.J, cB.sFreeStar.J/C400.Jfree - 1);
fprintf('[N400] free, N 200 at phi*: J200 %.4f: J100/J200 - 1 = %.3e; J200/J400 - 1 = %.3e\n', ...
    C400.J200, cB.sFreeStar.J/C400.J200 - 1, C400.J200/C400.Jfree - 1);
fprintf('[N400] free, N %d at (phi*, chi*_100 fixed %.4f): J %.4f: loss of chi_100 %.3e\n', ...
    C400.N, C400.chi100, C400.JfreeChi100, C400.JfreeChi100/C400.Jfree - 1);
fprintf('[N400] collision SCP (best N = 100 pattern only): J400 %.4f, chi %.4f, %d iterations, %.1f s; J100* %.4f: ratio - 1 = %.3e\n', ...
    C400.J, C400.chi, C400.iter, C400.tScp, cB.Jstar, cB.Jstar/C400.J - 1);
P.N400 = C400;
P.N400.flagFree = cB.sFreeStar.J/C400.Jfree - 1 > 5e-4;
P.N400.flagCol = cB.Jstar/C400.J - 1 > 5e-4;
% N = 50 loss: N = 100 at (phi50, chi50) fixed
optFix = opt; optFix.chiFix = c50.chiStar;
sF = p7SocpSolve(probB, c50.phiStar, c50.chiStar);
J50at100 = sF.J;
if sF.flag > 0
    sc50 = p7Scp(probB, c50.phiStar, sF, optFix);
    if sc50.nc > 0, J50at100 = sc50.J; end
end
loss50 = J50at100/cB.Jstar - 1;
fprintf('[N50] phi50 %.3f deg chi50 %.4f: J100 there %.4f vs J100* %.4f: loss %.3e; time %.1f s vs %.1f s (worker)\n', ...
    rad2deg(c50.phiStar), c50.chiStar, J50at100, cB.Jstar, loss50, c50.tTotal, cB.tTotal);
P.N50 = struct('phi', rad2deg(c50.phiStar), 'chi', c50.chiStar, 'J100at50', J50at100, 'loss', loss50, ...
    'time50', c50.tTotal, 'time100', cB.tTotal, 'J50', c50.Jstar);
J7 = C400.J; phi7 = C400.phi; chi7 = C400.chi;
dphi7 = rcB.toDphi(phi7, p.tf); dphi6 = rcB.toDphi(phi6, p.tf);
fprintf('\n[P6] J7* (N 400) %.4f vs J6 %.2f (logged, unvalidated): J7*/J6 - 1 = %.4f\n', J7, J6, J7/J6 - 1);
fprintf('[P6] phi_tau: P7 %.3f deg, P6 %.3f deg; Delta phi: P7 %.3f deg, P6 %.3f deg; chi: P7 %.4f, P6 %.4f\n', ...
    rad2deg(phi7), rad2deg(phi6), rad2deg(dphi7), rad2deg(dphi6), chi7, chi6);
if J7 > J6
    fprintf('[P6] WARNING J7* > J6 (Problem 6 is unvalidated and constrains only 2 pairs)\n');
end
P.P6 = struct('J7', J7, 'J6', J6, 'ratio', J7/J6, 'phi7', rad2deg(phi7), 'phi6', rad2deg(phi6), ...
    'dphi7', rad2deg(dphi7), 'dphi6', rad2deg(dphi6), 'chi7', chi7, 'chi6', chi6, 'warning', J7 > J6);

%% 7. Forward propagation of the benchmark optimum (N = 100, collisions)
P.prop = propagateCheck(probB, lmB, rcB, cB.sStar, p);

%% 8. Levers and projections
P.cases = cellfun(@caseSummary, C, 'UniformOutput', false);
P.levers = leverTable(C(1:4), c50, loss50);
P.proj = projections(P, C(1:4), c50, tLm + tBase, S);
P.totalTime = toc(tProbe);
fprintf('\n== probe done in %.1f min\n', P.totalTime/60);
save(fullfile(out, 'probe.mat'), 'P', 'C', 'C400', '-v7.3');
fid = fopen(fullfile(out, 'probe.json'), 'w');
fprintf(fid, '%s', jsonencode(P, 'PrettyPrint', true, 'ConvertInfAndNaN', true));
fclose(fid);
end

%% ---------------------------------------------------------------- jobs
function t = sweepTime(prob, phis, opt)
tS = tic; p7Sweep(prob, phis, opt); t = toc(tS);
end

function ph = phaseTask(K, phi, opt)
ph = p7Phase(K.Value, phi, opt);
end

function rf = refineTask(K, sw, opt)
rf = p7Refine(K.Value, sw, opt);
end

function swF = freeSweep(sw)
swF = sw; swF.J = swF.Jfree; swF.active(:) = false;
end

function [phi, pat] = bestOf(sw, rf)
% the refined phase and the best passing-side pattern of the best grid phase
[~, k] = min(sw.J);
phi = rf.phi; pat = [];
if rf.J > sw.J(k), phi = sw.phis(k); end
if sw.active(k)
    st = sw.starts{k}; [~, a] = min([st.J]); pat = st(a).pattern;
end
end

function c = finishCase(c, sw, rf, rfFree, prob, rc, opt, p)
c.sw = sw; c.rf = rf; c.rfFree = rfFree;
[Jg, kg] = min(sw.J);
if rf.J <= Jg
    c.Jstar = rf.J; c.phiStar = rf.phi; c.chiStar = rf.chi; c.sStar = rf.s;
else                                     % refinement left the basin: keep the grid point
    c.Jstar = Jg; c.phiStar = sw.phis(kg); c.chiStar = sw.chi(kg);
    c.sStar = solveBest(prob, sw.phis(kg), opt);
end
c.sFreeStar = rfFree.s;
c.dphiStar = rc.toDphi(c.phiStar, p.tf);
c.tSweepFree = sum(sw.tFree); c.tSweepCol = sum(sw.tScp);
c.tTotal = c.tBuild + sw.time + rf.time + rfFree.time;
% doc rule for Mc: largest pair relative speed at the check times
c.vrel = maxRelSpeed(c.sStar.R, prob);
c.mcRuleOk = c.vrel*p.tf/(2*c.N*c.Mc) <= 3;
c.sStar = rmfield(c.sStar, intersect(fieldnames(c.sStar), {'x'}));
end

function s = solveBest(prob, phi, opt)
s = p7SocpSolve(prob, phi, opt.chiFix);
sc = p7Scp(prob, phi, s, opt);
if sc.nc > 0 && ~isempty(sc.best), s = sc.best; end
end

function c4 = runN400(p, ref, opt, Fmax, phi, pat, chi100, Mc, N, Mc200)
% A1: N = 400 collision-free at the N = 100 optimum phase (chi free and
% chi fixed at the N = 100 value), N = 200 collision-free there, and the
% collision SCP at N = 400 with the best N = 100 passing-side pattern.
rc = reconfiguration(p.init.sky, p.target.sky, 0, 25, 80, p);
lm2 = linearModel(rc.p, ref, 200, Mc200); prob2 = p7SocpSetup(lm2, rc, Fmax);
s2 = p7SocpSolve(prob2, phi, NaN); c4.J200 = s2.J;
tB = tic; lm = linearModel(rc.p, ref, N, Mc); prob = p7SocpSetup(lm, rc, Fmax); c4.tBuild = toc(tB);
c4.N = N; c4.phi = phi; c4.Mc = Mc; c4.chi100 = chi100;
s = p7SocpSolve(prob, phi, NaN);
c4.Jfree = s.J; c4.chiFree = s.chi; c4.tFree = s.time;
sF = p7SocpSolve(prob, phi, chi100); c4.JfreeChi100 = sF.J;
o = opt; o.patterns = pat;
tS = tic; sc = p7Scp(prob, phi, s, o); c4.tScp = toc(tS);
c4.nc = sc.nc;
if sc.nc > 0
    c4.J = sc.J; c4.chi = NaN; c4.iter = NaN;
    if ~isempty(sc.best), c4.chi = sc.best.chi; c4.iter = sc.starts(sc.bestStart).iter; end
else
    c4.J = s.J; c4.chi = s.chi; c4.iter = 0;
end
end

function v = maxRelSpeed(R, prob)
nK = prob.nK; t = prob.tChk; v = 0;
pairs = nchoosek(1:prob.nS, 2);
for q = 1:size(pairs, 1)
    d = reshape(R(:, pairs(q,1)) - R(:, pairs(q,2)), 3, nK);
    v = max(v, max(vecnorm(diff(d, 1, 2))./diff(t)));
end
end

%% ---------------------------------------------------------------- checks
function pr = propagateCheck(prob, lm, rc, s, p)
% Nonlinear point-mass propagation (eq. 101) with the CR3BP reference
% co-integrated, per interval, of the SOCP forces as solved and after a
% minimum-norm correction onto the terminal rows of the linear model.
pP = pointingParams(rc.p);
w = [0; 0; prob.rate]; Rz = rot3(s.phiTau);
N = prob.N; tNode = (0:N)*prob.tf/N;
opts = odeset('RelTol', 1e-12, 'AbsTol', [1e-9*ones(3,1); 1e-12*ones(3,1); 1e-14*ones(6,1)]);
pr.er = zeros(2, prob.nS); pr.ev = zeros(2, prob.nS); pr.lin = zeros(1, prob.nS);
pr.dJ = 0;
tP = tic;
for i = 1:prob.nS
    rt = Rz*prob.rfp(:,i);
    tgt = [rt + s.chi*prob.delta5; cross(w, rt)];
    F = s.F{i};
    yLin = prob.yFree(:,i) + lm.G*F(:);
    Fc = F + reshape(pinv(lm.G)*(tgt - yLin), 3, []);
    pr.dJ = pr.dJ + prob.tf/N*sum(vecnorm(Fc) - vecnorm(F));
    for v = 1:2
        if v == 1, FF = F; else, FF = Fc; end
        z = [prob.y0(:,i); p.haloIC];
        for n = 1:N
            [~, Z] = ode89(@(t, zz) rhsProp(t, zz, FF(:,n), pP, p), tNode([n n+1]), z, opts);
            z = Z(end,:)';
        end
        pr.er(v,i) = norm(z(1:3) - tgt(1:3)); pr.ev(v,i) = norm(z(4:6) - tgt(4:6));
        if v == 2, pr.lin(i) = norm(z(1:6) - (prob.yFree(:,i) + lm.G*Fc(:))); end
    end
end
pr.time = toc(tP);
pr.gateR = p.gate.r; pr.gateV = p.gate.v;
pr.passRaw = all(pr.er(1,:) < p.gate.r) && all(pr.ev(1,:) < p.gate.v);
pr.passCorrected = all(pr.er(2,:) < p.gate.r) && all(pr.ev(2,:) < p.gate.v);
fprintf('\n[prop] as solved:  max |dr| %.3e m, max |dv| %.3e m/s -> gates %d\n', max(pr.er(1,:)), max(pr.ev(1,:)), pr.passRaw);
fprintf('[prop] corrected:  max |dr| %.3e m, max |dv| %.3e m/s -> gates %d (cost change %.2e N s)\n', ...
    max(pr.er(2,:)), max(pr.ev(2,:)), pr.passCorrected, pr.dJ);
fprintf('[prop] linear model vs nonlinear propagation at tf: max %.3e (m, m/s); %.1f s\n', max(pr.lin), pr.time);
end

function dz = rhsProp(t, z, f, pP, p)
dz = [pointMassDynamics(t, z(1:6), f, z(7:9)*p.dse, pP); p.Om*cr3bpNormalized(z(7:12), p.eta)];
end

%% ---------------------------------------------------------------- report
function printStarts(st)
for a = 1:numel(st)
    fprintf('    start %-10s J %.4f chi %.4f iter %2d flag %d fallback %d stop %-7s minSep %.3f  %.1f s\n', ...
        mat2str(st(a).pattern), st(a).J, st(a).chi, st(a).iter, st(a).flag, st(a).nFallback, ...
        st(a).stop, st(a).minSep, st(a).time);
end
end

function reportCase(c)
sw = c.sw;
fprintf('\n[case %s] N %d Mc %d (v_rel %.4f m/s, rule ok %d) Theta %.2f psi0 %.2f rho %.3f B0 %.1f B1 %.1f\n', ...
    c.name, c.N, c.Mc, c.vrel, c.mcRuleOk, c.Theta, c.psi0, c.rho, c.B0, c.B1);
fprintf('  build %.2f s; free sweep %.2f s; collision SCP %.1f s over %d/%d active phases; refine %.1f s (%d evals), free refine %.1f s\n', ...
    c.tBuild, c.tSweepFree, c.tSweepCol, sum(sw.active), numel(sw.phis), c.rf.time, c.rf.nEval, c.rfFree.time);
fprintf('  J* %.4f at phi %.3f deg (Delta phi %.3f deg), chi %.4f; free J* %.4f; total %.1f s (worker)\n', ...
    c.Jstar, rad2deg(c.phiStar), rad2deg(c.dphiStar), c.chiStar, c.rfFree.s.J, c.tTotal);
fprintf('  n_c per phase: %s\n', mat2str(sw.nc));
fprintf('  truncated: %d phases; fallbacks %d; failed starts %d\n', sum(sw.truncated), sum(sw.nFallback), ...
    sum(cellfun(@(st) sum([st.flag] <= 0), sw.starts(sw.active))));
for k = find(sw.active)
    st = sw.starts{k};
    fprintf('  phase %7.2f: Jfree %.3f J %.3f nc %d starts J %s iter %s time %s\n', rad2deg(sw.phis(k)), ...
        sw.Jfree(k), sw.J(k), sw.nc(k), mat2str([st.J], 7), mat2str([st.iter]), mat2str([st.time], 3));
end
end

function s = caseSummary(c)
sw = c.sw;
s = struct('name', c.name, 'N', c.N, 'Mc', c.Mc, 'Theta', c.Theta, 'psi0', c.psi0, 'rho', c.rho, ...
    'B0', c.B0, 'B1', c.B1, 'Jstar', c.Jstar, 'phiStar', rad2deg(c.phiStar), 'dphiStar', rad2deg(c.dphiStar), ...
    'chiStar', c.chiStar, 'JfreeStar', c.rfFree.s.J, 'tBuild', c.tBuild, 'tSweepFree', c.tSweepFree, ...
    'tSweepCol', c.tSweepCol, 'tRefine', c.rf.time, 'tRefineFree', c.rfFree.time, 'tTotal', c.tTotal, ...
    'nActive', sum(sw.active), 'nc', sw.nc, 'truncated', sum(sw.truncated), 'phis', rad2deg(sw.phis), ...
    'J', sw.J, 'Jfree', sw.Jfree, 'chi', sw.chi, 'tScp', sw.tScp, 'vrel', c.vrel, 'mcRuleOk', c.mcRuleOk);
end

function L = leverTable(C, c50, loss50)
% Time (worker) and loss of the speed levers against the reference settings
% (36 phases, 4 starts, refinement), simulated from the per-start records.
% Loss: the reference cost at the phase the lever selects, against the
% reference optimum on the grid (both 4 starts).
lev = {
    'reference (36 phases, 4 starts)',        1:36, 4, 1e-5, false
    '18 phases',                              1:2:36, 4, 1e-5, false
    '2 starts',                               1:36, 2, 1e-5, false
    '1 start',                                1:36, 1, 1e-5, false
    'lower-bound pruning',                    1:36, 4, 1e-5, true
    'SCP stop at rel 1e-4',                   1:36, 4, 1e-4, false
    'pruning + 1 start + stop 1e-4',          1:36, 1, 1e-4, true
    '18 phases + pruning + 1 start + stop 1e-4', 1:2:36, 1, 1e-4, true};
L = struct('name', {}, 'time', {}, 'timeRel', {}, 'lossMax', {}, 'lossMean', {});
fprintf('\n[levers] worker seconds per sweep (mean of 4 cases, excl. build/refine) and grid-level loss\n');
for l = 1:size(lev, 1)
    t = zeros(1, numel(C)); loss = zeros(1, numel(C));
    for j = 1:numel(C)
        nP = numel(C{j}.sw.phis); idx = 1:nP;
        if lev{l,2}(2) == 3, idx = 1:2:nP; end
        [t(j), loss(j)] = simulateLever(C{j}.sw, idx, lev{l,3}, lev{l,4}, lev{l,5});
    end
    if l == 1, t0 = mean(t); end
    L(end+1) = struct('name', lev{l,1}, 'time', mean(t), 'timeRel', mean(t)/t0, ...
        'lossMax', max(loss), 'lossMean', mean(loss)); %#ok<AGROW>
    fprintf('  %-45s %8.1f s (x%.3f)  loss max %.2e mean %.2e  per case %s\n', lev{l,1}, mean(t), mean(t)/t0, ...
        max(loss), mean(loss), mat2str(t, 4));
end
L(end+1) = struct('name', 'N = 50 (benchmark only, incl. build/refine)', 'time', c50.tTotal, ...
    'timeRel', c50.tTotal/C{1}.tTotal, 'lossMax', loss50, 'lossMean', loss50);
fprintf('  %-45s %8.1f s (x%.3f)  loss %.2e\n', L(end).name, c50.tTotal, L(end).timeRel, loss50);
end

function [t, loss] = simulateLever(sw, idx, kStarts, relTol, prune)
nP = numel(sw.phis);
Jref = sw.J; Jstar = min(Jref);
Jl = inf(1, nP); tS = zeros(1, nP);
for k = idx
    if ~sw.active(k), Jl(k) = sw.Jfree(k); continue, end
    st = sw.starts{k};
    for a = 1:min(kStarts, numel(st))
        [Ja, ta] = startAt(st(a), relTol);
        Jl(k) = min(Jl(k), Ja); tS(k) = tS(k) + ta;
    end
end
t = sum(sw.tFree(idx));
if prune
    [~, ord] = sort(sw.Jfree(idx)); ord = idx(ord);
    best = Inf; Jp = inf(1, nP);
    for k = ord
        if sw.Jfree(k) >= best, break, end
        t = t + tS(k); Jp(k) = Jl(k); best = min(best, Jl(k));
    end
    Jl = Jp;
else
    t = t + sum(tS(idx));
end
[~, kSel] = min(Jl);
loss = Jref(kSel)/Jstar - 1;
end

function [J, t] = startAt(st, relTol)
% cost and time of a start stopped at the looser rule (or as recorded)
Jh = st.Jhist; th = st.tHist;
if st.flag <= 0, J = Inf; t = sum(th); return, end
it = numel(Jh);
if relTol > 1e-5
    rel = abs(diff(Jh))./abs(Jh(2:end));
    small = 0;
    for m = 1:numel(rel)
        if rel(m) < relTol, small = small + 1; else, small = 0; end
        if small >= 2, it = m + 1; break, end
    end
end
J = Jh(it); t = sum(th(1:it));
end

function pj = projections(P, C, c50, tBuild, S)
% Projected wall time of the table sizes, serial (client-equivalent) and
% on the pool (measured throughput speed-up S). Worker times are scaled to
% the client by the measured slowdown of a loaded worker.
r = P.throughput.workerSlowdown;
free = mean(cellfun(@(c) c.tSweepFree + c.rfFree.time, C))/r;
col = mean(cellfun(@(c) c.tSweepFree + c.tSweepCol + c.rf.time, C))/r;
colMax = max(cellfun(@(c) c.tSweepFree + c.tSweepCol + c.rf.time, C))/r;
tl = zeros(1, numel(C));
for j = 1:numel(C)
    tl(j) = simulateLever(C{j}.sw, 1:numel(C{j}.sw.phis), 1, 1e-4, true);
end
lev = (mean(tl) + mean(cellfun(@(c) c.rf.time, C)))/r;
tl18 = zeros(1, numel(C));
for j = 1:numel(C)
    tl18(j) = simulateLever(C{j}.sw, 1:2:numel(C{j}.sw.phis), 1, 1e-4, true);
end
lev18 = (mean(tl18) + mean(cellfun(@(c) c.rf.time, C)))/r;
n50 = c50.tTotal/C{1}.tTotal;
sizes = struct('name', {'coarse', 'medium', 'fine'}, 'nTheta', {12, 18, 35}, 'nSweeps', {720, 1512, 5880});
modes = {'collision-free', free; 'collisions, reference', col; ...
    'collisions, pruning + 1 start + stop 1e-4', lev; ...
    'collisions, 18 phases + pruning + 1 start + stop 1e-4', lev18; ...
    'collisions, pruning + 1 start + stop 1e-4, N = 50 (scaled)', lev*n50};
pj = struct('size', {}, 'mode', {}, 'perSweep', {}, 'serialH', {}, 'parallelMin', {});
fprintf('\n[projection] per-sweep client seconds: free %.1f, collisions %.1f (max case %.1f), levers %.1f / %.1f; build %.2f s; pool speed-up %.2f\n', ...
    free, col, colMax, lev, lev18, tBuild, S);
fprintf('  %-8s %-58s %10s %12s\n', 'size', 'mode', 'serial [h]', 'pool [min]');
for z = 1:numel(sizes)
    nS = sizes(z).nSweeps + 128; nB = sizes(z).nTheta + 128;
    for m = 1:size(modes, 1)
        ser = nS*modes{m,2} + nB*tBuild;
        pj(end+1) = struct('size', sizes(z).name, 'mode', modes{m,1}, 'perSweep', modes{m,2}, ...
            'serialH', ser/3600, 'parallelMin', ser/S/60); %#ok<AGROW>
        fprintf('  %-8s %-58s %10.2f %12.1f\n', sizes(z).name, modes{m,1}, ser/3600, ser/S/60);
    end
end
end
