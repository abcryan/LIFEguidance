function F = solveProblem6(p, ref, P5, A)
%SOLVEPROBLEM6 Problem 6 (Secs. 4.7, 5.2), Stage B: Problem 5 with the free
%   formation-centre offset chi in [0, 1] along delta_5 (centreLine), with
%   collision avoidance (the pairs constrained in Problem 5), from the
%   Problem 5 optimum P5 (results/problem5/solution.mat). CHOICE (user):
%   phiTau is fixed at Problem 5's optimum; tau and chi are free. One
%   compiled solver (buildFleetOcp with collision rows and chi); the phase,
%   chi and dmin enter only through bounds. A: the relaxed Stage A result
%   (studies/problem6Sweep.m), or [] if absent.
%   1. chi fixed at 0 from the Problem 5 optimum: reproduces J5* and gives
%      dJ5*/dchi at chi = 0 from the chi-bound multiplier (envelope).
%   2. Starts with chi free: the Problem 5 optimum at chi = 0 and at the
%      straight-line estimate p.centre.chiStart, and at Stage A's relaxed
%      chi' if that lies outside [0, 0.1]. Best Solve_Succeeded kept.
%   3. Sweep J6(chi) at the fixed phase over p.centre.chis, chi fixed, each
%      continued from its neighbour (Sec. 5.2 validation).
%   4. Polish with phiTau freed (the document's Problem 6) from the best
%      fixed-phase solution; the lower of the two is the result.
%   5. Validation of every spacecraft against the shifted targets.
cp = p.collision; dmin = cp.dmin; mg = cp.margin;
cont = continuationOptions();
tB = tic;
fo = buildFleetOcp(p, ref, cont, P5.fleet.pairs, true);
fo = setCollision(fo, dmin, mg);
F.buildTime = toc(tB);
phi5 = P5.fleet.info.phiTau;
fo.lbx(2) = phi5/pi; fo.ubx(2) = phi5/pi;          % CHOICE: phase of Problem 5
fprintf(['Problem 6: joint NLP with %d variables, %d constraints, %d collision rows, chi free ' ...
         '(built in %.1f s); phiTau fixed at %.3f deg\n'], fo.nW, fo.nG, numel(fo.iCol), F.buildTime, rad2deg(phi5));
F.pairs = fo.pairs; F.phiFixed = phi5; F.delta5 = fo.delta5;
x5 = [P5.fleet.x; 0];
solve = @(f, w0) solveFleetOcp(f, fo.solver, w0, [], p);
J5 = P5.fleet.info.J;

% 1. chi = 0 from the Problem 5 optimum
[s0, in0] = solve(fixChi(fo, 0), x5);
F.atZero = struct('J_Ns', in0.J, 'dJdchi', in0.dJdchi, 'status', in0.status, 'success', in0.success, ...
                  'iterations', in0.iter, 'time_s', in0.wallTime);
fprintf('Problem 6 at chi = 0 (Problem 5 optimum): J %.4f N s (J5* %.4f), dJ/dchi %.3f N s, %s (%d it., %.1f s)\n', ...
        in0.J, J5, in0.dJdchi, in0.status, in0.iter, in0.wallTime);

% 2. Starts with chi free
chi0 = [0, p.centre.chiStart];
if ~isempty(A) && (A.chiRelaxed < 0 || A.chiRelaxed > 0.1), chi0(end + 1) = A.chiRelaxed; end
starts = struct('chiStart', {}, 'chi', {}, 'J_Ns', {}, 'tau_s', {}, 'status', {}, 'iterations', {}, 'time_s', {});
best = [];
for k = 1:numel(chi0)
    w0 = x5; w0(fo.iChi) = chi0(k);
    [sols, in] = solve(fo, w0);
    starts(k) = struct('chiStart', chi0(k), 'chi', in.chi, 'J_Ns', in.J, 'tau_s', in.tau, ...
        'status', in.status, 'iterations', in.iter, 'time_s', in.wallTime);
    fprintf('Problem 6 start %d/%d (chi %.3f): chi %.4f (%.1f m), J %.4f N s, %s (%d it., %.1f s)\n', ...
            k, numel(chi0), chi0(k), in.chi, in.chi*norm(fo.delta5), in.J, in.status, in.iter, in.wallTime);
    if in.success && (isempty(best) || in.J < best.info.J)
        best = struct('sols', {sols}, 'info', in, 'k', k);
    end
end
F.starts = starts;
if isempty(best)
    error('LIFE:noProblem6', 'No Problem 6 start reached Solve_Succeeded.');
end
F.fixedPhase = struct('J_Ns', best.info.J, 'chi', best.info.chi, 'tau_s', best.info.tau, 'start', best.k);

% 3. Sweep J6(chi) at the fixed phase, chi fixed, continued from chi = 0
sw = sweepRow(0, in0, s0);
w = in0.x;
for c = p.centre.chis(p.centre.chis > 0)
    w0 = w; w0(fo.iChi) = c;
    [sc, inc] = solve(fixChi(fo, c), w0);
    sw(end + 1) = sweepRow(c, inc, sc); %#ok<AGROW>
    fprintf('Problem 6 sweep chi %.3f (%.1f m): J %.4f N s, dJ/dchi %.3f N s, %s (%d it., %.1f s)\n', ...
            c, c*norm(fo.delta5), inc.J, inc.dJdchi, inc.status, inc.iter, inc.wallTime);
    if inc.success, w = inc.x; end
end
F.sweep = sw;

% 4. Polish with the phase freed
fp = fo; fp.lbx(2) = -1; fp.ubx(2) = 1;
[sP, inP] = solve(fp, best.info.x);
F.polish = struct('J_Ns', inP.J, 'chi', inP.chi, 'phiTauDeg', rad2deg(inP.phiTau), 'tau_s', inP.tau, ...
                  'status', inP.status, 'success', inP.success, 'iterations', inP.iter, 'time_s', inP.wallTime);
fprintf('Problem 6 with phiTau free (from the fixed-phase optimum): phiTau %.3f deg, chi %.4f, J %.4f N s, %s (%d it., %.1f s)\n', ...
        rad2deg(inP.phiTau), inP.chi, inP.J, inP.status, inP.iter, inP.wallTime);
F.resultIsPolish = inP.success && inP.J < best.info.J;
if F.resultIsPolish, info = inP; sols = sP; fr = fp; else, info = best.info; sols = best.sols; fr = fo; end

% 5. Collocation separations, validation
F.colloc = collocationSeparations(sols, fr, info, dmin, mg);
[F.res, F.validationTime] = validateFleet(sols, info, ref, p, 6);
F.info = rmfield(info, {'x', 'lamX', 'lamG'});
F.x = info.x;
F.lamCol = info.lamG(fo.iCol);
F.colPair = fo.colPair; F.colTime = fo.colTime;
F.problem = 6;
end

function f = fixChi(f, c)
% the NLP with chi fixed at c (its bounds)
f.lbx(f.iChi) = c; f.ubx(f.iChi) = c;
end

function r = sweepRow(c, in, sols)
r = struct('chi', c, 'J_Ns', in.J, 'Ji', cellfun(@(s) s.J, sols), 'success', in.success, ...
    'status', in.status, 'iterations', in.iter, 'time_s', in.wallTime, 'tau_s', in.tau, ...
    'dJdchi', in.dJdchi);
end
