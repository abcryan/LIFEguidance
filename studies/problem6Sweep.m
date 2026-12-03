%% Problem 6, Stage A: global map without collision avoidance
%  For fixed (tau, phiTau, chi), Problem 4 with the free formation centre
%  (chi, eq. (69)) separates into five single-spacecraft subproblems, so
%  the whole (phiTau, chi) plane can be swept cheaply on the pool: the 16 +
%  1 phases of the Problem 4 sweep (results/problem4/sweep.mat) x chi in
%  p.centre.chis, each a continuation from the Problem 4 sweep solution.
%  The joint NLP (Problem 4 + chi, no collision rows) is then solved from
%  the best grid points: J6' = the relaxed optimum, a lower bound on J6*
%  (if global), and every spacecraft is validated with the shifted targets.
%  Writes results/problem6/relaxed.mat, relaxed.json, p6_phase_chi_map.png.
%  Run after fleetSweep and main (Problem 4); about 40 min.
projectRoot = fileparts(fileparts(mfilename('fullpath')));   % studies/ -> project root
addpath(projectRoot);
addpath(genpath(fullfile(projectRoot, 'src')));
setupCasadi();
p = lifeParameters();
ref = propagateReference(p, p.tf);
resultsDir = fullfile(projectRoot, 'results');
outDir = fullfile(resultsDir, 'problem6');
if ~isfolder(outDir), mkdir(outDir); end
d = load(fullfile(resultsDir, 'problem4', 'sweep.mat'), 'S');
assert(strcmp(d.S.key, fleetKey(p)), 'LIFE:staleSweep', 'Problem 4 sweep computed with other settings.');
S = d.S;

% 1. Sweep over (phi, chi); checkpoint (with the subproblem solutions)
A = runCentreSweep(p, ref, S, p.centre.chis);
save(fullfile(outDir, 'relaxed_sweep.mat'), 'A', '-v7.3');

% 2. Joint relaxed NLP (Problem 4 + chi) from the best grid points
Jg = A.J; Jg(A.isPresc, :) = NaN;
[~, order] = sort(Jg(:)); order = order(~isnan(Jg(order)));
nStart = min(p.ocp.p4.nJointStarts, numel(order));
tB = tic;
fo = buildFleetOcp(p, ref, continuationOptions(), false, true);
A.buildTime = toc(tB);
best = []; starts = struct('phiGridDeg', {}, 'chiGrid', {}, 'J_grid_Ns', {}, 'phiTauDeg', {}, ...
    'chi', {}, 'J_Ns', {}, 'status', {}, 'iterations', {}, 'time_s', {});
for s = 1:nStart
    [m, c] = ind2sub(size(Jg), order(s));
    w0 = zeros(fo.nW, 1); w0(1) = 1; w0(2) = S.phis(m)/pi; w0(fo.iChi) = A.chis(c);
    for i = 1:fo.nS
        v = fo.view(i);
        w0(v.ix.X(1):v.ix.U(end)) = A.w{m, c, i}(2:end-1);
    end
    [sols, in] = solveFleetOcp(fo, fo.solver, w0, [], p);
    starts(s) = struct('phiGridDeg', rad2deg(S.phis(m)), 'chiGrid', A.chis(c), 'J_grid_Ns', Jg(m, c), ...
        'phiTauDeg', rad2deg(in.phiTau), 'chi', in.chi, 'J_Ns', in.J, 'status', in.status, ...
        'iterations', in.iter, 'time_s', in.wallTime);
    fprintf('Relaxed Problem 6 start %d/%d (grid %.1f deg, chi %.3f, J %.4f): phiTau %.3f deg, chi %.4f, J %.4f N s, %s (%d it., %.1f s)\n', ...
            s, nStart, rad2deg(S.phis(m)), A.chis(c), Jg(m, c), rad2deg(in.phiTau), in.chi, in.J, ...
            in.status, in.iter, in.wallTime);
    if in.success && (isempty(best) || in.J < best.info.J)
        best = struct('sols', {sols}, 'info', in);
    end
end
clear fo
A.starts = starts;
if isempty(best)
    error('LIFE:noRelaxed', 'No relaxed Problem 6 start reached Solve_Succeeded.');
end

% 3. Validation of every spacecraft against the shifted targets
[res, A.validationTime] = validateFleet(best.sols, best.info, ref, p, 6);
A.res = res;
A.info = rmfield(best.info, {'x', 'lamX', 'lamG'}); A.x = best.info.x;
A.J6relaxed = best.info.J; A.chiRelaxed = best.info.chi; A.phiRelaxed = best.info.phiTau;
A.accepted = cellfun(@(r) r.accepted, res);
A.delta5 = centreLine(p);
fprintf(['Relaxed Problem 6: J6'' = %.4f N s at phiTau %.3f deg, chi %.4f (offset %.1f m), ' ...
         'all spacecraft accepted: %d\n'], A.J6relaxed, rad2deg(A.phiRelaxed), A.chiRelaxed, ...
        A.chiRelaxed*norm(A.delta5), all(A.accepted));
relaxed = A; relaxed.w = [];             % the subproblem solutions stay out of the file
save(fullfile(outDir, 'relaxed.mat'), 'relaxed', 'p', '-v7.3');
s = struct('J6_relaxed_Ns', A.J6relaxed, 'phi_tau_deg', rad2deg(A.phiRelaxed), 'chi', A.chiRelaxed, ...
    'offset_m', A.chiRelaxed*norm(A.delta5), 'accepted', A.accepted, 'grid_chis', A.chis, ...
    'grid_phis_deg', rad2deg(A.phis), 'grid_J_Ns', A.J, 'failed_subproblems', A.nFailed, ...
    'sweep_wall_time_s', A.wallTime, 'joint_starts', A.starts);
fid = fopen(fullfile(outDir, 'relaxed.json'), 'w'); fprintf(fid, '%s', jsonencode(s, 'PrettyPrint', true)); fclose(fid);
plotProblem6Map(A, p, outDir);
delete(gcp('nocreate'));
