%% Guidance problems 1-6 at L2
%  Updated LIFE guidance problem, Secs. 4-5: minimum-impulse acquisition of
%  a point on a rotating virtual formation near Sun-Earth L2 with 20 fixed
%  throttleable thrusters. Problem 1: fixed phase, no path constraint.
%  Problem 2: adds the Sun-angle constraint (48). Problem 3: adds the free
%  arrival phase phiTau, solved by multi-start. All three are stated in
%  the non-spinning pointing frame (Sec. 4.1), where the phase enters only
%  the terminal condition (39). Problem 4: the five spacecraft of the
%  formation with a shared arrival time and phase, from the sweep of
%  fleetSweep.m (run it first). Problem 5: Problem 4 with collision
%  avoidance between all spacecraft, from the Problem 4 solution. Problem
%  6: Problem 5 with the free formation centre, from the Problem 5
%  solution (and the map of studies/problem6Sweep, if present). Direct Radau collocation
%  (CasADi/IPOPT) on one uniform mesh, independent forward propagation,
%  Sec. 5.3 figures per problem and a comparison.
%
%  CasADi (with IPOPT) is fetched into external/casadi by setupCasadi.
%  The video is rendered from the saved results by makeVideo.m, the
%  Problem 3 phase sweep by phaseSweep.m.

problems = [1 2 3 4 5 6];               % guidance problems to solve

projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot);
addpath(genpath(fullfile(projectRoot, 'src')));
setupCasadi();

p = lifeParameters();
ref = propagateReference(p, p.tf);
resultsDir = fullfile(projectRoot, 'results');
for k = problems
    if k >= 2, checkSunFeasibility(p, ref); end
    if k == 4
        runProblem4(p, ref, resultsDir);
        continue
    end
    if k == 5
        runProblem5(p, ref, resultsDir);
        continue
    end
    if k == 6
        runProblem6(p, ref, resultsDir);
        continue
    end
    ocp = buildOcp(p, ref, k);
    % Every problem starts from the same initial guess (Sec. 5.2), so the
    % solutions compare 1:1; Problem 3 from every start phase
    starts = [];
    if k < 3
        [sol, info] = solveOcp(ocp, initialGuess(ocp, p), p);
    else
        [sol, info, starts] = solveMultiStart(ocp, p);
    end
    pk = p;                             % the solution's formation phase
    pk.target.phase0 = sol.phase0; pk.phi0 = sol.phase0;
    res = validateSolution(sol, info, ref, pk, k);
    res.multistart = starts;
    outDir = fullfile(resultsDir, sprintf('problem%d', k));
    saveResults(res, ref, pk, outDir);
    plotResults(res, pk, outDir);
    printSummary(res, pk);
end
compareProblems(resultsDir, p);

% Close the pool of Problems 4-6 explicitly (MATLAB crashed shutting it down at exit)
delete(gcp('nocreate'));
