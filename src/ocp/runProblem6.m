function [F, M] = runProblem6(p, ref, resultsDir)
%RUNPROBLEM6 Problem 6 in main.m (Stage B): loads the Problem 5 solution
%   (results/problem5/solution.mat, matching settings) and, if present, the
%   relaxed Stage A result (results/problem6/relaxed.mat from
%   studies/problem6Sweep.m), solves Problem 6 with collision avoidance
%   (solveProblem6), verifies it (problem6Metrics) and writes the outputs
%   to results/problem6/.
f5 = fullfile(resultsDir, 'problem5', 'solution.mat');
if ~isfile(f5)
    error('LIFE:noProblem5', 'Problem 6 starts from Problem 5: run main with problem 5 first (%s missing).', f5);
end
P5 = load(f5, 'fleet', 'metrics', 'p');
if ~strcmp(fleetKey(P5.p), fleetKey(p))
    error('LIFE:staleProblem5', '%s was computed with other settings than lifeParameters(); rerun Problem 5.', f5);
end
outDir = fullfile(resultsDir, 'problem6');
fA = fullfile(outDir, 'relaxed.mat'); A = [];
if isfile(fA)
    d = load(fA, 'relaxed'); A = d.relaxed;
else
    fprintf('No %s: Problem 6 without the relaxed map (run studies/problem6Sweep).\n', fA);
end
tAll = tic;
feas = checkCollisionFeasibility(p);
F = solveProblem6(p, ref, P5, A);
M = problem6Metrics(F, P5, A, p, feas);
saveProblem6(F, M, ref, p, outDir);
plotFleet(F, struct('tau', M.tau, 'cls', M.cls), [], p, outDir, ...
          {'fleet_trajectories', 'fleet_tracking', 'fleet_sun', 'fleet_thrust'});
plotProblem6(F, M, P5, A, p, outDir);
printProblem6(F, M, p);
fprintf('Problem 6 (starts, sweep, checks, validation, outputs): %.1f min\n', toc(tAll)/60);
end
