function A = runCentreSweep(p, ref, S, chis)
%RUNCENTRESWEEP Problem 6 without collision avoidance (Stage A): the fleet
%   problem with free centre offset still separates for fixed (tau, phi,
%   chi) into five single-spacecraft subproblems. On the pool, for every
%   phase of the Problem 4 sweep S and every spacecraft, a continuation over
%   chis (> 0) from its Problem 4 sweep solution (chi = 0, the attitude
%   class that won there), with continuationOptions. Gives the map
%   J6'(phi, chi) = sum_i J_i(tf, phi, chi) (A.J, phases x chis, with
%   chi = 0 from S), per spacecraft (A.Ji) and the subproblem solutions.
nS = numel(p.fleet.point); nP = numel(S.phis);
chis = chis(chis > 0);
pc = p; pc.ocp.ipopt.print_level = 0;
cont = continuationOptions();
for f = fieldnames(cont)', pc.ocp.ipopt.(f{1}) = cont.(f{1}); end
pool = fleetPool(p);
fprintf('Problem 6 (no collisions): centre-offset sweep on %d workers, %d phases x %d spacecraft x %d offsets\n', ...
        pool.NumWorkers, nP, nS, numel(chis));
C = parallel.pool.Constant(@() buildOcp(pc, ref, 3, true, true));
t0 = tic; k = 0; who = zeros(nP*nS, 2);
for m = 1:nP
    for i = 1:nS
        k = k + 1; who(k, :) = [m i];
        F(k) = parfeval(pool, @centreChainWorker, 1, C, pc, ref, i, S.phis(m), chis, S.sub{m, i}.w); %#ok<AGROW>
    end
end
R = fetchOutputs(F, 'UniformOutput', false);
clear C
A.chis = [0, chis]; A.phis = S.phis; A.isPresc = S.isPresc;
A.Ji = NaN(nP, numel(A.chis), nS); A.Ji(:, 1, :) = reshape(S.Jbest, nP, 1, nS);
A.status = strings(nP, numel(A.chis), nS); A.status(:, 1, :) = "Problem 4 sweep";
A.w = cell(nP, numel(A.chis), nS);
for k = 1:numel(R)
    m = who(k, 1); i = who(k, 2);
    A.w{m, 1, i} = S.sub{m, i}.w;
    for c = 1:numel(chis)
        q = R{k}(c);
        A.status(m, c + 1, i) = q.status;
        if q.success, A.Ji(m, c + 1, i) = q.J; A.w{m, c + 1, i} = q.w; end
    end
end
A.J = sum(A.Ji, 3);                     % NaN where a subproblem failed
A.nFailed = nnz(isnan(A.Ji(:, 2:end, :)));
A.wallTime = toc(t0);
fprintf('Centre-offset sweep: %.1f min, %d of %d subproblem solves failed\n', A.wallTime/60, ...
        A.nFailed, nP*nS*numel(chis));
end
