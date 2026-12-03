function M = problem6Metrics(F, P5, A, p, feas)
%PROBLEM6METRICS Quantities and checks of Problem 6 (Secs. 4.7, 5.2) from
%   the validated solution F (solveProblem6), the Problem 5 solution P5
%   (fleet, metrics), the relaxed Stage A result A ([] if absent) and the
%   formation check feas:
%   - chi*, the offset chi* delta_5 [m], the saving S6 = J5* - J6*, the
%     shift of impulse between combiner and collectors;
%   - dJ5*/dchi at chi = 0 from the chi-bound multiplier against the
%     forward difference of the sweep; the sweep J6(chi) at the fixed phase;
%   - collision verification as in Problem 5 (collocation, exact minima of
%     all ten pairs on the propagated trajectories);
%   - checks: chi = 0 reproduces J5*, J6* <= J5*, J6* <= the sweep minimum
%     (its resolution), every spacecraft accepted against the shifted
%     targets. Same tolerance as Problem 5: 1e-4 J4* for costs, 10% for the
%     derivative.
cp = p.collision; nS = numel(F.res);
M.J6 = F.info.J; M.J5 = P5.fleet.info.J;
M.Ji = cellfun(@(r) r.J, F.res); M.J5i = cellfun(@(r) r.J, P5.fleet.res);
M.dmi = M.Ji/(p.g0*p.Isp); M.dm = sum(M.dmi);
M.S6 = M.J5 - M.J6; M.S6rel = M.S6/M.J5;
M.chi = F.info.chi; M.offset = M.chi*F.delta5; M.offsetM = norm(M.offset);
M.tau = F.info.tau; M.phiTau = F.info.phiTau;
M.accepted = cellfun(@(r) r.accepted, F.res);
M.cls = cellfun(@(r) pathClass(r.sun.azimuth), F.res);
M.feasibility = feas;
M.tolJ = 1e-4*P5.metrics.J4;
sw = F.sweep; ok = [sw.success];
M.sweep = sw;
M.dJdchi0 = F.atZero.dJdchi;
i1 = find([sw.chi] > 0 & ok, 1);
M.dJdchi0FD = (sw(i1).J_Ns - sw(1).J_Ns)/sw(i1).chi;      % forward difference
M.relaxed = [];
if ~isempty(A)
    M.relaxed = struct('J6_Ns', A.J6relaxed, 'chi', A.chiRelaxed, 'phiTauDeg', rad2deg(A.phiRelaxed));
end

% Collision verification (as Problem 5)
cs = F.colloc; pairs = F.pairs;
M.colloc = struct('minPerPair', cs.minPerPair, 'bound', cs.bound, 'slackAtActiveM', cs.slackAtActive);
M.activePairs = pairs(any(cs.active, 2), :);
allPairs = nchoosek(1:nS, 2);
M.minima = separationMinima(F.res, p, allPairs);
[M.minSep, km] = min([M.minima.dMin]);
M.minSepPair = M.minima(km).pair; M.minSepTime = M.minima(km).tMin;
t = F.res{1}.prop.t;
D = zeros(size(allPairs, 1), numel(t));
for k = 1:size(allPairs, 1)
    D(k, :) = vecnorm(F.res{allPairs(k,1)}.prop.xP(8:10,:) - F.res{allPairs(k,2)}.prop.xP(8:10,:));
end
M.dist = struct('t', t, 'pairs', allPairs, 'D', D, 'min', M.minSep, 'minPair', M.minSepPair, ...
                'minTime', M.minSepTime);

c.formations_satisfy_dmin = feas.ok;
c.collocation_separations_ge_bound = min(cs.minPerPair) >= cs.bound - 1e-3;
c.propagated_min_separation_ge_dmin = M.minSep >= cp.dmin;
c.chi0_reproduces_J5 = F.atZero.success && abs(F.atZero.J_Ns - M.J5) <= M.tolJ;
c.J6_le_J5 = M.J6 <= M.J5 + M.tolJ;
c.sweep_converged = all(ok);
c.J6_le_sweep_min = F.fixedPhase.J_Ns <= min([sw(ok).J_Ns]) + M.tolJ;
c.dJdchi0_matches_forward_difference = abs(M.dJdchi0 - M.dJdchi0FD) <= 0.1*max(abs([M.dJdchi0, M.dJdchi0FD]));
c.solve_succeeded = F.info.success;
c.all_spacecraft_accepted = all(M.accepted);
M.checks = c;
% Expectations of Sec. 5.1 (reported, not enforced)
e.interior_chi = M.chi > 1e-6 && M.chi < 1 - 1e-6;
e.chi_near_straight_line_estimate = abs(M.chi - p.centre.chiStart) <= 0.05;
if ~isempty(A), e.J6_ge_relaxed = M.J6 >= A.J6relaxed - M.tolJ; end
M.expectations = e;
end
