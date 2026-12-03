function out = centreChainWorker(C, p, ref, i, phi, chis, w0)
%CENTRECHAINWORKER Problem 6 without collisions, separable form: spacecraft
%   i at the fixed phase phi (tau = tf) for each centre offset chi in chis,
%   a continuation from w0 (its Problem 4 sweep solution, chi = 0), each
%   solve started from the previous one (also from an acceptable-level
%   iterate; from w0 again after a failure).
%   C: parallel.pool.Constant of the parametric Problem 3 OCP with the
%   offset parameter (buildOcp(p, ref, 3, true, true)).
d5 = centreLine(p);
w = w0;
out = struct('chi', num2cell(chis), 'J', NaN, 'status', "", 'success', false, ...
             'iter', 0, 'time', 0, 'w', []);
for k = 1:numel(chis)
    pc = p; pc.centreOffset = chis(k)*d5;
    r = solveSubproblem(C.Value, pc, ref, i, phi, p.tf, w);
    out(k).J = r.J; out(k).status = r.status; out(k).success = r.success;
    out(k).iter = r.iter; out(k).time = r.time;
    if r.success, out(k).w = r.w; end
    % continue from a nearly converged iterate (Solved_To_Acceptable_Level)
    % too, so that one step that misses the 1e-8 tolerance does not restart
    % the chain from chi = 0; only Solve_Succeeded counts as a map value
    if r.success || r.status == "Solved_To_Acceptable_Level", w = r.w; else, w = w0; end
end
end
