function printProblem6(F, M, p)
%PRINTPROBLEM6 Console summary of Problem 6.
fprintf('\n===== Problem 6 solution: Problem 5 + free formation centre (phiTau fixed at %.3f deg) =====\n', ...
        rad2deg(F.phiFixed));
fprintf('Joint solver         : %s (%d iterations, %.1f s; NLP built in %.1f s)%s\n', F.info.status, ...
        F.info.iter, F.info.wallTime, F.buildTime, ifelse(F.resultIsPolish, ' [phiTau freed]', ''));
fprintf('Offset chi*          : %.4f -> %.2f m along delta_5 = %s m\n', M.chi, M.offsetM, mat2str(F.delta5', 6));
fprintf('Total impulse J6*    : %.4f N s (J5* = %.4f): saving S6 = %.4f N s (%.3f%%)\n', M.J6, M.J5, M.S6, 100*M.S6rel);
fprintf('Fixed phase / free   : J %.4f N s (chi %.4f) / J %.4f N s (chi %.4f, phiTau %.3f deg, %s)\n', ...
        F.fixedPhase.J_Ns, F.fixedPhase.chi, F.polish.J_Ns, F.polish.chi, F.polish.phiTauDeg, F.polish.status);
fprintf('dJ5/dchi at chi = 0  : %.3f N s (multiplier), %.3f N s (forward difference)\n', M.dJdchi0, M.dJdchi0FD);
if ~isempty(M.relaxed)
    fprintf('Without collisions   : J6'' = %.4f N s at chi %.4f, phiTau %.3f deg (Stage A)\n', ...
            M.relaxed.J6_Ns, M.relaxed.chi, M.relaxed.phiTauDeg);
end
fprintf('Min. separation      : %.4f m (spacecraft %d and %d at t = %.1f s, propagated, exact)\n', ...
        M.minSep, M.minSepPair, M.minSepTime);
fprintf('\n i spacecraft            J_6,i    J_5,i    change  arr.   acc\n');
for i = 1:numel(F.res)
    r = F.res{i};
    fprintf('%2d %-18s %9.4f %8.4f %+8.3f %5s %5s\n', i, p.fleet.name(i), M.Ji(i), M.J5i(i), ...
            M.Ji(i) - M.J5i(i), pf(r.term.passAll), pf(r.accepted));
end
fprintf('\n  chi   offset(m)   J6(chi)   dJ/dchi  status\n');
for s = M.sweep
    fprintf('%6.3f %9.1f %10.4f %9.3f  %s\n', s.chi, s.chi*norm(F.delta5), s.J_Ns, s.dJdchi, s.status);
end
for f = fieldnames(M.checks)'
    fprintf('Check %-38s: %s\n', f{1}, pf(M.checks.(f{1})));
end
fprintf('(J tolerance of the cost checks: %.3f N s)\n', M.tolJ);
end

function s = pf(b)
if b, s = 'pass'; else, s = 'FAIL'; end
end

function s = ifelse(c, a, b)
if c, s = a; else, s = b; end
end
