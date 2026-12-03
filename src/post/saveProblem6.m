function saveProblem6(F, M, ref, p, outDir)
%SAVEPROBLEM6 Machine-readable outputs of Problem 6 in outDir:
%   solution.mat (fleet, metrics, p), summary.json, chi_sweep.json, and
%   scI/ per spacecraft (saveSpacecraft).
if ~isfolder(outDir), mkdir(outDir); end
fleet = F; metrics = M;
save(fullfile(outDir, 'solution.mat'), 'fleet', 'metrics', 'p', '-v7.3');
s.problem = 6;
s.status = F.info.status; s.iterations = F.info.iter; s.solve_time_s = F.info.wallTime;
s.nlp_build_time_s = F.buildTime; s.validation_time_s = F.validationTime;
s.phi_tau_fixed_deg = rad2deg(F.phiFixed); s.result_is_free_phase_polish = F.resultIsPolish;
s.tau_s = M.tau; s.phi_tau_deg = rad2deg(M.phiTau);
s.chi = M.chi; s.offset_m = M.offset; s.offset_norm_m = M.offsetM; s.delta5_m = F.delta5;
s.total_impulse_Ns = M.J6; s.propellant_kg = M.dm;
s.J5_Ns = M.J5; s.S6_Ns = M.S6; s.S6_relative = M.S6rel;
s.dJ5_dchi_at_0_multiplier_Ns = M.dJdchi0; s.dJ5_dchi_at_0_forward_difference_Ns = M.dJdchi0FD;
s.fixed_phase = F.fixedPhase; s.free_phase_polish = F.polish; s.at_chi0 = F.atZero;
s.relaxed_stage_A = M.relaxed;
s.active_pairs = M.activePairs; s.collocation = M.colloc;
s.min_separation = struct('m', M.minSep, 'pair', M.minSepPair, 't_s', M.minSepTime);
s.separation_minima = M.minima;
for i = numel(F.res):-1:1
    r = F.res{i};
    sc(i) = struct('spacecraft', i, 'name', p.fleet.name(i), 'J_Ns', M.Ji(i), 'J5_Ns', M.J5i(i), ...
        'propellant_kg', M.dmi(i), 'terminal', rmfield(r.term, {'pass', 'passAll'}), ...
        'terminal_pass', r.term.passAll, 'sun_max_violation_deg', r.sun.maxViolDeg, ...
        'absolute_model_check_pass', r.absPass, 'accepted', r.accepted);
end
s.spacecraft = sc;
s.checks = M.checks; s.check_tolerance_J_Ns = M.tolJ; s.expectations = M.expectations;
s.starts = F.starts; s.chi_sweep = rmfield(F.sweep, 'Ji');
writeText(fullfile(outDir, 'summary.json'), jsonencode(s, 'PrettyPrint', true));
writeText(fullfile(outDir, 'chi_sweep.json'), jsonencode(F.sweep, 'PrettyPrint', true));
saveSpacecraft(F.res, ref, outDir);
end

function writeText(file, txt)
fid = fopen(file, 'w'); fprintf(fid, '%s', txt); fclose(fid);
end
