function stage0b_problem6F()
%STAGE0B_PROBLEM6F Problem 6F on the benchmark (Sec. 6.2): Problem 6 with
%   the arrival phase and the centre offset prescribed at the Problem 7
%   optimum (timing probe, N = 100: phiTau = -12.04 deg, chi = 0.0484).
%   Gives the surrogate loss l_sur = J6F/J6 - 1 against the logged
%   Problem 6 optimum (unvalidated) and the gradient g = [dJ/dphiTau,
%   dJ/dchi] from the bound multipliers.
%   Constrained pairs (user decision): those within dmin + 50 m in the
%   Problem 7 solution; afterwards all ten pairs are checked on the
%   propagated trajectories (exact separation minima).
%   CHOICE: the NLP starts from the Problem 5 optimum (results/problem5)
%   with the phase and chi moved to their prescribed values; the solution
%   is saved before the validation runs.
%   Writes results/lut/stage0b/{run.log, solution.mat, summary.json}.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
out = fullfile(root, 'results', 'lut', 'stage0b');
if ~isfolder(out), mkdir(out); end
diary(fullfile(out, 'run.log')); cleanup = onCleanup(@() diary('off'));
p = lifeParameters();
ref = propagateReference(p, p.tf);
J6 = 1386.88;                            % logged Problem 6, unvalidated
phi = deg2rad(-12.035); chi = 0.0484;    % Problem 7 optimum (probe, N = 100)
cp = p.collision;

% Pairs within dmin + 50 m in the Problem 7 solution
Q = load(fullfile(root, 'results', 'lut', 'probe', 'probe.mat'), 'C');
R = Q.C{1}.sStar.R; nK = size(R, 1)/3;
all10 = nchoosek(1:5, 2); sep7 = zeros(10, 1);
for q = 1:10
    sep7(q) = min(vecnorm(reshape(R(:, all10(q,1)) - R(:, all10(q,2)), 3, nK)));
end
pairs = all10(sep7 < cp.dmin + 50, :);
fprintf('Problem 6F at phiTau %.3f deg, chi %.4f\n', rad2deg(phi), chi);
fprintf('Problem 7 pair minima [m]: %s\n', mat2str(sep7', 5));
fprintf('constrained pairs (< dmin + 50 m): %s\n', mat2str(pairs));

P5 = load(fullfile(root, 'results', 'problem5', 'solution.mat'), 'fleet', 'p');
assert(strcmp(fleetKey(P5.p), fleetKey(p)), 'Problem 5 solution has other settings.');
tB = tic;
fo = buildFleetOcp(p, ref, continuationOptions(), pairs, true);
fo = setCollision(fo, cp.dmin, cp.margin);
fo.lbx(2) = phi/pi; fo.ubx(2) = phi/pi;
fo.lbx(fo.iChi) = chi; fo.ubx(fo.iChi) = chi;
buildTime = toc(tB);
fprintf('NLP: %d variables, %d constraints, %d collision rows, built in %.1f s\n', ...
    fo.nW, fo.nG, numel(fo.iCol), buildTime);
w0 = [P5.fleet.x; chi]; w0(2) = phi/pi;
[sols, info] = solveFleetOcp(fo, fo.solver, w0, [], p);
g = [-p.ocp.Jscale*info.phiMultiplier/pi, info.dJdchi];   % [N s/rad, N s]
fprintf('J6F %.4f N s, %s (%d it., %.1f min); J6 (logged) %.2f: l_sur = %.4e\n', ...
    info.J, info.status, info.iter, info.wallTime/60, J6, info.J/J6 - 1);
fprintf('g = [dJ/dphiTau %.3f N s/rad (%.4f N s/deg), dJ/dchi %.3f N s]; terminal-row dJ/dphi sum %.3f N s/rad\n', ...
    g(1), g(1)*pi/180, g(2), sum(info.dJdphi));
fprintf('J_i: %s\n', mat2str(info.Ji, 6));
save(fullfile(out, 'solution.mat'), 'sols', 'info', 'pairs', 'sep7', 'phi', 'chi', 'g', 'J6', 'buildTime', '-v7.3');
fprintf('solution saved\n');

% Validation: every spacecraft, then all ten pairs on the propagated paths
[res, tV] = validateFleet(sols, info, ref, p, 6);
acc = cellfun(@(r) r.accepted, res);
S = separationMinima(res, p, all10);
dMin = arrayfun(@(s) s.dMin, S);
fprintf('validation %.1f min: accepted %s; exact pair minima [m] %s (dmin %.1f)\n', ...
    tV/60, mat2str(acc), mat2str(dMin, 6), cp.dmin);
viol = all10(dMin < cp.dmin, :);
if ~isempty(viol)
    fprintf('VIOLATION: unconstrained pairs below dmin: %s (add and re-solve)\n', mat2str(viol));
end
save(fullfile(out, 'solution.mat'), 'res', 'S', 'dMin', 'acc', '-append');
sm = struct('phiTauDeg', rad2deg(phi), 'chi', chi, 'pairs', pairs, 'J6F', info.J, 'Ji', info.Ji, ...
    'status', info.status, 'iterations', info.iter, 'solveMin', info.wallTime/60, ...
    'J6logged', J6, 'lSur', info.J/J6 - 1, 'dJdphiTau_perRad', g(1), 'dJdchi', g(2), ...
    'accepted', acc, 'pairMinima', dMin, 'violations', viol, 'validationMin', tV/60);
fid = fopen(fullfile(out, 'summary.json'), 'w');
fprintf(fid, '%s', jsonencode(sm, 'PrettyPrint', true)); fclose(fid);
end
