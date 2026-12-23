function landscape2d(smoke)
%LANDSCAPE2D Relaxation cost J7(Delta phi, chi) on a grid for three Stage 7
%   reconfigurations (paper figure on the cost landscape): T15 (small slew),
%   S069 (next to the branch point of the switching curve) and the benchmark
%   (large slew). Each grid point is one Problem 7 evaluation with the phase
%   and the offset prescribed (p7EvalAt: cone program, collision SCP where a
%   pair crosses). The stored Stage 7 optimum (P7s) and table values are
%   copied for the markers. No Problem 6 solves.
%   Writes results/lut/landscape2d/land2d.mat (landscape2d_smoke for a
%   12 x 4 grid).
if nargin < 1, smoke = false; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); addpath(fullfile(root, 'studies', 'lut'));
sfx = ''; if smoke, sfx = '_smoke'; end
out = fullfile(root, 'results', 'lut', ['landscape2d' sfx]);
if ~isfolder(out), mkdir(out); end
setupCasadi();
p = lifeParameters(); ref = propagateReference(p, p.tf); st = p7Settings(p);
C = stage7Cases(p, ref);
names = {'T15', 'S069', 'bench'};
dphi = deg2rad(-180:5:175); chi = 0:0.02:0.30;
if smoke, dphi = deg2rad(-180:30:150); chi = [0 0.1 0.2 0.3]; end
gcp();
t0 = tic;
L = struct([]);
for c = 1:numel(names)
    cs = C(strcmp({C.name}, names{c})); rc = cs.rc;
    prob = p7SocpSetup(linearModel(rc.p, ref, st.N, st.Mc), rc, st.Fmax);
    [DD, XX] = ndgrid(dphi, chi); J = NaN(size(DD)); opt = st.opt; tf = p.tf;
    phis = rc.toPhiTau(DD(:)', tf); xs = XX(:)';
    parfor m = 1:numel(DD)
        try
            J(m) = p7EvalAt(prob, phis(m), xs(m), opt);
        catch
            J(m) = NaN;
        end
    end
    S7 = load(fullfile(root, 'results', 'lut', 'stage7', [names{c} '.mat']), 'R', 'P7s');
    U = load(fullfile(root, 'results', 'lut', 'stage7', [names{c} '_table.mat']), 'U');
    q = struct('name', names{c}, 'Theta', S7.R.ThetaDeg, 'psi0', S7.R.psi0Deg, 'rho', S7.R.rho, ...
        'crosses', cs.crosses, 'dphi', dphi, 'chi', chi, 'J', J, ...
        'J7', S7.P7s.J, 'dphi7', S7.P7s.dphi, 'chi7', S7.P7s.chi, ...
        'land', S7.P7s.land, 'minima', S7.P7s.minima, ...
        'dphiTab', deg2rad(U.U.dphiTabDeg), 'chiTab', U.U.chiTab);
    L = [L, q]; %#ok<AGROW>
    [jm, im] = min(J(:));
    fprintf('[land2d] %s: %d/%d finite, grid min %.2f N s at (%.0f deg, %.2f) vs J7* %.2f at (%.1f deg, %.3f); %.1f min\n', ...
        names{c}, nnz(isfinite(J)), numel(J), jm, rad2deg(DD(im)), XX(im), q.J7, rad2deg(q.dphi7), q.chi7, toc(t0)/60);
end
save(fullfile(out, 'land2d.mat'), 'L');
fprintf('== land2d done in %.1f min\n', toc(t0)/60);
end
