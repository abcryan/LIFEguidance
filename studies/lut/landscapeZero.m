function landscapeZero()
%LANDSCAPEZERO Relaxation cost J7(Delta phi, chi) without slew and without
%   baseline change (Theta = 0, rho = 1, psi0 = 15 deg, B0 = lutB0Node(1)),
%   chi over its whole range [0, 1]: the first panel of the paper's cost
%   landscape figure. Same struct as landscape2d (no table marker).
%   Writes results/lut/landscape2d/land2d_zero.mat.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
p = lifeParameters(); ref = propagateReference(p, p.tf); st = p7Settings(p);
B0 = lutB0Node(1); psi0 = 15;
rc = canonicalPlacement(0, deg2rad(psi0), B0, B0, p, ref);
o = p7Optimum(rc, ref, st, p);
dphi = deg2rad(-180:5:175); chi = 0:0.05:1;
[DD, XX] = ndgrid(dphi, chi); J = NaN(size(DD)); opt = st.opt; prob = o.prob;
phis = rc.toPhiTau(DD(:)', p.tf); xs = XX(:)'; t0 = tic;
gcp();
parfor m = 1:numel(DD)
    try
        J(m) = p7EvalAt(prob, phis(m), xs(m), opt);
    catch
        J(m) = NaN;
    end
end
L = struct('name', 'zero', 'Theta', 0, 'psi0', psi0, 'rho', 1, 'crosses', false, ...
    'dphi', dphi, 'chi', chi, 'J', J, 'J7', o.J, 'dphi7', o.dphi, 'chi7', o.chi, ...
    'land', o.land, 'minima', o.minima, 'dphiTab', NaN, 'chiTab', NaN, 'd5', norm(rc.delta5));
[jm, im] = min(J(:));
fprintf('[landZero] %d/%d finite, grid min %.3f at (%.0f deg, %.2f) vs J7* %.3f at (%.1f deg); spread over chi at best phase %.2e; %.1f min\n', ...
    nnz(isfinite(J)), numel(J), jm, rad2deg(DD(im)), XX(im), o.J, rad2deg(o.dphi), ...
    max(J(mod(im - 1, numel(dphi)) + 1, :))/jm - 1, toc(t0)/60);
save(fullfile(root, 'results', 'lut', 'landscape2d', 'land2d_zero.mat'), 'L');
end
