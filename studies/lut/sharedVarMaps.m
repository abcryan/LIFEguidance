function sharedVarMaps()
%SHAREDVARMAPS Optimal shared variables of Problem 7 at the table nodes and
%   how much each reduced parameter set costs (reads production/tables.mat,
%   no solves, a few seconds).
%   Figure sharedVars_maps.png: optimal Delta phi and chi over (Theta, psi0),
%   one column per rho. Figure sharedVars_lines.png: the same against Theta,
%   one line per psi0 (the line spread is the psi0 dependence).
%   Reduced tables: one grid phase per group (chosen to minimise the mean
%   loss), chi re-optimised at that phase; loss = J(phase)/min J - 1 over
%   the 36 grid phases of the collision landscape. The landscape is exact
%   within 1 % of its minimum (skip rule), so losses above 1 % are lower
%   bounds. Writes results/lut/production/{sharedVars_*.png, sharedVars.json}.
here = fileparts(mfilename('fullpath'));
out = fullfile(here, '..', '..', 'results', 'lut', 'production');
S = load(fullfile(out, 'tables.mat'), 'grid', 'Jc', 'Xc');
g = S.grid; Jc = S.Jc; Xc = S.Xc;
[nT, nP, nR, nF] = size(Jc);
th = rad2deg(g.Theta); ps = rad2deg(g.psi0); dg = g.dphi;

% Optimum per node: best grid phase, parabolic refinement as in lutQuery
h = 2*pi/nF;
[Jmin, k] = min(Jc, [], 4);
dphi = zeros(nT, nP, nR); chi = dphi;
for i = 1:numel(k)
    [a, b, c] = ind2sub([nT nP nR], i);
    Jg = squeeze(Jc(a, b, c, :))';
    kk = k(i);
    Jm = Jg(mod(kk - 2, nF) + 1); J0 = Jg(kk); Jp = Jg(mod(kk, nF) + 1);
    den = Jm - 2*J0 + Jp; x = 0;
    if den > 0, x = max(-1, min(1, 0.5*(Jm - Jp)/den)); end
    dphi(i) = mod(dg(kk) + x*h + pi, 2*pi) - pi;
    chi(i) = Xc(a, b, c, kk);
end
dphiDeg = rad2deg(dphi);
L = Jc./Jmin - 1;                          % loss of every grid phase

% Reduced tables: which parameters the phase may depend on
sets = {'Theta,psi0,rho', [1 2 3]; 'Theta,rho', [1 3]; 'Theta,psi0', [1 2]; ...
        'Theta', 1; 'constant', []};
regions = {'all', true(1, nT); 'Theta<20', th < 20; ...
           'Theta 20-100', th >= 20 & th <= 100; 'Theta>100', th > 100};
R = struct();
fprintf('%-16s', 'phase depends on');
for r = 1:size(regions, 1), fprintf(' | %-22s', regions{r, 1}); end
fprintf('\n');
for s = 1:size(sets, 1)
    keep = sets{s, 2};
    Lr = reducedLoss(L, keep);
    key = matlab.lang.makeValidName(sets{s, 1});
    fprintf('%-16s', sets{s, 1});
    for r = 1:size(regions, 1)
        v = Lr(regions{r, 2}, :, :); v = v(:);
        st = struct('mean', mean(v), 'p90', prctile(v, 90), 'max', max(v), ...
                    'fracBelowHalfEps', mean(v <= 0.005));
        R.(key).(matlab.lang.makeValidName(regions{r, 1})) = st;
        fprintf(' | mean %5.2f%% max %5.2f%%', 100*st.mean, 100*st.max);
    end
    fprintf('\n');
end

% Spread of the optimum across psi0 and rho at each Theta
spreadPsi = zeros(nT, nR); spreadRho = zeros(nT, nP);
for a = 1:nT
    for c = 1:nR, spreadPsi(a, c) = circRange(dphiDeg(a, :, c)); end
    for b = 1:nP, spreadRho(a, b) = circRange(dphiDeg(a, b, :)); end
end
chiStats = struct('median', median(chi(:)), 'p10', prctile(chi(:), 10), ...
                  'p90', prctile(chi(:), 90), 'max', max(chi(:)));
fprintf('chi at the node optima: median %.3f, p10 %.3f, p90 %.3f, max %.3f\n', ...
        chiStats.median, chiStats.p10, chiStats.p90, chiStats.max);
fprintf('Delta phi range over psi0 per (Theta, rho) [deg], rows Theta:\n');
disp(round([th(:) spreadPsi]));
fprintf('Delta phi range over rho per (Theta, psi0) [deg], median over psi0:\n');
disp(round([th(:) median(spreadRho, 2)]));

J = struct('reduced', R, 'chi', chiStats, 'ThetaDeg', th, ...
           'dphiRangeOverPsi0Deg', spreadPsi, 'dphiRangeOverRhoDeg', spreadRho);
fid = fopen(fullfile(out, 'sharedVars.json'), 'w');
fprintf(fid, '%s', jsonencode(J, PrettyPrint=true)); fclose(fid);

% Figure 1: maps over (Theta, psi0), one column per rho
rhoLab = arrayfun(@(r) sprintf('\\rho = %s', rats(r, 4)), g.rho, 'UniformOutput', false);
f1 = figure('Visible', 'off', 'Position', [0 0 1500 620]);
tl = tiledlayout(f1, 2, nR, TileSpacing='compact', Padding='compact');
for c = 1:nR
    ax = nexttile(tl, c);
    imagesc(ax, th, ps, dphiDeg(:, :, c)'); axis(ax, 'xy');
    colormap(ax, hsv(256)); clim(ax, [-180 180]);
    title(ax, rhoLab{c}); if c == 1, ylabel(ax, '\psi_0 [deg]'); end
    if c == nR, cb = colorbar(ax); cb.Label.String = '\Delta\phi^* [deg]'; end
end
for c = 1:nR
    ax = nexttile(tl, nR + c);
    imagesc(ax, th, ps, chi(:, :, c)'); axis(ax, 'xy');
    colormap(ax, parula(256)); clim(ax, [0 0.3]);
    xlabel(ax, '\Theta [deg]'); if c == 1, ylabel(ax, '\psi_0 [deg]'); end
    if c == nR, cb = colorbar(ax); cb.Label.String = '\chi^* (clipped at 0.3)'; end
end
title(tl, 'Optimal shared variables at the table nodes (collision problem)');
exportgraphics(f1, fullfile(out, 'sharedVars_maps.png'), Resolution=130);

% Figure 2: against Theta, one line per psi0
f2 = figure('Visible', 'off', 'Position', [0 0 1500 620]);
tl = tiledlayout(f2, 2, nR, TileSpacing='compact', Padding='compact');
cmap = hsv(nP);
for c = 1:nR
    ax = nexttile(tl, c); hold(ax, 'on'); grid(ax, 'on');
    for b = 1:nP
        plot(ax, th, dphiDeg(:, b, c), '.-', Color=cmap(b, :), MarkerSize=10);
    end
    ylim(ax, [-180 180]); yticks(ax, -180:90:180); title(ax, rhoLab{c});
    if c == 1, ylabel(ax, '\Delta\phi^* [deg]'); end
    ax = nexttile(tl, nR + c); hold(ax, 'on'); grid(ax, 'on');
    for b = 1:nP
        plot(ax, th, chi(:, b, c), '.-', Color=cmap(b, :), MarkerSize=10);
    end
    ylim(ax, [0 0.3]); xlabel(ax, '\Theta [deg]');
    if c == 1, ylabel(ax, '\chi^* (clipped at 0.3)'); end
end
lg = legend(ax, compose('\\psi_0 = %d°', round(ps)), NumColumns=1);
lg.Layout.Tile = 'east';
title(tl, 'Optimal shared variables vs slew angle (one line per \psi_0)');
exportgraphics(f2, fullfile(out, 'sharedVars_lines.png'), Resolution=130);
end

function Lr = reducedLoss(L, keep)
% One grid phase per group of the kept dimensions (minimum mean loss over
% the dropped ones); returns the loss of that phase at every node.
sz = size(L); drop = setdiff(1:3, keep);
M = L; for d = drop, M = mean(M, d); end
[~, kBest] = min(M, [], 4);                 % size 1 in the dropped dims
kBest = repmat(kBest, [sz(1:3)./size(kBest, 1:3)]);
idx = sub2ind(sz, (1:sz(1))' .* ones(sz(1:3)), ...
              (1:sz(2)) .* ones(sz(1:3)), ...
              reshape(1:sz(3), 1, 1, []) .* ones(sz(1:3)), kBest);
Lr = L(idx);
end

function r = circRange(a)
% Smallest arc [deg] that contains all angles a.
a = sort(mod(a(:), 360)); gaps = diff([a; a(1) + 360]);
r = 360 - max(gaps);
end
