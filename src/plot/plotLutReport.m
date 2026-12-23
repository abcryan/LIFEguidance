function plotLutReport(smoke)
%PLOTLUTREPORT Figures and numbers of the Section 6 report (plan of
%   2026-12-18) from stored results only (no solves):
%     fig_landscape  phase landscapes along the slices (results/lut/slices)
%     fig_phase      Delta phi* over (Theta, psi0) from the adaptive table,
%                    the kinematic predictor, the rho effect, the minimum gap
%     fig_chi        chi* of the test points and the constant-chi loss
%     fig_drop       loss of tables that ignore inputs, by Theta band
%     fig_ecdf       loss of the adaptive, coarse and direct tables
%     fig_p6         Problem 7 vs Problem 6 (results/lut/stage7)
%   and numbers.tex (LaTeX macros used by report.tex). Each part is
%   skipped with a message if its data is missing.
%   Writes results/lut/report/{fig_*.pdf, numbers.tex, figures.flag}.
if nargin < 1, smoke = false; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src')));
res = fullfile(root, 'results', 'lut');
sfx = ''; if smoke, sfx = '_smoke'; end
out = fullfile(res, ['report' sfx]);
if ~isfolder(out), mkdir(out); end
p = lifeParameters();
N = containers.Map();                     % LaTeX macros: name -> text
set(groot, 'defaultAxesFontSize', 8, 'defaultTextFontSize', 8, 'defaultAxesTickLabelInterpreter', 'tex', ...
    'defaultLineLineWidth', 1);
cleanup = onCleanup(@() set(groot, 'defaultAxesFontSize', 'remove', 'defaultTextFontSize', 'remove', ...
    'defaultAxesTickLabelInterpreter', 'remove', 'defaultLineLineWidth', 'remove'));
T = []; tests = [];
f = fullfile(res, ['adaptive' sfx], 'tree.mat');
if isfile(f), L = load(f, 'T'); T = L.T; end
f = fullfile(res, ['final3' sfx], 'tests.mat');            % final table (round 4), seed 9
if ~isfile(f), f = fullfile(res, ['final2' sfx], 'tests.mat'); end   % round-3 table, seed 8
if ~isfile(f), f = fullfile(res, ['final' sfx], 'tests.mat'); end
if isfile(f), L = load(f, 'tests', 'D', 'st'); tests = L; end
f8 = fullfile(res, ['final2' sfx], 'tests.mat');           % seed 8 on the table before round 4
if isfile(f8) && ~strcmp(f8, f), L = load(f8, 'tests'); step('seed8', @() numSeed8(L.tests, N)); end
f1 = fullfile(res, ['final' sfx], 'tests.mat');            % round-1 table, seed 7
if isfile(f1) && ~strcmp(f1, f), L = load(f1, 'tests'); step('round1', @() numRound1(L.tests, N)); end
step('landscape', @() figLandscape(fullfile(res, ['slices' sfx], 'slices.mat'), out, N));
step('phase', @() figPhase(T, p, out, N));
step('landscape (paper column)', @() figLandscape(fullfile(res, ['slices' sfx], 'slices.mat'), out, N, true));
step('chi', @() figChi(tests, out, N));
step('drop', @() figDrop(tests, out, N));
step('ecdf', @() figEcdf(tests, out, N));
step('drop (paper column)', @() figDrop(tests, out, N, true));
step('ecdf (paper column)', @() figEcdf(tests, out, N, true));
step('shared variables (report)', @() figShared(T, p, out, N));
step('landscape 2-D (paper)', @() figLandscape2d(fullfile(res, ['landscape2d' sfx], 'land2d.mat'), out, N, fullfile(res, 'stage7'), T));
step('optimum grid (paper)', @() figOptGrid(fullfile(res, ['optGrid' sfx], 'optgrid.mat'), T, p, out, N));
step('loss table (paper)', @() tableLint(tests, out, N));
step('switching curve (paper)', @() figSwitch(T, tests, out));
step('p6', @() figP6(fullfile(res, 'stage7'), out, N));
step('p6val', @() figP6val(fullfile(res, 'stage7'), out, N));
step('stage0', @() numStage0(fullfile(res, 'stage0', 'stage0.mat'), N));
step('risk', @() numRisk(fullfile(res, 'riskRule', 'risk.mat'), N));
step('tree', @() numTree(T, N));
fi = fullfile(res, ['final3' sfx], 'identity.mat'); if ~isfile(fi), fi = fullfile(res, ['final' sfx], 'identity.mat'); end
step('identity', @() numIdentity(fi, N));
step('tree1', @() numTree1(fullfile(res, ['adaptive' sfx], 'tree_round1.mat'), N));
writeNumbers(N, fullfile(out, 'numbers.tex'));
fid = fopen(fullfile(out, 'figures.flag'), 'w'); fclose(fid);
end

function step(name, fun)
try
    fun();
    fprintf('[report] %s done\n', name);
catch e
    fprintf('[report] %s skipped: %s\n', name, e.message);
end
end

%% ------------------------------------------------------------------ figures
function figLandscape(file, out, N, col)
% col: paper version, slices 1 and 3 stacked (fig_landscape_col.pdf)
if nargin < 4, col = false; end
L = load(file, 'S'); S = L.S;
ttl = {'\psi_0 = 75\circ (switching)', '\psi_0 = 150\circ (neutral)', '\Theta = 140\circ'};
if col
    f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 8.8 10]);
    tl = tiledlayout(f, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    sl = [1 3]; ttl = {'(a) \psi_0 = 75\circ, \rho = 1', '', '(b) \Theta = 140\circ, \rho = 1'};
else
    f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17.5 6]);
    tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    sl = 1:3;
end
for a = sl
    ax = nexttile(tl);
    R = S(a).res; ok = arrayfun(@(r) isempty(r.error), R); R = R(ok);
    if a < 3, x = rad2deg([R.Theta]); xl = '\Theta [deg]'; else, x = rad2deg([R.psi0]); xl = '\psi_0 [deg]'; end
    dp = rad2deg(R(1).land.dphi);
    Z = cell2mat(arrayfun(@(r) r.land.J(:)'/r.J - 1, R(:), 'UniformOutput', false))';
    imagesc(ax, x, dp, log10(max(100*Z, 1e-2)));
    set(ax, 'YDir', 'normal'); hold(ax, 'on');
    for k = 1:numel(R)                    % local minima within 5 % of the optimum
        m = R(k).minima;
        if isempty(m), continue, end
        sel = m.J/R(k).J - 1 < 0.05;
        plot(ax, x(k)*ones(1, sum(sel)), rad2deg(m.dphi(sel)), '.', 'Color', [1 1 1], 'MarkerSize', 5);
    end
    plot(ax, x, rad2deg([R.dphi]), 'k.', 'MarkerSize', 7);
    clim(ax, [-2 2]); colormap(ax, flipud(gray(256)).^0.6 .* [0.35 0.55 0.85] + (1 - flipud(gray(256)).^0.6).*[1 1 1]);
    xlabel(ax, xl); title(ax, ttl{a}, 'FontWeight', 'normal');
    if a == 1 || col, ylabel(ax, '\Delta\phi [deg]'); end
    yticks(ax, -180:90:180); axis(ax, 'tight');
end
cb = colorbar(ax); cb.Layout.Tile = 'east';
if col, cb.Layout.Tile = 'north'; cb.Orientation = 'horizontal'; end
cb.Ticks = -2:2; cb.TickLabels = {'0.01', '0.1', '1', '10', '100'}; cb.Label.String = 'J_7/J_7^* - 1 [%]';
if col, save1(f, fullfile(out, 'fig_landscape_col.pdf')); return, end
save1(f, fullfile(out, 'fig_landscape.pdf'));
l36 = [S(1).res.loss36, S(2).res.loss36, S(3).res.loss36];
N('SliceLossMax') = pct(max(l36)); N('SliceN') = sprintf('%d', numel(l36));
end

function figPhase(T, p, out, N)
assert(~isempty(T), 'no adaptive table');
th = deg2rad(0:0.5:170); ps = deg2rad(0:1:179);
th = th(th >= min(T.L(:, 1)) - 1e-9 & th <= max(T.L(:, 2)) + 1e-9);   % the tree's domain
ps = ps(ps >= min(T.L(:, 3)) - 1e-9 & ps <= max(T.L(:, 4)) + 1e-9);
[D1, C1, G1] = queryGrid(T, th, ps, 1);
D4 = queryGrid(T, th, ps, 4); Dq = queryGrid(T, th, ps, 0.25);
ref = propagateReference(p, p.tf);
thg = deg2rad(0:2:170); psg = deg2rad(0:3:177); Dg = zeros(numel(psg), numel(thg));
for i = 1:numel(thg)
    for j = 1:numel(psg)
        rc = canonicalPlacement(thg(i), psg(j), 50, 50, p, ref);
        Dg(j, i) = geoPhase(rc, p, 0.06);
    end
end
cyc = cyclicMap();
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17.5 12]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl);
imagesc(ax, rad2deg(th), rad2deg(ps), rad2deg(D1)); hold(ax, 'on');
drawCells(ax, T); drawJumps(ax, th, ps, D1);
fmtMap(ax, cyc, [-180 180], '(a) \Delta\phi^* table, \rho = 1');
ax = nexttile(tl);
imagesc(ax, rad2deg(thg), rad2deg(psg), rad2deg(Dg)); hold(ax, 'on'); drawJumps(ax, thg, psg, Dg);
fmtMap(ax, cyc, [-180 180], '(b) kinematic predictor \Delta\phi_{kin}');
cb = colorbar(ax); cb.Label.String = '\Delta\phi [deg]'; cb.Ticks = -180:90:180;
ax = nexttile(tl);
dR = rad2deg(wrap(D4 - Dq));
imagesc(ax, rad2deg(th), rad2deg(ps), dR);
fmtMap(ax, redBlue(), [-90 90], '(c) \Delta\phi^*(\rho = 4) - \Delta\phi^*(\rho = 1/4)');
cb = colorbar(ax); cb.Label.String = '[deg]';
ax = nexttile(tl);
Gl = log10(max(100*G1, 1e-2)); Gl(~isfinite(G1)) = NaN;       % white: a single minimum
imagesc(ax, rad2deg(th), rad2deg(ps), Gl, 'AlphaData', ~isnan(Gl));
fmtMap(ax, parula(256), [-1 1.5], '(d) gap to the second minimum (white: unique)');
cb = colorbar(ax); cb.Ticks = -1:1; cb.TickLabels = {'0.1', '1', '10'}; cb.Label.String = 'J_2/J_1 - 1 [%]';
save1(f, fullfile(out, 'fig_phase.pdf'));
% numbers
inner = rad2deg(th) <= 30;
N('RhoEffectMaxDeg') = sprintf('%.0f', max(abs(dR(:))));
N('RhoEffectSmallThetaDeg') = sprintf('%.0f', max(abs(dR(:, inner)), [], 'all'));
N('PhaseSmallThetaRange') = sprintf('$%.0f^\\circ$ to $%.0f^\\circ$', min(rad2deg(D1(:, inner)), [], 'all'), max(rad2deg(D1(:, inner)), [], 'all'));
N('ChiMapRange') = sprintf('%.3f--%.3f', prctile(C1(:), 5), prctile(C1(:), 95));
end

function figShared(T, p, out, N)
% paper figure: Delta phi* over (Theta, psi0) at rho = 1/4, 1, 4 and chi*
% against Theta for five rho (offset converted with the query's |delta_5|)
assert(~isempty(T), 'no adaptive table');
th = deg2rad(0:0.5:170); ps = deg2rad(0:1:179);
th = th(th >= min(T.L(:, 1)) - 1e-9 & th <= max(T.L(:, 2)) + 1e-9);
ps = ps(ps >= min(T.L(:, 3)) - 1e-9 & ps <= max(T.L(:, 4)) + 1e-9);
rv = [0.25 1 4]; D = cell(1, 3);
for r = 1:3, D{r} = queryGrid(T, th, ps, rv(r)); end
ref = propagateReference(p, p.tf);
rc5 = 2.^(-2:2); thc = deg2rad(1:2:169); psc = deg2rad(0:6:174);
X = zeros(numel(psc), numel(thc), numel(rc5));
for r = 1:numel(rc5)
    B0 = lutB0Node(rc5(r));
    for i = 1:numel(thc)
        for j = 1:numel(psc)
            rc = canonicalPlacement(thc(i), psc(j), B0, rc5(r)*B0, p, ref);
            q = treeQuery(T, thc(i), psc(j), rc5(r), 'full', norm(rc.delta5)/rc.B0);
            X(j, i, r) = q.chi;
        end
    end
end
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17.5 11]);
tl = tiledlayout(f, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
tm = tiledlayout(tl, 1, 3, 'TileSpacing', 'compact', 'Padding', 'none'); tm.Layout.Tile = 1;
lab = {'1/4', '1', '4'};
for r = 1:3
    ax = nexttile(tm);
    imagesc(ax, rad2deg(th), rad2deg(ps), rad2deg(D{r})); hold(ax, 'on');
    if r == 2, drawCells(ax, T); else, drawJumps(ax, th, ps, D{2}, [0.55 0.55 0.55]); end
    drawJumps(ax, th, ps, D{r});
    fmtMap(ax, cyclicMap(), [-180 180], sprintf('(%c) \\Delta\\phi^*, \\rho = %s', 'a' + r - 1, lab{r}));
    if r > 1, ylabel(ax, ''); end
end
cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = '\Delta\phi^* [deg]'; cb.Ticks = -180:90:180;
ax = nexttile(tl, 2); hold(ax, 'on');
cols = [0.10 0.25 0.60; 0.45 0.62 0.88; 0 0 0; 0.93 0.55 0.45; 0.70 0.15 0.10];
h = gobjects(1, numel(rc5));
for r = 1:numel(rc5)
    Y = X(:, :, r); lo = prctile(Y, 5, 1); hi = prctile(Y, 95, 1);
    fill(ax, [rad2deg(thc), fliplr(rad2deg(thc))], [lo, fliplr(hi)], cols(r, :), 'FaceAlpha', 0.12, ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
    h(r) = plot(ax, rad2deg(thc), median(Y, 1), '-', 'Color', cols(r, :), 'LineWidth', 1.2);
end
chic = NaN; if isKey(N, 'ChiC'), chic = str2double(N('ChiC')); end
if isfinite(chic), yline(ax, chic, 'k--', '\chi_c', 'LabelHorizontalAlignment', 'right', 'HandleVisibility', 'off'); end
text(ax, 27, 0.135, '\leftarrow \rho = 1, small \Theta: |\delta_5| \rightarrow 0, \chi ill-defined', 'FontSize', 7);
xlim(ax, [0 170]); ylim(ax, [0 0.15]); xticks(ax, 0:30:180); grid(ax, 'on'); box(ax, 'on');
xlabel(ax, '\Theta [deg]'); ylabel(ax, '\chi^*');
legend(ax, h, strcat({'\rho = '}, {'1/4', '1/2', '1', '2', '4'}), 'Location', 'eastoutside', 'Box', 'off', 'FontSize', 7);
title(ax, '(d) \chi^*: median and 5-95 % range over \psi_0', 'FontWeight', 'normal');
save1(f, fullfile(out, 'fig_shared.pdf'));
nr = rc5 ~= 1; Ys = X(:, rad2deg(thc) < 30, nr); Yl = X(:, rad2deg(thc) >= 90, nr);
N('ChiSmallTheta') = sprintf('%.3f', median(Ys(:))); N('ChiLargeTheta') = sprintf('%.3f', median(Yl(:)));
Yo = X(:, :, nr); N('ChiNonDegRange') = sprintf('%.3f--%.3f', prctile(Yo(:), 5), prctile(Yo(:), 95));
dR = rad2deg(wrap(D{3} - D{1})); inner = rad2deg(th) <= 30;
N('RhoEffectMaxDeg') = sprintf('%.0f', max(abs(dR(:))));
N('RhoEffectSmallThetaDeg') = sprintf('%.0f', max(abs(dR(:, inner)), [], 'all'));
big = abs(dR(:, rad2deg(th) >= 90));             % robust: the maximum sits on the shifted switching curve
N('RhoEffectLargeMed') = sprintf('%.0f', median(big(:))); N('RhoEffectLargePninety') = sprintf('%.0f', prctile(big(:), 90));
end

function figLandscape2d(file, out, N, dir7, T)
% paper Fig. 2: relaxation cost over (Delta phi, chi) for three Stage 7 cases
% (studies/lut/landscape2d.m); blue: cost above the optimum (clipped at 10 %),
% white: optimal; contours at eps/2 and eps; black square: best Problem 6
% solution of the case (p6case), mapped to Delta phi via the Problem 7 phase
L = load(file, 'L'); L = L.L;
fz = fullfile(fileparts(file), 'land2d_zero.mat');     % no slew, rho = 1 (studies/lut/landscapeZero.m)
if isfile(fz), Z0 = load(fz, 'L'); Z0 = rmfield(Z0.L, setdiff(fieldnames(Z0.L), fieldnames(L))); L = [Z0, L]; end
nP = numel(L);
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17.5 6.8]);
gap = 0.05; x0 = 0.055; y0 = 0.25; hgt = 0.56; w = (0.9 - x0 - (nP - 1)*gap)/nP;
lab = struct('zero', 'no slew', 'T15', 'T15', 'S069', 'S069', 'bench', 'benchmark'); h3 = gobjects(0);
ph15 = zeros(1, numel(L)); chi0 = ph15; cTol = zeros(2, numel(L)); lP6 = NaN(1, numel(L)); h4 = gobjects(0);
for c = 1:numel(L)
    q = L(c);
    ax = axes(f, 'Position', [x0 + (c - 1)*(w + gap), y0, w, hgt]); hold(ax, 'on');
    Jr = min([q.J7; q.J(:)]);
    Z = log10(max(100*(q.J/Jr - 1), 1e-2));
    imagesc(ax, rad2deg(q.dphi), q.chi, Z'); set(ax, 'YDir', 'normal');
    colormap(ax, costMap()); clim(ax, [-2 1]);
    Lr = (q.J/Jr - 1)';                            % contours at eps/2 (solid) and eps (dashed)
    contour(ax, rad2deg(q.dphi), q.chi, Lr, [0.005 0.005], '-', 'LineColor', colEps(), 'LineWidth', 0.7);
    contour(ax, rad2deg(q.dphi), q.chi, Lr, [0.01 0.01], '--', 'LineColor', colEps(), 'LineWidth', 0.7);
    m = q.minima; ld = q.land;                    % other local phase minima within 5 %
    isZ = strcmp(q.name, 'zero');
    if ~isempty(m) && ~isZ
        sel = m.J/q.J7 - 1 < 0.05 & abs(wrap(m.dphi - q.dphi7)) > deg2rad(5);
        cm = interp1([ld.dphi, ld.dphi(1) + 2*pi], [ld.chi, ld.chi(1)], mod(m.dphi(sel) - ld.dphi(1), 2*pi) + ld.dphi(1));
        if any(sel), h3 = plot(ax, rad2deg(m.dphi(sel)), cm, 'o', 'Color', colRel(), 'MarkerSize', 5, 'LineWidth', 1); end
    end
    if isZ   % every chi is optimal: mark the optimal phase as a line
        plot(ax, rad2deg(q.dphi7)*[1 1], [0 1], '--', 'Color', colRel(), 'LineWidth', 1.2);
        text(ax, rad2deg(q.dphi7) + 8, 0.9, 'any \chi', 'FontSize', 7, 'Color', [1 1 1]);
        [~, im] = min(q.J(:)); [i, ~] = ind2sub(size(q.J), im);
        N('LandZeroSpread') = pct(max(q.J(i, :))/min(q.J(i, :)) - 1);
        xlim(ax, [-180 180]); ylim(ax, [0 1]); xticks(ax, [-180 0 180]); xtickangle(ax, 0);
        xlabel(ax, '\Delta\phi [deg]'); ylabel(ax, '\chi');
        paperStyle(ax, {sprintf('(%c) no slew', 'a' + c - 1), '\Theta = 0, \rho = 1'});
        set(ax, 'Layer', 'top', 'XGrid', 'off', 'YGrid', 'off');
        continue
    end
    h1 = plot(ax, rad2deg(q.dphi7), q.chi7, 'o', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', colRel(), 'MarkerSize', 7, 'LineWidth', 1.5);
    h2 = plot(ax, rad2deg(wrap(q.dphiTab)), q.chiTab, 'd', 'MarkerFaceColor', colTab(), 'MarkerEdgeColor', [0.2 0.2 0.2], 'MarkerSize', 6, 'LineWidth', 0.5);
    c6 = p6case(dir7, q.name, T);                 % best Problem 6 solution of this case
    if ~isempty(c6)
        d6 = wrap(q.dphi7 + deg2rad(c6.dPhi)); x6 = q.chi7 + c6.dChi;
        h4 = plot(ax, rad2deg(d6), x6, 's', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w', 'MarkerSize', 5, 'LineWidth', 0.5);
        [DD, XX] = ndgrid(q.dphi, q.chi);            % relaxation loss at the Problem 6 optimum
        lP6(c) = interpn(DD, XX, q.J/Jr - 1, d6, min(max(x6, q.chi(1)), q.chi(end)), 'linear');
    end
    xlim(ax, [-180 180]); ylim(ax, [min(q.chi) max(q.chi)]); xticks(ax, [-180 0 180]); xtickangle(ax, 0);
    xlabel(ax, '\Delta\phi [deg]'); if c <= 2, ylabel(ax, '\chi'); yticks(ax, 0:0.1:max(q.chi)); else, set(ax, 'YTickLabel', []); end
    paperStyle(ax, {sprintf('(%c) %s', 'a' + c - 1, lab.(q.name)), sprintf('\\Theta = %.0f\\circ, \\psi_0 = %.0f\\circ, \\rho = %.2g', q.Theta, q.psi0, q.rho)});
    set(ax, 'Layer', 'top', 'XGrid', 'off', 'YGrid', 'off');
    [~, im] = min(q.J(:)); [i, j] = ind2sub(size(q.J), im); dd = abs(wrap(q.dphi - q.dphi(i)));
    ph15(c) = mean(q.J(abs(dd - deg2rad(15)) < 1e-6, j))/Jr - 1; chi0(c) = q.J(i, 1)/Jr - 1;
    ok = q.J(i, :)/Jr - 1 < 0.005; cTol(:, c) = [min(q.chi(ok)); max(q.chi(ok))];   % chi within eps/2 at the best phase
end
hl = [h1 h2 h4(1:min(1, end)) h3(1:min(1, end))];
N('LandPsixLossMax') = pct(max(lP6));
cb = colorbar(ax, 'Position', [x0 + nP*w + (nP - 1)*gap + 0.012, y0, 0.012, hgt]);
cb.Ticks = -2:1; cb.TickLabels = {'0.01', '0.1', '1', '\geq 10'}; cb.Label.Interpreter = 'latex'; cb.Label.String = '$J_{\mathcal{R}}/J_{\mathcal{R}}^*-1$ [\%]'; cb.FontSize = 7;
nm = {'relaxation optimum $x_{\mathcal{R}}^*$', 'table value', 'optimum of $\mathcal{P}$', 'other local minimum ($<$ 5\,\%)'};
if isempty(h4), nm(3) = []; end
lg = legend(hl, nm(1:numel(hl)), 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 7, 'Interpreter', 'latex');
lg.Position = [0.2 0.015 0.6 0.06];
save1(f, fullfile(out, 'fig_land2d.pdf'));
k = find(~strcmp({L.name}, 'zero')); ph15 = ph15(k); chi0 = chi0(k); cTol = cTol(:, k);
N('LandPhSmall') = pct(ph15(1)); N('LandPhLarge') = pctRange(ph15(2:end)); N('LandChiZero') = pctRange(chi0);
w = cTol(2, :) - cTol(1, :); N('LandChiWidth') = sprintf('%.2f--%.2f', min(w), max(w));
end

function figOptGrid(file, T, p, out, N)
% paper Fig. 3: exact relaxation optimum (Delta phi*, chi*) against Theta, one
% line per psi0, one column per rho (studies/lut/optGrid.m); chi* on a log axis
S = load(file); G = S.G; M = S.M; nx = numel(G.Theta);   % exact optima, small slews
assert(all(G.pass(:)), 'optGrid: %d optima failed verification', nnz(~G.pass));
psd = G.psi0; rv = G.rho; np = numel(psd);
% Theta >= 5 deg from the table (accurate there); appended to the exact small-slew optima
ref = propagateReference(p, p.tf); tt = 5:1:170;
Dt = zeros(numel(tt), np, numel(rv)); Xt = Dt; Lt = Dt;
for r = 1:numel(rv)
    B0 = lutB0Node(rv(r));
    for k = 1:np
        for i = 1:numel(tt)
            rc = canonicalPlacement(deg2rad(tt(i)), deg2rad(psd(k)), B0, rv(r)*B0, p, ref);
            q = treeQuery(T, deg2rad(tt(i)), deg2rad(psd(k)), rv(r), 'full', norm(rc.delta5)/rc.B0);
            Dt(i, k, r) = q.dphi; Xt(i, k, r) = q.chi; Lt(i, k, r) = norm(rc.delta5);
        end
    end
end
th = [G.Theta, tt]; nt = numel(th);
Ge = [];                                          % exact optima at Theta = 10:10:170 (optGrid(false, 10:10:170, '_coarse'))
fe = fullfile(fileparts(fileparts(file)), 'optGrid_coarse', 'optgrid.mat');
if isfile(fe)
    Se = load(fe, 'G'); Ge = Se.G; rl0 = {'1/4', '1', '4'};
    assert(isequal(Ge.psi0, psd) && isequal(Ge.rho, rv), 'optGrid_coarse: grid mismatch');
    nb = nnz(~Ge.pass); if nb > 0, fprintf('[report] optGrid_coarse: %d optima failed verification (not drawn)\n', nb); end
    Ge.dphi(~Ge.pass) = NaN; Ge.chi(~Ge.pass) = NaN;
    % agreement of the table lines with the exact optima (phase on the circle, chi)
    Dti = zeros(size(Ge.dphi)); Xti = Dti;
    for r = 1:numel(rv), for k = 1:np
        Dti(:, k, r) = interp1(tt, unwrap(Dt(:, k, r)), Ge.Theta); Xti(:, k, r) = interp1(tt, Xt(:, k, r), Ge.Theta);
    end, end
    dd = abs(rad2deg(wrap(Dti - Ge.dphi)));
    for ib = find(dd > 10)'                       % where table line and exact optimum disagree
        [i1, k1, r1] = ind2sub(size(dd), ib);
        fprintf('[report] exact vs table: Theta %g psi0 %g rho %s: %.0f deg\n', Ge.Theta(i1), psd(k1), rl0{r1}, dd(ib));
    end
    dd = dd(isfinite(dd));
    N('ExactCheckN') = sprintf('%d', numel(dd)); N('ExactPhaseMed') = sprintf('%.1f', median(dd));
    N('ExactPhaseBig') = sprintf('%d', sum(dd > 10));
    dx = abs(Xti - Ge.chi); dx = dx(isfinite(dx)); N('ExactChiMax') = sprintf('%.3f', max(dx));
end
Gd = cat(1, G.dphi, Dt); Gc = cat(1, G.chi, Xt);
C = psiColors(); rl = {'1/4', '1', '4'};
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17.5 10.5]);
w = 0.265; gap = 0.03; x0 = 0.075; hgt = 0.36;
for r = 1:numel(rv)
    xa = x0 + (r - 1)*(w + gap);
    % Delta phi*
    ax = axes(f, 'Position', [xa 0.57 w hgt]); hold(ax, 'on');
    for k = 1:np
        d1 = unwrap(Gd(:, k, r)); seg = [0; find(abs(diff(d1)) > deg2rad(20)); nt];   % dotted: jumps > 20 deg
        for g = 1:numel(seg) - 1
            id = seg(g) + 1:seg(g + 1);
            for o = [-2*pi 0 2*pi], plot(ax, th(id), rad2deg(d1(id) + o), '-', 'Color', C(k, :), 'LineWidth', 1.3); end
            if g < numel(seg) - 1
                jj = seg(g + 1);
                for o = [-2*pi 0 2*pi], plot(ax, th([jj jj + 1]), rad2deg(d1([jj jj + 1]) + o), ':', 'Color', C(k, :), 'LineWidth', 1); end
            end
        end
        if r == 3, text(ax, 173, rad2deg(wrap(d1(end))), sprintf('%d\\circ', psd(k)), 'FontSize', 7, 'Color', [0.2 0.2 0.2], 'Clipping', 'off'); end
        if ~isempty(Ge)                                % exact optima at the check slews
            plot(ax, Ge.Theta, rad2deg(wrap(Ge.dphi(:, k, r))), 'o', 'Color', C(k, :), 'MarkerFaceColor', C(k, :), 'MarkerSize', 2.5);
        end
    end
    if r == 3, text(ax, 173, 208, '\psi_0', 'FontSize', 7, 'Color', [0.2 0.2 0.2], 'Clipping', 'off'); end
    ylim(ax, [-180 180]); yticks(ax, -180:90:180); xlim(ax, [0 170]);
    if r == 1, ylabel(ax, '\Delta\phi^* [deg]'); else, set(ax, 'YTickLabel', []); end
    paperStyle(ax, sprintf('(%c) \\Delta\\phi^*, \\rho = %s', 'a' + r - 1, rl{r})); set(ax, 'XTickLabel', []);
    % chi* (log axis)
    ax = axes(f, 'Position', [xa 0.1 w hgt]); hold(ax, 'on');
    for k = 1:np
        plot(ax, th, max(Gc(:, k, r), 0.02), '-', 'Color', C(k, :), 'LineWidth', 1.3);
        if ~isempty(Ge), plot(ax, Ge.Theta, max(Ge.chi(:, k, r), 0.02), 'o', 'Color', C(k, :), 'MarkerFaceColor', C(k, :), 'MarkerSize', 2.5); end
    end
    set(ax, 'YScale', 'log'); ylim(ax, [0.02 1]); yticks(ax, [0.02 0.05 0.1 0.2 0.5 1]); xlim(ax, [0 170]);
    xlabel(ax, '\Theta [deg]');
    if r == 1, ylabel(ax, '\chi^{*}', 'Rotation', 0, 'HorizontalAlignment', 'right'); else, set(ax, 'YTickLabel', []); end
    paperStyle(ax, sprintf('(%c) \\chi^*, \\rho = %s', 'd' + r - 1, rl{r}));
end
save1(f, fullfile(out, 'fig_optgrid.pdf'));
% numbers
X = Gc(th >= 20, :, :); N('ChiLineRange') = sprintf('%.2f and %.2f', min(X(:)), max(X(:)));
i1 = rv == 1;
N('ChiLimitRange') = sprintf('%.2f--%.2f', min(G.chi(1, :, i1)), max(G.chi(1, :, i1)));
N('ChiLimitTheta') = sprintf('%g', G.Theta(1));
l0 = G.J0(:, :, i1)./G.J(:, :, i1) - 1; l1 = G.J1(:, :, i1)./G.J(:, :, i1) - 1; thx = G.Theta;
N('ChiZeroLossOne') = pctRange(l0(thx == 1, :));
flat = all(max(l0, l1) < 0.005, 2) & isfinite(l0(:, 1));
it = find(~flat, 1); if isempty(it), it = nx + 1; end
N('ChiFlatTheta') = sprintf('%g', thx(max(it - 1, 1)));
N('ChiFlatAny') = sprintf('%d', any(flat(1:it - 1)));
% gradual rise at rho = 1: combiner swing per degree, collector share chi*|delta_5| for 5-40 deg
N('CombSwing') = sprintf('%.1f', median(G.d5(G.Theta == 1, :, i1)));
x = Xt(tt >= 5 & tt <= 40, :, i1).*Lt(tt >= 5 & tt <= 40, :, i1); N('CollShiftRange') = sprintf('%.0f--%.0f', min(x(:)), max(x(:)));
nm = {'ChiAtTen', 'ChiAtForty'}; tqs = [10 40];
for k = 1:2, x = Xt(tt == tqs(k), :, i1); N(nm{k}) = sprintf('%.2f--%.2f', min(x), max(x)); end
wst = max(max(l0, l1), [], 2); N('ChiWrongA') = pct(max(wst(thx == 0.25))); N('ChiWrongB') = pct(max(wst(thx == 0.5)));
m0 = M([M.Theta] == 0 & [M.chi] == 0); m1z = M([M.Theta] == 1 & [M.chi] == 0); m11 = M([M.Theta] == 1 & [M.chi] == 1);
N('ImpColl') = sprintf('%.0f--%.0f', min(m0.Ji(1:4)), max(m0.Ji(1:4)));
N('ImpComb') = sprintf('%.1f', m0.Ji(5)); N('JHold') = sprintf('%.0f', sum(m0.Ji));
N('ImpCombMoved') = sprintf('%.1f', m1z.Ji(5));
N('ImpCollAbsorb') = sprintf('%.1f', sum(m11.Ji(1:4)) - sum(m0.Ji(1:4)));
N('ImpChiOptOne') = sprintf('%.2f', m11.chiOpt);
% phase numbers of the text, from the same exact optima (override the table-based values)
D = rad2deg(wrap(Gd)); sm = th <= 10;
Ds = D(sm, :, :); N('PhaseSmallThetaRange') = sprintf('$%.0f^\\circ$ to $%.0f^\\circ$', min(Ds(:)), max(Ds(:)));
dR = abs(rad2deg(wrap(deg2rad(D(:, :, rv == 4) - D(:, :, rv == 0.25)))));
x = dR(th <= 30, :); N('RhoEffectSmallThetaDeg') = sprintf('%.0f', max(x(:)));
x = dR(th >= 90, :); N('RhoEffectLargeMed') = sprintf('%.0f', median(x(:)));
end

function figSwitch(T, S, out)
% paper figure (revision, referee M10): Delta phi* over (Theta, psi0) from the
% table at rho = 1/4, 1, 4 with the switching curve (jumps), the quadtree
% cells at rho = 1 and the independent test points with l_int > eps/2
assert(~isempty(T), 'no adaptive table');
th = deg2rad(0:0.5:170); ps = deg2rad(0:1:179);
th = th(th >= min(T.L(:, 1)) - 1e-9 & th <= max(T.L(:, 2)) + 1e-9);
ps = ps(ps >= min(T.L(:, 3)) - 1e-9 & ps <= max(T.L(:, 4)) + 1e-9);
rv = [0.25 1 4]; D = cell(1, 3);
for r = 1:3, D{r} = queryGrid(T, th, ps, rv(r)); end
fl = [];
if ~isempty(S)
    R = okTests(S.tests); Dt = S.D([R.k]); l = arrayfun(@(r) r.loss.full, R);
    fl = [rad2deg([Dt(l >= 0.005).Theta]); rad2deg(mod([Dt(l >= 0.005).psi0], pi))];
end
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17.5 5.4]);
tm = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
lab = {'1/4', '1', '4'};
for r = 1:3
    ax = nexttile(tm);
    imagesc(ax, rad2deg(th), rad2deg(ps), rad2deg(D{r})); hold(ax, 'on');
    if r == 2, drawCells(ax, T); else, drawJumps(ax, th, ps, D{2}, [0.6 0.6 0.6]); end
    drawJumps(ax, th, ps, D{r});
    if ~isempty(fl), plot(ax, fl(1, :), fl(2, :), 'x', 'Color', [0.95 0.1 0.1], 'MarkerSize', 6, 'LineWidth', 1.3); end
    fmtMap(ax, cyclicMap(), [-180 180], sprintf('(%c) \\Delta\\phi^*, \\rho = %s', 'a' + r - 1, lab{r}));
    set(ax, 'FontSize', 8); title(ax, sprintf('(%c) \\rho = %s', 'a' + r - 1, lab{r}), 'FontWeight', 'normal', 'FontSize', 8);
    if r > 1, ylabel(ax, ''); set(ax, 'YTickLabel', []); end
end
cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = '\Delta\phi^* [deg]'; cb.Ticks = -180:90:180;
save1(f, fullfile(out, 'fig_switch.pdf'));
end

function paperStyle(ax, ttl)
% common look of the paper figures
set(ax, 'FontSize', 8, 'TickDir', 'out', 'LineWidth', 0.5, 'Box', 'off', 'XGrid', 'on', 'YGrid', 'on', ...
    'GridColor', [0.82 0.82 0.82], 'GridAlpha', 1, 'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15], ...
    'TitleHorizontalAlignment', 'left');
xl = xlim(ax);                                    % Theta axes: common range and ticks
if ~strcmp(get(ax, 'XScale'), 'log') && xl(1) >= 0 && diff(xl) > 100, xlim(ax, [0 170]); xticks(ax, 0:30:180); end
if nargin > 1, title(ax, ttl, 'FontWeight', 'normal', 'FontSize', 8); end
end

function m = costMap()
% sequential blue: white (optimal) to dark blue (expensive)
K = [1 1 1; 0.80 0.88 0.97; 0.47 0.66 0.88; 0.18 0.40 0.72; 0.05 0.16 0.42];
m = interp1(linspace(0, 1, 5), K, linspace(0, 1, 256)');
end

function c = colRel()
c = double([0x25 0x7d 0xe0])/255;          % relaxation optimum (blue)
end

function c = colTab()
c = double([0xf4 0x72 0x30])/255;          % table values (orange)
end

function c = colEps()
c = double([0xc0 0x39 0x2b])/255;          % loss budgets (red)
end

function C = psiColors()
% six categorical hues (dataviz reference palette, slots 1-6, fixed order);
% validated on adjacent pairs incl. the cyclic wrap (CVD dE >= 11.8, normal >= 20.5);
% several are below 3:1 on white, so lines carry direct labels
h = {'257de0', 'f47230', '00b894', 'f2a600', 'ee7fac', '4d4d4d'};   % slot 6 grey: dark green was hard to tell from slot 3
C = cell2mat(cellfun(@(x) hex2dec({x(1:2), x(3:4), x(5:6)})'/255, h', 'UniformOutput', false));
end

function tableLint(S, out, N)
% paper Table II: l_int of the precomputed values on the independent test points
assert(~isempty(S), 'no final tests');
R = okTests(S.tests); D = S.D([R.k]); th = rad2deg([D.Theta]);
cg = S.st.chiGrid; cf = linspace(cg(1), cg(end), 121);
Cc = cell2mat(arrayfun(@(r) r.chiCurve(:)', R(:), 'UniformOutput', false));
Lc = interp1(cg, Cc', cf)'; [~, ic] = min(mean(Lc, 1));
band = {th < 30, th >= 30 & th < 90, th >= 90};
for b = 1:3, N(sprintf('LintNBand%c', 'A' + b - 1)) = sprintf('%d', sum(band{b})); end
rows = {'full', 'adaptive table'; 'coarse', 'coarse $12\times12\times5$ table'; ...
    'direct', 'interpolated optima'; 'noRho', 'table without $\rho$'; 'noPsi', 'table without $\psi_0$'; ...
    'thetaOnly', 'table in $\Theta$ only'; 'const', 'one constant $(\dphi,\chi)$'; ...
    'chic', 'table $\dphi$, constant $\chi_c$'; 'geo', 'kinematic predictor'};
grp = [1 1 1 2 2 2 2 3 4];
fid = fopen(fullfile(out, 'table_lint.tex'), 'w');
for j = 1:size(rows, 1)
    if j > 1 && grp(j) ~= grp(j - 1), fprintf(fid, '\\midrule\n'); end
    switch rows{j, 1}
        case 'chic', l = Lc(:, ic)';
        otherwise, l = arrayfun(@(r) r.loss.(rows{j, 1}), R);
    end
    c = cell(1, 5); c{1} = fmtL(median(l));
    for b = 1:3, c{b + 1} = fmtL(prctile(l(band{b}), 99)); end
    c{5} = fmtL(max(l));
    fprintf(fid, '%s & %s & %s & %s & %s & %s \\\\\n', rows{j, 2}, c{:});
end
fclose(fid);
end

function s = fmtL(x)
% loss in % for Table II
x = 100*x;
if x >= 10, s = sprintf('%.0f', x); elseif x >= 1, s = sprintf('%.1f', x);
elseif x >= 0.01, s = sprintf('%.2f', x); else, s = sprintf('%.3f', x); end
end

function figChi(S, out, N)
assert(~isempty(S), 'no final tests');
R = okTests(S.tests); D = S.D([R.k]);
th = rad2deg([D.Theta]); chi = [R.chi]; lr = log2([D.rho]);
cg = S.st.chiGrid; Cc = cell2mat(arrayfun(@(r) r.chiCurve(:)', R(:), 'UniformOutput', false));
cf = linspace(cg(1), cg(end), 121);
Lc = interp1(cg, Cc', cf)';
[~, ic] = min(mean(Lc, 1)); chic = cf(ic);
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17.5 5.5]);
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl);
scatter(ax, th, chi, 8, lr, 'filled'); hold(ax, 'on');
yline(ax, chic, 'k--', sprintf('\\chi_c = %.3f', chic), 'LabelHorizontalAlignment', 'left');
colormap(ax, redBlue()); clim(ax, [-2 2]); cb = colorbar(ax); cb.Label.String = 'log_2 \rho';
xlabel(ax, '\Theta [deg]'); ylabel(ax, '\chi^*'); grid(ax, 'on'); xlim(ax, [0 170]); ylim(ax, [0 0.3]);
hi = chi > 0.3; plot(ax, th(hi), 0.295*ones(1, nnz(hi)), 'k^', 'MarkerSize', 4, 'MarkerFaceColor', 'k');
N('ChiAboveN') = sprintf('%d', nnz(hi));
title(ax, '(a) optimal offset of the test points', 'FontWeight', 'normal');
ax = nexttile(tl);
lfull = arrayfun(@(r) r.loss.full, R);
semilogy(ax, th, max(100*Lc(:, ic)', 1e-4), '.', 'Color', [0.85 0.37 0], 'MarkerSize', 7); hold(ax, 'on');
semilogy(ax, th, max(100*lfull, 1e-4), '.', 'Color', [0 0.3 0.7], 'MarkerSize', 7);
yline(ax, 0.5, 'k--', '\epsilon/2');
legend(ax, {'\chi = \chi_c', 'table \chi'}, 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
xlabel(ax, '\Theta [deg]'); ylabel(ax, 'loss [%]'); grid(ax, 'on'); xlim(ax, [0 170]); ylim(ax, [1e-4 10]);
title(ax, '(b) loss at the table phase', 'FontWeight', 'normal');
save1(f, fullfile(out, 'fig_chi.pdf'));
N('ChiC') = sprintf('%.3f', chic);
N('ChiCLossMean') = pct(mean(Lc(:, ic))); N('ChiCLossPnn') = pct(prctile(Lc(:, ic), 99));
N('ChiCLossMax') = pct(max(Lc(:, ic)));
N('ChiStarRange') = sprintf('%.3f--%.3f', prctile(chi, 5), prctile(chi, 95));
end

function figDrop(S, out, N, col)
% col: single-column version for the paper (fig_drop_col.pdf)
if nargin < 4, col = false; end
assert(~isempty(S), 'no final tests');
R = okTests(S.tests); D = S.D([R.k]); th = rad2deg([D.Theta]);
[md, lab] = modes();
cg = S.st.chiGrid; cf = linspace(cg(1), cg(end), 121);
Cc = cell2mat(arrayfun(@(r) r.chiCurve(:)', R(:), 'UniformOutput', false));
Lc = interp1(cg, Cc', cf)'; [~, ic] = min(mean(Lc, 1));
band = {th < 30, th >= 30 & th < 90, th >= 90};
bl = {'\Theta < 30\circ', '30\circ \leq \Theta < 90\circ', '\Theta \geq 90\circ'};
P = zeros(numel(md), 3); M = P;
for j = 1:numel(md)
    if strcmp(md{j}, 'chic'), l = Lc(:, ic)'; else, l = arrayfun(@(r) r.loss.(md{j}), R); end
    for b = 1:3
        P(j, b) = prctile(l(band{b}), 99); M(j, b) = mean(l(band{b}));
    end
    N(['Drop' md{j} 'Pnn']) = pct(prctile(l, 99)); N(['Drop' md{j} 'Mean']) = pct(mean(l));
    N(['Drop' md{j} 'Max']) = pct(max(l));
    for b = 1:3, N(sprintf('Drop%sPnnBand%s', md{j}, char('A' + b - 1))) = pct(P(j, b)); end
    for b = 1:3, N(sprintf('Drop%sMedBand%s', md{j}, char('A' + b - 1))) = pct(median(l(band{b}))); end
end
if col, f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 8.8 6.2]);
else, f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17.5 6]); end
ax = axes(f);
h = bar(ax, 100*max(P, 1e-5), 'grouped', 'BaseValue', 1e-3); hold(ax, 'on');
cols = [0.55 0.75 0.95; 0.20 0.50 0.85; 0.05 0.20 0.50];
for b = 1:3
    h(b).FaceColor = cols(b, :); h(b).EdgeColor = 'none';
    plot(ax, h(b).XEndPoints, 100*max(M(:, b), 1e-5), 'k.', 'MarkerSize', 8, 'HandleVisibility', 'off');
end
yline(ax, 0.5, 'r--', '\epsilon/2', 'HandleVisibility', 'off');
set(ax, 'YScale', 'log', 'XTickLabel', lab); ylim(ax, [1e-3 100]);
ylabel(ax, 'loss p_{99} (bars), mean (dots) [%]'); grid(ax, 'on');
legend(ax, bl, 'Location', 'northwest', 'Box', 'off');
if col
    set(ax, 'XTickLabelRotation', 35, 'FontSize', 7); ylabel(ax, 'p_{99} (bars), mean (dots) [%]');
    legend(ax, bl, 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 6.5);
    save1(f, fullfile(out, 'fig_drop_col.pdf'));
else
    save1(f, fullfile(out, 'fig_drop.pdf'));
end
end

function figEcdf(S, out, N, col)
% col: single-column version for the paper (fig_ecdf_col.pdf, panels stacked)
if nargin < 4, col = false; end
assert(~isempty(S), 'no final tests');
R = okTests(S.tests); D = S.D([R.k]);
md = {'full', 'pre4', 'coarse', 'direct', 'geo'};
lab = {'adaptive table (final)', 'before round 4', 'coarse table', 'direct interpolation', 'kinematic predictor'};
cols = [0 0.3 0.7; 0.45 0.2 0.6; 0.55 0.75 0.95; 0.6 0.6 0.6; 0.85 0.37 0; 0.3 0.65 0.25];
R0 = okTests(S.tests);
keep = cellfun(@(m) all(isfield([R0.loss], m)) && ~all(isnan(arrayfun(@(r) r.loss.(m), R0))), md);
md = md(keep); lab = lab(keep); cols = cols(keep, :);
if col
    f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 8.8 10.5]);
    tl = tiledlayout(f, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
else
    f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17.5 6]);
    tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
end
ax = nexttile(tl); hold(ax, 'on');
for j = 1:numel(md)
    l = sort(max(100*arrayfun(@(r) r.loss.(md{j}), R), 1e-5));
    stairs(ax, l, (1:numel(l))/numel(l), 'Color', cols(j, :), 'LineWidth', 1.2);
end
xline(ax, 0.5, 'k--', '\epsilon/2'); yline(ax, 0.99, 'k:');
set(ax, 'XScale', 'log'); xlim(ax, [1e-4 100]); ylim(ax, [0 1]);
xlabel(ax, 'l_{int} [%]'); ylabel(ax, 'fraction of test points'); grid(ax, 'on');
legend(ax, lab, 'Location', 'southoutside', 'NumColumns', 2, 'Box', 'off', 'FontSize', 7);
title(ax, sprintf('(a) %d independent test points', numel(R)), 'FontWeight', 'normal');
ax = nexttile(tl);
l = arrayfun(@(r) r.loss.full, R);
scatter(ax, rad2deg([D.Theta]), rad2deg(mod([D.psi0], pi)), 10, log10(max(100*l, 1e-4)), 'filled');
colormap(ax, parula); clim(ax, [-4 0]); cb = colorbar(ax);
cb.Ticks = -4:0; cb.TickLabels = {'10^{-4}', '10^{-3}', '0.01', '0.1', '1'}; cb.Label.String = 'l_{int} [%]';
xlabel(ax, '\Theta [deg]'); ylabel(ax, '\psi_0 mod 180\circ [deg]'); xlim(ax, [0 170]); ylim(ax, [0 180]);
fl = l >= 0.005; hold(ax, 'on');
plot(ax, rad2deg([D(fl).Theta]), rad2deg(mod([D(fl).psi0], pi)), 'o', 'Color', [0.8 0 0], 'MarkerSize', 7, 'LineWidth', 1.2);
title(ax, '(b) final table: loss location (red: > \epsilon/2)', 'FontWeight', 'normal'); box(ax, 'on');
if col, save1(f, fullfile(out, 'fig_ecdf_col.pdf')); else, save1(f, fullfile(out, 'fig_ecdf.pdf')); end
for j = 1:numel(md)
    l = arrayfun(@(r) r.loss.(md{j}), R);
    N(['Lint' md{j} 'Pfifty']) = pct(prctile(l, 50)); N(['Lint' md{j} 'Pnn']) = pct(prctile(l, 99));
    N(['Lint' md{j} 'Max']) = pct(max(l)); N(['Lint' md{j} 'Frac']) = sprintf('%.1f', 100*mean(l < 0.005));
end
J = [R.J]; l = arrayfun(@(r) r.loss.full, R);
N('LintfullAbsMax') = sprintf('%.1f', max(l.*J));
N('LintfullNfail') = sprintf('%d', sum(l >= 0.005));
nf = sum(l >= 0.005); nt = numel(l);                 % Clopper-Pearson 95 % interval of the failure fraction
ci = [0, 1];
if nf > 0, ci(1) = betaincinv(0.025, nf, nt - nf + 1); end
if nf < nt, ci(2) = betaincinv(0.975, nf + 1, nt - nf); end
N('LintFailFrac') = pct(nf/nt); N('LintFailCI') = sprintf('%.1f--%.1f\\,\\%%', 100*ci);
th = rad2deg([D.Theta]); mid = th >= 20 & th < 100;
N('LintfullMidMax') = pct(max(l(mid))); N('LintfullMidPnn') = pct(prctile(l(mid), 99));
fl = l >= 0.005;
if any(fl), N('LintfullFailAbs') = sprintf('%.0f--%.1f', min(l(fl).*J(fl)), max(l(fl).*J(fl))); end
N('TestN') = sprintf('%d', numel(R)); N('TestVer') = sprintf('%d', sum(arrayfun(@(r) r.ver.pass, R)));
h1 = arrayfun(@(r) ~isempty(r.H1), R);
if any(h1), H = [R(h1).H1]; N('HoneMax') = pct(max([H.loss])); N('HoneN') = sprintf('%d', sum(h1)); end
h2 = arrayfun(@(r) ~isempty(r.H2), R);
if any(h2), H = [R(h2).H2]; N('HtwoMax') = pct(max([H.loss])); N('HtwoN') = sprintf('%d', sum(h2)); end
end

function figP6(dir7, out, N)
names = {'T15', 'B', 'T40', 'A', 'T120', 'bench'};
R = {}; P = {};
for k = 1:numel(names)
    f = fullfile(dir7, [names{k} '.mat']);
    if ~isfile(f), continue, end
    L = load(f);
    if ~isfield(L, 'R'), continue, end
    r = L.R;
    r.lTab = NaN; r.lint = NaN; r.J6best = min(r.J6, r.J6F); r.guard = NaN; r.tab6F = false;
    ft = fullfile(dir7, [names{k} '_table.mat']);
    if isfile(ft)                          % stage7Table: table values, guard start
        U = load(ft, 'U'); U = U.U;
        r.lTab = U.lTab; r.lint = U.lint; r.J6best = U.J6best; r.guard = U.J6alt; r.tab6F = U.solved6Ftab;
        r.lSur = U.lSur; r.PiAttRel = U.PiAttRel;
    end
    r = rmfield(r, intersect(fieldnames(r), {'sunMarginDeg'}));
    R{end + 1} = r; P{end + 1} = L.P7s; %#ok<AGROW>
end
assert(~isempty(R), 'no Stage 7 results');
R = [R{:}];
n = numel(R); lab = arrayfun(@(r) sprintf('%s\n%.0f\\circ', r.name, r.ThetaDeg), R, 'UniformOutput', false);
lab = strrep(lab, 'bench', 'bench.');
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17.5 6.5]);
tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl, [1 2]);
Y = [[R.J7_400]; [R.J6F]; [R.J6best]]';
h = bar(ax, Y, 'grouped'); hold(ax, 'on');
c = [0.6 0.6 0.6; 0.85 0.37 0; 0 0.3 0.7];
for j = 1:3, h(j).FaceColor = c(j, :); h(j).EdgeColor = 'none'; end
for k = 1:n
    text(ax, h(3).XEndPoints(k), max(Y(k, :))*1.03, sprintf('%+.1f%%', 100*R(k).PiAttRel), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 7);
end
set(ax, 'XTick', 1:n, 'XTickLabel', strrep(lab, newline, ' ')); ylabel(ax, 'fleet impulse [N s]');
legend(ax, {'J_7^* (point mass)', 'J_{6F} (P7 \phi_\tau, \chi)', 'J_6^* (free)'}, 'Location', 'northwest', 'Box', 'off');
ylim(ax, [0 1.45*max(Y(:))]); grid(ax, 'on');
title(ax, '(a) cost; label: \Pi_{att}/J_6^*', 'FontWeight', 'normal');
ax = nexttile(tl);
yyaxis(ax, 'left'); plot(ax, 1:n, [R.dPhiDeg], 'o', 'MarkerFaceColor', [0 0.3 0.7]); ylabel(ax, '\phi_{\tau,6}^* - \phi_{\tau,7}^* [deg]');
ylim(ax, 1.25*max(abs([R.dPhiDeg]))*[-1 1]);
yyaxis(ax, 'right'); plot(ax, 1:n, [R.dChi], 's', 'MarkerFaceColor', [0.85 0.37 0]); ylabel(ax, '\chi_6^* - \chi_7^*');
ylim(ax, 1.25*max(abs([R.dChi]))*[-1 1]);
set(ax, 'XTick', 1:n, 'XTickLabel', {R.name}); xlim(ax, [0.5 n + 0.5]); grid(ax, 'on');
title(ax, '(b) shared variables', 'FontWeight', 'normal');
save1(f, fullfile(out, 'fig_p6.pdf'));
N('PsixN') = sprintf('%d', n);
okv = arrayfun(@(r) all(r.val6F.accepted) && (~isfield(r, 'valFree') || all(r.valFree.accepted)), R);
N('PsixValidated') = sprintf('%d/%d', sum(okv), n);
N('LsurMax') = pct(max([R.lSur])); N('LtabMax') = pct(max([R.lTab]));
srt = sort([R.lSur]); if numel(srt) > 1, N('LsurSecond') = pct(srt(end - 1)); end
N('PiAttMin') = pct(min([R.PiAttRel])); N('PiAttMax') = pct(max([R.PiAttRel]));
g = find(isfinite([R.guard]), 1);
if ~isempty(g), N('GuardGap') = pct(R(g).guard/R(g).J6best - 1); N('GuardCase') = R(g).name; end
N('PsixDphiMax') = sprintf('%.1f', max(abs([R.dPhiDeg]))); N('PsixDchiMax') = sprintf('%.3f', max(abs([R.dChi])));
fid = fopen(fullfile(out, 'table_p6.tex'), 'w');
for k = 1:n
    r = R(k);
    lt = '--'; if isfinite(r.lTab), lt = sprintf('%.2f', 100*r.lTab); if ~r.tab6F, lt = [lt '$^a$']; end, end
    fprintf(fid, '%s & %.0f & %.0f & %.2f & %s & %.1f & %.1f & %.1f & %.2f & %s & %.1f & %+.1f & %+.3f \\\\\n', ...
        strrep(r.name, 'bench', 'benchmark'), r.ThetaDeg, r.psi0Deg, r.rho, yn(r.crossesKeepOut), r.J7_400, r.J6F, r.J6best, ...
        100*r.lSur, lt, 100*r.PiAttRel, r.dPhiDeg, r.dChi);
end
fclose(fid);
end

function figP6val(dir7, out, N)
% final pass of Stage 7 (2026-12-21): all cases, best Problem 6 over all
% starts, certificate and correction (stage7Correct), guard (stage7Guard)
fj = dir(fullfile(dir7, '*.json'));
names = setdiff(erase({fj.name}, '.json'), {'selection'});
names = names(~contains(names, '_'));
Lt = load(fullfile(fileparts(dir7), 'adaptive', 'tree.mat'), 'T');
Q = struct([]);
for k = 1:numel(names)
    q = p6case(dir7, names{k}, Lt.T);
    if ~isempty(q), Q = [Q, q]; end %#ok<AGROW>
end
assert(~isempty(Q), 'no complete Stage 7 cases');
[~, o] = sort([Q.Theta]); Q = Q(o); n = numel(Q);
eps1 = 0.01;
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 17.5 5.6]);
tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
cK = [0.85 0.37 0];
ax = nexttile(tl); p6PanelLoss(ax, Q, eps1);
ax = nexttile(tl); p6PanelCert(ax, Q, eps1);
cr = [Q.crosses];
% (c) price of attitude
ax = nexttile(tl); hold(ax, 'on');
pa = 100*[Q.PiAtt];
plot(ax, [Q(~cr).Theta], pa(~cr), 's', 'Color', cK, 'MarkerSize', 5, 'LineWidth', 1);
plot(ax, [Q(cr).Theta], pa(cr), 's', 'Color', cK, 'MarkerFaceColor', cK, 'MarkerSize', 5);
xlim(ax, [0 175]); ylim(ax, [0 1.2*max(pa)]); grid(ax, 'on');
xlabel(ax, '\Theta [deg]'); ylabel(ax, '\Pi_{att}/J_P^* [%]');
title(ax, '(c) price of attitude', 'FontWeight', 'normal');
save1(f, fullfile(out, 'fig_p6val.pdf'));
f = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [0 0 8.8 9.4]);   % paper: (a), (b) stacked
tl = tiledlayout(f, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); p6PanelLoss(ax, Q, eps1);
ax = nexttile(tl); p6PanelCert(ax, Q, eps1);
save1(f, fullfile(out, 'fig_p6val_col.pdf'));
% numbers
lT = [Q.lTab]; lS = [Q.lSur]; lO = [Q.lOper];
N('SevN') = sprintf('%d', n); N('SevNew') = sprintf('%d', sum(startsWith({Q.name}, 'S')));
N('SevCross') = sprintf('%d', sum(cr));
fsel = fullfile(dir7, 'selection.json');
if isfile(fsel), nsel = numel(jsondecode(fileread(fsel))); N('SevSel') = sprintf('%d', nsel);
    N('SevSkipped') = sprintf('%d', nsel - sum(startsWith({Q.name}, 'S'))); end
N('GuardCaseN') = sprintf('%d', sum([Q.nGuard] > 0));
N('SevValidated') = sprintf('%d/%d', sum([Q.valid]), n);
badTab = find(~[Q.tabValid]); N('TabInvalidN') = sprintf('%d', numel(badTab));
if ~isempty(badTab), N('TabInvalidCase') = strjoin(arrayfun(@(q) caseLabel(q), Q(badTab), 'UniformOutput', false), ', '); end
N('LtabMed') = pct(median(lT)); N('LtabPninety') = pct(prctile(lT, 90));
[m, i] = max(lT); N('LtabMaxAll') = pct(m); N('LtabMaxCase') = caseLabel(Q(i));
N('LtabAboveEps') = sprintf('%d', sum(lT > eps1)); N('LtabAboveHalf') = sprintf('%d', sum(lT > eps1/2));
N('LsurMed') = pct(median(lS)); N('LsurMaxAll') = pct(max(lS));
N('LsurAboveEps') = sprintf('%d', sum(lS > eps1)); N('LsurPninety') = pct(prctile(lS, 90));
N('CertN') = sprintf('%d', sum(isfinite([Q.lhat])));
flg = [Q.flag];
N('CertFlagN') = sprintf('%d', sum(flg));
N('RiskCaseN') = sprintf('%d', sum([Q.risk]));
tmA = reshape([Q.tabMiss], 2, [])'; tmA(~all(isfinite(tmA), 2), :) = NaN; [~, it] = max(tmA(:, 2) - tmA(:, 1)); it = it(isfinite(tmA(it, 2)));   % worst underestimate at the table values
if ~isempty(it), N('TabMissCase') = Q(it).name; N('TabMissEst') = pct(tmA(it, 1)); N('TabMissObs') = pct(tmA(it, 2)); end
lF = [Q.lFix]; lC = [Q.lClass];
N('CertFalseNeg') = sprintf('%d', sum(~flg & lF > eps1));
N('CertFalsePos') = sprintf('%d', sum(flg & lF <= eps1));
N('CertFalseNegEnd') = sprintf('%d', sum(~flg & [Q.lObs] > eps1));
N('CertMissHalf') = sprintf('%d', sum(~flg & lF > eps1/2)); N('CertUnflMax') = pct(max([0, lF(~flg)]));
N('CertUnder') = sprintf('%d', sum([Q.lhat] < 0.5*lF & lF > 1e-3));
N('LfixMed') = pct(median(lF)); N('LfixMax') = pct(max(lF)); N('LfixAboveHalf') = sprintf('%d', sum(lF > eps1/2));
N('LclassMed') = pct(median(lC)); N('LclassMax') = pct(max(lC)); N('LclassN') = sprintf('%d', sum(lC > 1e-3));
[~, ic] = max(lC); N('LclassCase') = caseLabel(Q(ic));
r = [Q.lhat]./lF; r = r(lF > 1e-3);                     % ratio where the fixing loss is resolvable (> 0.1 %)
if ~isempty(r), N('CertRatioRange') = sprintf('%.2f--%.1f', min(r), max(r)); end
if any(flg), N('CorrMaxAll') = pct(max(lO(flg))); end
N('LoperMax') = pct(max(lO)); N('LoperMed') = pct(median(lO));
N('PiAttMinAll') = pct(min([Q.PiAtt])); N('PiAttMaxAll') = pct(max([Q.PiAtt])); N('PiAttMed') = pct(median([Q.PiAtt]));
N('SevDphiMax') = sprintf('%.1f', max(abs([Q.dPhi]))); N('SevDchiMax') = sprintf('%.3f', max(abs([Q.dChi])));
wg = [Q.warmGap];
N('GuardBetterN') = sprintf('%d', sum(wg > 1e-3)); N('GuardBetterMax') = pct(max(wg));
N('GuardStarts') = sprintf('%d', sum([Q.nGuard])); N('GuardInvalid') = sprintf('%d', sum([Q.nGuardInv])); N('GuardRiskN') = sprintf('%d', sum([Q.nGuard] > 1));
N('SunActiveN') = sprintf('%d', sum([Q.sunActive]));
N('TimePsevenMed') = sprintf('%.0f', median([Q.tP7])); N('TimePsevenMax') = sprintf('%.0f', max([Q.tP7]));
N('TimeSixFMed') = sprintf('%.0f', median([Q.t6F]));
N('SevAltWorse') = '';
% revision (referee report): stress set, fixing loss after correction, unsolved cases
[m, i] = max(lF); N('LfixMaxCase') = caseLabel(Q(i)); N('LfixMaxCorr') = pct(Q(i).lFixOper);
N('LfixAboveEps') = sprintf('%d', sum(lF > eps1));
N('LfixOperMax') = pct(max([Q.lFixOper]));
[m, i] = max(lO); N('LoperAbsMax') = sprintf('%.1f', Q(i).dJop); N('LoperMaxCase') = caseLabel(Q(i));
cw = [Q.corrWorse]; iw = find(isfinite(cw));
if ~isempty(iw), [m, j] = max(cw(iw)); N('CorrWorse') = pct(m); N('CorrWorseCase') = caseLabel(Q(iw(j))); end
fr = isfinite([Q.tFree]) & [Q.freeOk];
N('FreeConvN') = sprintf('%d/%d', sum(fr), n); N('TimeFreeMed') = sprintf('%.0f', median([Q(fr).tFree]));
tu = reshape([Q.tauUp], 2, [])'; tu = tu(all(isfinite(tu), 2), :);
N('TauUpperFull') = sprintf('%d/%d', sum(all(tu > 0.5, 2)), size(tu, 1));
N('EpsProp') = sprintf('%.0f\\,g', 1e3*0.01*median([Q.J6best])/(220*9.80665));
mg = [Q.margin] > 0.05 + 1e-9; nmg = arrayfun(@caseLabel, Q(mg), 'UniformOutput', false);
N('MarginCases') = joinAnd(nmg);
iS = find(strcmp({Q.name}, 'S023'));
if ~isempty(iS), N('TabClassSwing') = pct(Q(iS).lTab - Q(iS).lSur); end
% cases not selected for their loss (selection rule 'why'); canonical cases count as such
byLoss = {};
if isfile(fsel)
    sel = jsondecode(fileread(fsel));
    w = {sel.why}; byLoss = arrayfun(@(x) sprintf('S%03d', x.k), sel(contains(w, 'l_int') | contains(w, 'near')), 'UniformOutput', false);
    solved = {Q.name}; allSel = arrayfun(@(x) sprintf('S%03d', x.k), sel, 'UniformOutput', false);
    % 6F initialization failed: no single-spacecraft subproblem converged (all J_i = Inf in
    % <name>.log), and the joint NLP did not converge within the wall time (S469, see its log)
    unsolved = setdiff(allSel, solved, 'stable'); isFail = false(size(unsolved));
    for u = 1:numel(unsolved)
        fl = fullfile(dir7, [unsolved{u} '.log']);
        isFail(u) = isfile(fl) && contains(fileread(fl), 'best J_i [Inf Inf Inf Inf Inf]');
    end
    failed = unsolved(isFail); notRun = unsolved(~isFail);
    N('SevFailCase') = joinAnd(failed); N('SevNotRun') = sprintf('%d', numel(notRun));
    if numel(failed) == 1, N('SevFailIts') = 'its'; N('SevFailFurther') = 'one further case';
    else, N('SevFailIts') = 'their'; nw = {'two', 'three', 'four'}; N('SevFailFurther') = sprintf('%s further cases', nw{min(numel(failed), 4) - 1}); end
    if isempty(notRun), N('SevNotRunNames') = '';     % sentence left out
    elseif numel(notRun) == 1, N('SevNotRunNames') = sprintf('One further point, %s, was not solved within the compute budget.', notRun{1});
    else, N('SevNotRunNames') = sprintf('The points %s were not solved within the compute budget.', joinAnd(notRun)); end
    N('SevSkipped') = sprintf('%d', numel(failed) + numel(notRun));
    un = [failed(:); notRun(:)];
    unRows = cell(size(un));
    for j = 1:numel(un)
        x = sel(strcmp(allSel, un{j}));
        why = ', not run'; if ismember(un{j}, failed), why = ''; end     % failures are explained in the text
        unRows{j} = sprintf('%s ($%.0f^\\circ$, $%.0f^\\circ$, %.2f%s)', un{j}, x.ThetaDeg, x.psi0Deg, x.rho, why);
    end
end
st = ~ismember({Q.name}, byLoss); N('LsurStratN') = sprintf('%d', sum(st));
N('LsurStratMed') = pct(median(lS(st))); N('LsurStratMax') = pct(max(lS(st)));
fid = fopen(fullfile(out, 'table_p6val.tex'), 'w');
for k = 1:n
    q = Q(k);
    lh = '--'; if isfinite(q.lhat), lh = sprintf('%.2f', 100*q.lhat); if q.flag, lh = [lh '$^\ast$']; end, end
    lt = sprintf('%.2f', 100*q.lTab); if ~q.tabValid, lt = [lt '$^\dagger$']; end
    nm = caseLabel(q); if q.margin > 0.05 + 1e-9, nm = [nm '$^\ddagger$']; end
    fprintf(fid, '%s & %.0f & %.0f & %.2f & %s & %.0f & %.0f & %s & %.2f & %.2f & %s & %.2f & %.1f & %.1f \\\\\n', ...
        nm, q.Theta, q.psi0, q.rho, yn(q.crosses), q.J7, q.J6best, lt, 100*q.lSur, ...
        100*q.lFix, lh, 100*q.lOper, q.dJop, 100*q.PiAtt);
end
N('SevUnsolvedList') = 'none';                    % listed in the table caption
if exist('unRows', 'var') && ~isempty(unRows), N('SevUnsolvedList') = strjoin(unRows, '; '); end
fclose(fid);
end

function p6PanelLoss(ax, Q, eps1)
% losses vs Theta: table values (grey circles), relaxation optimum (black squares),
% after the corrective solve (triangles); filled: slew crosses the keep-out
n = numel(Q); cP = colRel(); cT = colTab(); cG = colEps();
hold(ax, 'on');
fl = 100*max([Q.lTab], 1.3e-5); fs = 100*max([Q.lSur], 1.3e-5); fo = 100*max([Q.lOper], 1.3e-5);   % 0 drawn at the axis floor
cr = [Q.crosses];
thS = [Q.Theta] - 1; thT = [Q.Theta] + 1;          % squares left, circles right: no overlap
plot(ax, [0 170], 100*eps1*[1 1], '--', 'Color', cG, 'LineWidth', 0.8);
text(ax, 172, 100*eps1, '\epsilon', 'FontSize', 8, 'Color', cG, 'Clipping', 'off');
for k = 1:n
    if fo(k) < fs(k)*0.98
        plot(ax, thS(k)*[1 1], [fs(k), fo(k)], '-', 'Color', cP, 'LineWidth', 0.6);
        plot(ax, thS(k), fo(k), 'v', 'Color', cP, 'MarkerFaceColor', 'w', 'MarkerSize', 4);
    end
end
h1 = plot(ax, thT(~cr), fl(~cr), 'o', 'Color', cT, 'MarkerSize', 4.5, 'LineWidth', 0.9);
plot(ax, thT(cr), fl(cr), 'o', 'Color', cT, 'MarkerFaceColor', cT, 'MarkerSize', 4.5);
h2 = plot(ax, thS(~cr), fs(~cr), 's', 'Color', cP, 'MarkerSize', 4.5, 'LineWidth', 0.9);
plot(ax, thS(cr), fs(cr), 's', 'Color', cP, 'MarkerFaceColor', cP, 'MarkerSize', 4.5);
h3 = plot(ax, NaN, NaN, 'v', 'Color', cP, 'MarkerFaceColor', 'w', 'MarkerSize', 4);
h4 = plot(ax, NaN, NaN, 's', 'Color', [0.4 0.4 0.4], 'MarkerFaceColor', [0.4 0.4 0.4], 'MarkerSize', 4.5);
set(ax, 'YScale', 'log', 'YTick', 10.^(-3:0)); ylim(ax, [1e-3 5]);
legend(ax, [h2 h1 h3 h4], {'relaxation optimum $x_{\mathcal{R}}^*$', 'table values', 'after correction', 'filled: crosses keep-out'}, 'Location', 'southoutside', 'NumColumns', 2, 'Box', 'off', 'FontSize', 7, 'Interpreter', 'latex');
xlabel(ax, '\Theta [deg]'); ylabel(ax, 'loss vs. best known [%]');
paperStyle(ax, '(a) loss of fixing the precomputed values');
end

function p6PanelCert(ax, Q, eps1)
% first-order estimate vs observed fixing loss; crosses: estimate at the table values
cP = colRel(); cG = colEps(); cr = [Q.crosses];
hold(ax, 'on');
le = 100*max([Q.lhat], 1e-4); lo = 100*max([Q.lFix], 1e-4);   % the certificate predicts the fixing loss
plot(ax, [1e-4 10], [1e-4 10], ':', 'Color', [0.6 0.6 0.6]);
plot(ax, 100*eps1/2*[1 1], [1e-4 10], '--', 'Color', cG, 'LineWidth', 0.8);
plot(ax, [1e-4 10], 100*eps1*[1 1], '--', 'Color', cG, 'LineWidth', 0.8);
plot(ax, [1e-4 10], 100*eps1/2*[1 1], ':', 'Color', cG, 'LineWidth', 0.8);
text(ax, 100*eps1/2*1.1, 1.6e-3, '\epsilon/2', 'FontSize', 8, 'Color', cG);
text(ax, 5.6, 100*eps1/2, '\epsilon/2', 'FontSize', 8, 'Color', cG, 'Clipping', 'off', 'VerticalAlignment', 'top');
text(ax, 5.6, 100*eps1, '\epsilon', 'FontSize', 8, 'Color', cG, 'Clipping', 'off', 'VerticalAlignment', 'bottom');
hv = isfinite([Q.lhat]);                          % cases with a certificate at the Problem 7 optimum
plot(ax, le(~cr & hv), lo(~cr & hv), 'o', 'Color', cP, 'MarkerSize', 4.5, 'LineWidth', 0.9);
plot(ax, le(cr & hv), lo(cr & hv), 'o', 'Color', cP, 'MarkerFaceColor', cP, 'MarkerSize', 4.5);
tm = reshape([Q.tabMiss], 2, [])'; it = find(all(isfinite(tm), 2));
for j = it'
    xm = 100*max(tm(j, 1), 1e-5); ym = 100*max(tm(j, 2), 1e-5);
    plot(ax, xm, ym, 'x', 'Color', colTab(), 'MarkerSize', 7, 'LineWidth', 1.4);
    text(ax, xm*0.75, ym*1.45, caseLabel(Q(j)), 'FontSize', 7, 'Color', colTab(), 'HorizontalAlignment', 'right');
end
set(ax, 'XScale', 'log', 'YScale', 'log', 'XTick', 10.^(-3:0), 'YTick', 10.^(-3:0)); xlim(ax, [1e-3 5]); ylim(ax, [1e-3 5]);
xlabel(ax, 'estimated loss [%]'); ylabel(ax, 'observed fixing loss [%]');
paperStyle(ax, '(b) first-order loss estimate');
end

function q = p6case(dir7, name, T)
% merge all Problem 6 solutions of one case (only validated ones count)
q = [];
f0 = fullfile(dir7, [name '.mat']); fT = fullfile(dir7, [name '_table.mat']);
if ~isfile(f0) || ~isfile(fT), return, end
S = load(f0, 'R', 'P7s'); L = load(fT, 'U'); R = S.R; U = L.U;
if ~isfield(R, 'val6F'), return, end
ok = @(v) isstruct(v) && all(v.accepted);
c = struct('J', {}, 'phi', {}, 'chi', {});
if isfield(R, 'valFree') && ok(R.valFree) && isfinite(R.J6), c(end + 1) = struct('J', R.J6, 'phi', R.phiTau6Deg, 'chi', R.chi6); end
if ok(R.val6F), c(end + 1) = struct('J', R.J6F, 'phi', R.phiTau7Deg, 'chi', R.chi7); end
if isfield(U, 'valAlt') && ok(U.valAlt), c(end + 1) = struct('J', U.J6alt, 'phi', U.phiTau6altDeg, 'chi', U.chi6alt); end
J0tab = R.J6F;
if U.solved6Ftab
    J0tab = U.J6Ftab;
    if isfield(U, 'val6Ftab') && ok(U.val6Ftab), c(end + 1) = struct('J', U.J6Ftab, 'phi', NaN, 'chi', U.chiTab); end
end
W = []; fc = fullfile(dir7, [name '_corr.mat']); if ~isfile(fc), fc = fullfile(dir7, [name '_corr_v1.mat']); end
if isfile(fc), Lw = load(fc, 'W'); W = Lw.W; end
for fv = {fullfile(dir7, [name '_corr.mat']), fullfile(dir7, [name '_corr_v1.mat'])}
    if ~isfile(fv{1}), continue, end
    Lv = load(fv{1}, 'W'); V = Lv.W;
    if isfield(V, 'valC') && ok(V.valC), c(end + 1) = struct('J', V.Jc, 'phi', V.x1(1), 'chi', V.x1(2)); end %#ok<AGROW>
    if isfield(V, 'J6free') && isfinite(V.J6free), c(end + 1) = struct('J', V.J6free, 'phi', V.phiTau6Deg, 'chi', V.chi6); end %#ok<AGROW>
end
nG = 0; nGi = 0; fg = fullfile(dir7, [name '_guard.mat']);
if isfile(fg)
    Lg = load(fg, 'G'); G = Lg.G; nG = numel(G.offsetDeg); nGi = sum(~G.valid);
    for j = find(G.valid), c(end + 1) = struct('J', G.J6(j), 'phi', G.phiTau6Deg(j), 'chi', G.chi6(j)); end %#ok<AGROW>
end
[Jb, ib] = min([c.J]);
q.name = name; q.Theta = R.ThetaDeg; q.psi0 = R.psi0Deg; q.rho = R.rho; q.crosses = R.crossesKeepOut;
J7 = R.J7_400;
ff = fullfile(dir7, [name '_fine.mat']);           % N = 400 cost deferred to stage7Fine
if ~isfinite(J7) && isfile(ff), Lf = load(ff, 'J'); J7 = Lf.J; end
q.J7 = J7; q.J6best = Jb;
q.lSur = R.J6F/Jb - 1; q.lTab = J0tab/Jb - 1;
q.tabValid = ~U.solved6Ftab || ~isfield(U, 'val6Ftab') || ok(U.val6Ftab);
q.valid = ok(R.val6F) && q.tabValid;
z = treeRisk(T, deg2rad(R.ThetaDeg), deg2rad(R.psi0Deg), R.rho, R.d5/R.B0);
q.risk = z.flag;                                  % table self-diagnosis (informational; see riskRule)
q.flag = false; q.lhat = NaN; q.lObs = q.lSur; q.lOper = q.lSur;   % operational: Problem 7 online, then 6F
if ~isempty(W) && startsWith(W.at, 'P7 optimum')  % certificate at the Problem 7 optimum
    q.flag = W.flag; q.lhat = W.lhat; q.lObs = W.J0/Jb - 1;
    if W.flag && isfinite(W.Jc), q.lOper = min(W.J0, W.Jc)/Jb - 1; end
end
% local reference: best solution reached from the same start by freeing or moving the shared
% variables (same attitude-path classes); splits l_sur into fixing loss and attitude-class loss
Jloc = min(R.J6, R.J6F);
if ~isempty(W) && startsWith(W.at, 'P7 optimum')
    for fn = {'Jc', 'J6free'}
        if isfield(W, fn{1}) && isfinite(W.(fn{1})), Jloc = min(Jloc, W.(fn{1})); end
    end
end
q.lFix = R.J6F/Jloc - 1; q.lClass = Jloc/Jb - 1;
q.tabMiss = [NaN NaN];                             % certificate evaluated at the table values
for fv = {fullfile(dir7, [name '_corr_tab.mat']), fullfile(dir7, [name '_corr_v1.mat'])}
    if ~isfile(fv{1}), continue, end
    Lx = load(fv{1}, 'W');
    if strcmp(Lx.W.at, 'table'), q.tabMiss = [Lx.W.lhat, Lx.W.J0/Jb - 1]; end
end
q.PiAtt = (Jb - J7)/Jb;
wr = @(a) mod(a + 180, 360) - 180;
q.dPhi = wr(c(ib).phi - R.phiTau7Deg); q.dChi = c(ib).chi - R.chi7;
if ~isfinite(q.dPhi), q.dPhi = 0; end
q.warmGap = min(R.J6, R.J6F)/Jb - 1;            % how much the stage7 warm start overestimated J6*
q.nGuard = nG; q.nGuardInv = nGi;
q.sunActive = isfield(R, 'valFree') && any(R.valFree.maxLamSun > 1e-3);
q.tP7 = S.P7s.time; q.t6F = R.time6F_min;
q.tFree = NaN; q.freeOk = false;
if isfield(R, 'timeFree_min'), q.tFree = R.timeFree_min; end
if isfield(R, 'statusFree'), q.freeOk = strcmp(R.statusFree, 'Solve_Succeeded'); end
q.margin = 0.05; if isfield(R, 'sunMarginDeg') && ~isempty(R.sunMarginDeg), q.margin = R.sunMarginDeg; end
% fixing loss after the correction (same start: J_loc includes the corrective solve)
q.lFixOper = q.lFix; q.corrWorse = NaN;
if q.flag && isfinite(W.Jc)
    q.lFixOper = min(W.J0, W.Jc)/Jloc - 1;
    if W.Jc > W.J0, q.corrWorse = W.Jc/W.J0 - 1; end
end
q.dJop = q.lOper*Jb;
% arrival time at the upper bound (tau = tf) in 6F and in the free Problem 6
q.tauUp = [NaN NaN];
try
    Lf6 = load(f0, 'F'); F6 = Lf6.F;
    q.tauUp(1) = F6.sixF.tauAtUpper;
    if isfield(F6, 'free'), q.tauUp(2) = F6.free.tauAtUpper; end
catch
end
end

function s = caseLabel(q)
s = q.name;
if strcmp(s, 'bench'), s = 'benchmark'; end
end

%% ------------------------------------------------------------------ numbers
function numRisk(file, N)
% table self-diagnosis (studies/lut/riskRule.m): chosen on seed 9, checked on seed 8
L = load(file, 'res');
for s = {'final3', 'final2'}
    Z = L.res.(s{1}); l = [Z.loss]; f = [Z.flag]; fail = l >= 0.005; lp = l; lp(f) = 0;
    tag = 'Nine'; if strcmp(s{1}, 'final2'), tag = 'Eight'; end
    N(['RiskFrac' tag]) = sprintf('%.0f\\,\\%%', 100*mean(f));
    N(['RiskFail' tag]) = sprintf('%d', sum(fail)); N(['RiskCaught' tag]) = sprintf('%d', sum(fail & f));
    N(['RiskUnflMax' tag]) = pct(max(l(~f)));
    N(['RiskTabPnn' tag]) = pct(prctile(l, 99)); N(['RiskPipePnn' tag]) = pct(prctile(lp, 99));
    N(['RiskPipeMax' tag]) = pct(max(lp));
end
end

function numStage0(file, N)
L = load(file, 'R'); R = L.R;
N('MeshRelFifty') = pct(R.mesh.relToN400(1)); N('MeshRelTwoHundred') = pct(R.mesh.relToN400(3));
N('TauDecreasing') = sprintf('%d/%d', sum(R.tau.decreasing), numel(R.tau.decreasing));
N('OffsetGainMax') = pct(max([R.offset.gain])); N('OffsetNormalMax') = sprintf('%.1f', max([R.offset.dNormal]));
N('EpochLossMax') = pct(max([R.epoch.loss])); N('EpochDphiMax') = sprintf('%.1f', max(abs([R.epoch.dDphi])));
end

function numRound1(tests, N)
R = okTests(tests); l = arrayfun(@(r) r.loss.full, R);
N('RonePfifty') = pct(prctile(l, 50)); N('RonePnn') = pct(prctile(l, 99)); N('RoneMax') = pct(max(l));
N('RoneFrac') = sprintf('%.1f', 100*mean(l < 0.005)); N('RoneN') = sprintf('%d', numel(l));
end

function numSeed8(tests, N)
% independent test set of seed 8 on the table before round 4 (its failures
% triggered round 4)
R = okTests(tests); l = arrayfun(@(r) r.loss.full, R);
N('SeightPnn') = pct(prctile(l, 99)); N('SeightMax') = pct(max(l));
N('SeightFrac') = sprintf('%.1f', 100*mean(l < 0.005)); N('SeightNfail') = sprintf('%d', sum(l >= 0.005));
N('SeightN') = sprintf('%d', numel(l));
end

function numIdentity(file, N)
L = load(file, 'ident'); I = L.ident;
N('IdentityMax') = sprintf('%.0e', max([I.minDiff])); e = floor(log10(max([I.relDiff]))); N('IdentityAllMax') = sprintf('%.0f\\times10^{%d}', max([I.relDiff])/10^e, e);
N('IdentityN') = sprintf('%d', numel(I));
end

function numTree(T, N)
assert(~isempty(T), 'no adaptive table');
st = [T.leaf.status];
N('TreeNodes') = sprintf('%d', numel(T.nodes)); N('TreeLeaves') = sprintf('%d', size(T.L, 1));
N('TreeFloor') = sprintf('%d', sum(st == "floor")); N('TreeLevels') = sprintf('%d', max([T.leaf.level]));
N('TreeTests') = sprintf('%d', numel(T.tests));
N('TreeVer') = sprintf('%d/%d', sum(arrayfun(@(n) all(n.ver), T.nodes)), numel(T.nodes));
fl = st == "floor"; lossMax = [T.leaf.lossMax];
if isfield(T, 'recheck')        % re-certification of the final table at all stored test points (requery.m)
    fl = false(size(st)); fl(T.recheck.fail) = true; lossMax = T.recheck.leafMax';
    N('TreeFloor') = sprintf('%d', sum(fl));
    N('TreeRecheckMax') = pct(max(lossMax(~fl)));
    N('TreeRecheckLeaves') = sprintf('%d', sum(T.recheck.leafN > 0));
end
if any(fl)
    Lf = T.L(fl, :);
    N('FloorTheta') = sprintf('%.0f to %.0f', rad2deg(min(Lf(:, 1))), rad2deg(max(Lf(:, 2))));
    N('FloorThetaMax') = sprintf('%.1f', rad2deg(max(Lf(:, 2))));
    N('FloorPsi') = sprintf('%.0f--%.0f', rad2deg(min(Lf(:, 3))), rad2deg(max(Lf(:, 4))));
    N('FloorLossMax') = pct(max(lossMax(fl)));
end
end

function numTree1(file, N)
L = load(file, 'T'); T = L.T;
N('TreeOneNodes') = sprintf('%d', numel(T.nodes)); N('TreeOneLeaves') = sprintf('%d', size(T.L, 1));
N('TreeOneTests') = sprintf('%d', numel(T.tests));
end

function writeNumbers(N, file)
fid = fopen(file, 'w');
fprintf(fid, '%% generated by plotLutReport.m on %s\n', char(datetime('now')));
k = keys(N);
for i = 1:numel(k)
    fprintf(fid, '\\newcommand{\\n%s}{%s}\n', regexprep(k{i}, '[^A-Za-z]', ''), N(k{i}));
end
fclose(fid);
end

%% ------------------------------------------------------------------ helpers
function [D, C, G] = queryGrid(T, th, ps, rho)
D = zeros(numel(ps), numel(th)); C = D; G = D;
for i = 1:numel(th)
    for j = 1:numel(ps)
        q = treeQuery(T, th(i), ps(j), rho);
        D(j, i) = q.dphi; C(j, i) = q.chi; G(j, i) = q.gap12;
    end
end
end

function drawCells(ax, T)
L = rad2deg(T.L);
for k = 1:size(L, 1)
    if T.leaf(k).level == 0, continue, end
    rectangle(ax, 'Position', [L(k, 1), L(k, 3), L(k, 2) - L(k, 1), L(k, 4) - L(k, 3)], ...
        'EdgeColor', [0.2 0.2 0.2 0.35], 'LineWidth', 0.3);
end
end

function drawJumps(ax, th, ps, D, col)
% midpoints of grid edges across which Delta phi jumps by more than 30 deg
if nargin < 5, col = [0 0 0]; end
[TT, PP] = meshgrid(rad2deg(th), rad2deg(ps));
jx = abs(wrap(diff(D, 1, 2))) > deg2rad(30);
jy = abs(wrap(diff(D, 1, 1))) > deg2rad(30);
Tx = 0.5*(TT(:, 1:end-1) + TT(:, 2:end)); Px = PP(:, 1:end-1);
Ty = TT(1:end-1, :); Py = 0.5*(PP(1:end-1, :) + PP(2:end, :));
plot(ax, [Tx(jx); Ty(jy)], [Px(jx); Py(jy)], '.', 'Color', col, 'MarkerSize', 2);
end

function fmtMap(ax, cmap, cl, ttl)
set(ax, 'YDir', 'normal'); colormap(ax, cmap); clim(ax, cl);
xlabel(ax, '\Theta [deg]'); ylabel(ax, '\psi_0 [deg]'); title(ax, ttl, 'FontWeight', 'normal');
yticks(ax, 0:45:180); xticks(ax, 0:30:180); axis(ax, 'tight'); box(ax, 'on');
end

function m = cyclicMap()
% perceptually smooth cyclic map (white at 0, blue at -90, dark at 180,
% red at +90), closed at +-180
h = linspace(0, 1, 256)';
w = [1 1 1]; b = [0.15 0.35 0.75]; d = [0.15 0.12 0.18]; r = [0.80 0.25 0.15];
K = [d; b; w; r; d]; x = linspace(0, 1, 5);
m = interp1(x, K, h);
end

function m = redBlue()
x = linspace(0, 1, 5)';
K = [0.10 0.25 0.60; 0.55 0.70 0.90; 0.97 0.97 0.97; 0.95 0.65 0.55; 0.70 0.15 0.10];
m = interp1(x, K, linspace(0, 1, 256)');
end

function a = wrap(a)
a = mod(a + pi, 2*pi) - pi;
end

function R = okTests(tests)
ok = cellfun(@(r) isempty(r.error), tests);
R = [tests{ok}];
end

function [md, lab] = modes()
md = {'full', 'coarse', 'direct', 'noRho', 'noPsi', 'thetaOnly', 'const', 'chic', 'geo'};
lab = {'adaptive', 'coarse', 'direct', 'no \rho', 'no \psi_0', '\Theta only', 'constant', '\chi_c', 'kinematic'};
end

function s = pct(x)
if ~isfinite(x), s = '--'; return, end
x = 100*x;
if abs(x) >= 10, s = sprintf('%.0f\\,\\%%', x);
elseif abs(x) >= 1, s = sprintf('%.1f\\,\\%%', x);
elseif abs(x) >= 0.01, s = sprintf('%.2f\\,\\%%', x);
else, s = sprintf('%.1g\\,\\%%', x);
end
end

function s = pctRange(x)
% 'a--b' in percent, or one value if both ends print the same
a = pct(min(x)); b = pct(max(x));
if strcmp(a, b), s = a; else, s = [a '--' b]; end
end

function s = joinAnd(c)
% 'a', 'a and b', 'a, b and c'
c = cellstr(c);
if isempty(c), s = ''; elseif numel(c) == 1, s = c{1};
else, s = [strjoin(c(1:end-1), ', ') ' and ' c{end}]; end
end

function s = yn(b)
if b, s = 'yes'; else, s = 'no'; end
end

function save1(f, file)
exportgraphics(f, file, 'ContentType', 'vector');
close(f);
end
