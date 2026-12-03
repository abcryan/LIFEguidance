function figs = plotProblem6(F, M, P5, A, p, outDir)
%PLOTPROBLEM6 Problem 6 figures (Sec. 5.3), saved as PNG to outDir:
%   p6_chi_sweep    J6(chi) at the fixed phase, stacked per spacecraft,
%                   with chi*, the relaxed map's best phase per chi, and a
%                   zoom on small chi with the multiplier slope at chi = 0
%   p6_impulse      total fleet impulse of Problems 5 and 6 with the saving
%                   S6, and the change per spacecraft (combiner vs collectors)
%   p6_separation   minimum separation and the crossing pairs over time,
%                   Problems 5 and 6, with dmin
%   (p6_phase_chi_map is written by studies/problem6Sweep.m.)
list = {
    'p6_chi_sweep',  @() sweepFig(F, M, A, p)
    'p6_impulse',    @() impulseFig(M, p)
    'p6_separation', @() separationFig(F, M, P5, p)
    };
for k = 1:size(list, 1)
    figs.(list{k, 1}) = list{k, 2}();
    exportgraphics(figs.(list{k, 1}), fullfile(outDir, [list{k, 1} '.png']), 'Resolution', 200);
end
end

function fig = sweepFig(F, M, A, p)
s = plotStyle(); nS = numel(F.res); d5 = norm(F.delta5);
sw = M.sweep; ok = [sw.success];
fig = newFigure('p6Sweep', [50 50 1450 600]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf(['Problem 6: fleet impulse against the formation-centre offset \\chi (\\phi_\\tau fixed at %.2f\\circ, ' ...
    'collision avoidance d_{min} = %.0f m); \\chi^* = %.4f (%.1f m), J_6^* = %.2f N s'], rad2deg(F.phiFixed), ...
    p.collision.dmin, M.chi, M.offsetM, M.J6), 'FontSize', 12);
% (a) stacked per spacecraft over the sweep
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
x = 1:numel(sw); Ji = reshape([sw.Ji], nS, [])'; Ji(~ok, :) = NaN;
b = bar(ax, x, Ji, 0.6, 'stacked');
for i = 1:nS, b(i).FaceColor = s.sc(i,:); b(i).DisplayName = sprintf('%d %s', i, p.fleet.name(i)); end
for k = find(ok)
    text(ax, x(k), sw(k).J_Ns, sprintf('%.0f', sw(k).J_Ns), 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'bottom', 'FontSize', 9);
end
if ~isempty(A)
    best = min(A.J(~A.isPresc, :), [], 1);
    [tf, loc] = ismember([sw.chi], A.chis);
    yb = NaN(size(x)); yb(tf) = best(loc(tf));
    plot(ax, x, yb, 'k--o', 'LineWidth', 1.4, 'DisplayName', 'without collisions, best phase (Stage A)');
end
xticks(ax, x); xticklabels(ax, compose('%g\n(%.0f m)', [sw.chi; [sw.chi]*d5]'));
xlabel(ax, '\chi (offset)'); ylabel(ax, 'total impulse (N s)');
legend(ax, 'Location', 'northwest', 'FontSize', 8);
title(ax, '(a) J_6(\chi) by spacecraft (collision-constrained, fixed phase)', 'FontWeight', 'normal');
% (b) zoom on small chi
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
sel = ok & [sw.chi] <= 0.1;
plot(ax, [sw(sel).chi], [sw(sel).J_Ns], 'o-', 'Color', [0.2 0.2 0.6], 'LineWidth', 1.6, ...
     'MarkerFaceColor', [0.2 0.2 0.6], 'DisplayName', 'J_6(\chi), sweep');
cc = [0 0.04];
plot(ax, cc, sw(1).J_Ns + M.dJdchi0*cc, 'r-', 'LineWidth', 1.4, 'DisplayName', ...
     sprintf('slope at \\chi = 0 from the multiplier: %.1f N s', M.dJdchi0));
plot(ax, M.chi, M.J6, 'p', 'MarkerSize', 16, 'MarkerFaceColor', 'r', 'Color', 'k', 'DisplayName', ...
     sprintf('optimum \\chi^* = %.4f: %.2f N s', M.chi, M.J6));
yline(ax, M.J5, 'k--', sprintf('J_5^* = %.2f N s', M.J5), 'LabelHorizontalAlignment', 'left');
xline(ax, p.centre.chiStart, ':', 'straight-line estimate', 'LabelVerticalAlignment', 'bottom');
xlabel(ax, '\chi'); ylabel(ax, 'J_6 (N s)'); legend(ax, 'Location', 'northwest');
title(ax, '(b) small offsets', 'FontWeight', 'normal');
end

function fig = impulseFig(M, ~)
s = plotStyle(); nS = numel(M.Ji);
fig = newFigure('p6Impulse', [50 50 1250 560]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf(['Total fleet impulse: Problem 5 (centre on the reference) vs Problem 6 (free centre, ' ...
    '\\chi^* = %.4f, %.1f m): S_6 = J_5^* - J_6^* = %.2f N s (%.2f%%)'], M.chi, M.offsetM, M.S6, 100*M.S6rel), ...
    'FontSize', 12);
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
tot = [M.J5, M.J6];
bar(ax, 1, tot(1), 0.5, 'FaceColor', [0.6 0.6 0.6]); bar(ax, 2, tot(2), 0.5, 'FaceColor', [0.2 0.2 0.2]);
for k = 1:2
    text(ax, k, tot(k), sprintf('%.2f N s', tot(k)), 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'bottom', 'FontWeight', 'bold', 'FontSize', 11);
end
yl = [floor(min(tot) - 10), ceil(max(tot) + 8)];
plot(ax, [1.25 2.6], tot([1 1]), 'g:', 'LineWidth', 1.2);
plot(ax, [2.45 2.6 2.6 2.45], [tot(1) tot(1) tot(2) tot(2)], '-', 'Color', [0 0.5 0], 'LineWidth', 1.6);
text(ax, 2.63, mean(tot), sprintf('S_6\n%.2f N s\n(%.2f%%)', M.S6, 100*M.S6rel), 'Color', [0 0.5 0], ...
     'FontWeight', 'bold', 'VerticalAlignment', 'middle');
xticks(ax, 1:2); xticklabels(ax, {'Problem 5', 'Problem 6'}); xlim(ax, [0.4 3.1]); ylim(ax, yl);
ylabel(ax, 'total fleet impulse (N s)');
title(ax, sprintf('(a) total (y-axis from %d N s)', yl(1)), 'FontWeight', 'normal');
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
dJ = M.Ji - M.J5i; dJ(abs(dJ) < 5e-3) = 0;
for i = 1:nS
    bar(ax, i, dJ(i), 0.6, 'FaceColor', s.sc(i,:));
    text(ax, i, dJ(i), sprintf('%+.2f', dJ(i)), 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', ifelse(dJ(i) >= 0, 'bottom', 'top'), 'FontSize', 10);
end
bar(ax, nS + 1.5, -M.S6, 0.6, 'FaceColor', [0.2 0.2 0.2]);
text(ax, nS + 1.5, -M.S6, sprintf('%+.2f', -M.S6), 'HorizontalAlignment', 'center', ...
     'VerticalAlignment', ifelse(-M.S6 >= 0, 'bottom', 'top'), 'FontWeight', 'bold', 'FontSize', 10);
yline(ax, 0, 'k-');
xticks(ax, [1:nS, nS + 1.5]); xticklabels(ax, [compose('%d', 1:nS), {'total'}]);
xlim(ax, [0.3 nS + 2.2]); yr = [min([dJ, -M.S6, 0]), max([dJ, -M.S6, 0])];
ylim(ax, yr + [-1 1]*max(2, 0.15*diff(yr)));
xlabel(ax, 'spacecraft (1-4 collectors, 5 combiner)'); ylabel(ax, 'J_{6,i} - J_{5,i} (N s)');
title(ax, '(b) shift between combiner and collectors', 'FontWeight', 'normal');
end

function fig = separationFig(F, M, P5, p)
s = plotStyle(); cd = p.collision;
fig = newFigure('p6Separation', [50 50 1300 520]);
ax = axes(fig); hold(ax, 'on'); grid(ax, 'on');
d = M.dist; d5 = P5.metrics.dist; cps = F.pairs;
for k = 1:size(cps, 1)
    kk = find(ismember(d.pairs, cps(k,:), 'rows')); c = s.sc(cps(k,1), :);
    plot(ax, d5.t, d5.D(kk,:), '--', 'Color', c, 'LineWidth', 1.2, 'DisplayName', ...
         sprintf('(%d,%d) Problem 5', cps(k,:)));
    plot(ax, d.t, d.D(kk,:), '-', 'Color', c, 'LineWidth', 2, 'DisplayName', ...
         sprintf('(%d,%d) Problem 6: min %.2f m', cps(k,:), M.minima(kk).dMin));
end
plot(ax, d.t, min(d.D, [], 1), 'k-', 'LineWidth', 1, 'DisplayName', 'Problem 6, minimum over all pairs');
yline(ax, cd.dmin, 'r-', 'LineWidth', 1.4, 'DisplayName', sprintf('d_{min} = %.0f m', cd.dmin));
xlim(ax, [0 d.t(end)]); ylim(ax, [0 100]);
xlabel(ax, 'Time t (s)'); ylabel(ax, 'd_{ij} (m)'); legend(ax, 'Location', 'northwest');
title(ax, sprintf(['Problem 6: separations of the crossing pairs (solid) vs Problem 5 (dashed); smallest ' ...
    'separation %.3f m (%d,%d), propagated, exact'], M.minSep, M.minSepPair), 'FontWeight', 'normal');
end

function s = ifelse(c, a, b)
if c, s = a; else, s = b; end
end
