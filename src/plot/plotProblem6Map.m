function fig = plotProblem6Map(A, p, outDir)
%PLOTPROBLEM6MAP Problem 6 without collision avoidance (Stage A): the
%   relaxed fleet impulse J6'(phiTau, chi) over the Problem 4 sweep phases
%   and the centre offsets, with the joint relaxed optimum, saved as
%   p6_phase_chi_map.png in outDir.
%   (a) heat map of J6' - min J6' (log colour scale), (b) J6' against chi
%   for every phase, with the lower envelope and the optimum.
inGrid = ~A.isPresc;
phis = rad2deg(A.phis(inGrid)); [phis, o] = sort(phis);
J = A.J(inGrid, :); J = J(o, :);
Jmin = min(J(:));
fig = newFigure('p6Map', [50 50 1400 600]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf(['Problem 6 without collision avoidance: fleet impulse J_6''(\\phi_\\tau, \\chi), ' ...
    'joint optimum %.2f N s at \\phi_\\tau = %.2f\\circ, \\chi = %.4f (%.1f m)'], A.J6relaxed, ...
    rad2deg(A.phiRelaxed), A.chiRelaxed, A.chiRelaxed*norm(A.delta5)), 'FontSize', 12);
ax = nexttile(tl);
imagesc(ax, 1:numel(A.chis), phis, log10(J - Jmin + 1), 'AlphaData', ~isnan(J));   % blank: a subproblem failed
axis(ax, 'xy'); hold(ax, 'on'); set(ax, 'Color', [0.9 0.9 0.9]);
cb = colorbar(ax); cb.Label.String = 'log_{10}(J_6'' - min + 1 N s)';
xticks(ax, 1:numel(A.chis)); xticklabels(ax, compose('%g', A.chis));
xlabel(ax, '\chi (grid)'); ylabel(ax, '\phi_\tau (deg)');
[im, ic] = find(J == Jmin, 1);
plot(ax, ic, phis(im), 'wp', 'MarkerSize', 16, 'MarkerFaceColor', 'w');
cx = interp1(A.chis, 1:numel(A.chis), A.chiRelaxed);
plot(ax, cx, rad2deg(A.phiRelaxed), 'kp', 'MarkerSize', 14, 'MarkerFaceColor', 'r');
title(ax, '(a) grid map (white star: grid minimum, red: joint optimum)', 'FontWeight', 'normal');
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
for m = 1:numel(phis)
    plot(ax, A.chis, J(m, :), '-', 'Color', [0.75 0.75 0.75], 'HandleVisibility', 'off');
end
plot(ax, A.chis, min(J, [], 1), 'k-o', 'LineWidth', 1.8, 'MarkerFaceColor', 'k', ...
     'DisplayName', 'best phase per \chi');
plot(ax, A.chiRelaxed, A.J6relaxed, 'rp', 'MarkerSize', 14, 'MarkerFaceColor', 'r', ...
     'DisplayName', sprintf('joint optimum: \\chi = %.4f, %.2f N s', A.chiRelaxed, A.J6relaxed));
xline(ax, p.centre.chiStart, ':', 'DisplayName', sprintf('straight-line estimate \\chi = %.3f', p.centre.chiStart));
set(ax, 'XScale', 'log'); xlim(ax, [0.02 1]);
xlabel(ax, '\chi (log scale; \chi = 0 at the left edge of (a))'); ylabel(ax, 'J_6'' (N s)');
legend(ax, 'Location', 'northwest');
title(ax, '(b) J_6'' against \chi (grey: every phase)', 'FontWeight', 'normal');
exportgraphics(fig, fullfile(outDir, 'p6_phase_chi_map.png'), 'Resolution', 200);
end
