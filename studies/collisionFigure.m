%% Collision avoidance, Problem 4 vs Problem 5: one square figure
%  From the saved solutions (results/problem4, results/problem5; no
%  re-solve). Two 3D panels side by side, same scale and camera, each
%  zoomed onto the closest approach of the crossing pair (pair) in its own
%  target formation frame O^f (distances are frame-invariant): the
%  spacecraft models at true scale inside their spheres of radius dmin/2
%  (touching at d = dmin), with their thrusters (plumes: thrust within
%  +-plumeWindow), the paths with 5-min dots, and below each panel the
%  thrust of both collectors over the manoeuvre with the encounter marked.
%  Dark background. Writes results/problem5/p5_collision_3d.png (square).
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectRoot, 'src')));
p = lifeParameters();
d4 = load(fullfile(projectRoot, 'results', 'problem4', 'solution.mat'), 'fleet');
d5 = load(fullfile(projectRoot, 'results', 'problem5', 'solution.mat'), 'fleet');
F = {d4.fleet, d5.fleet}; dmin = p.collision.dmin; rs = dmin/2;
pair = [1 3];                          % the crossing pair shown
halfWidth = 23;                        % [m] zoom window about the closest approach
plumeWindow = 150;                     % [s]
col = [0.25 0.85 1.00; 1.00 0.40 0.80; 0.55 1.00 0.40; 0.75 0.65 1.00];
bad = [1.00 0.30 0.30]; good = [0.30 1.00 0.55];
bgc = [0.04 0.05 0.09]; fg = [0.92 0.94 1.00]; dim = [0.60 0.65 0.78];
az = -30; el = 55; Vm = viewmtx(az, el); ex = Vm(1, 1:3)'; ey = Vm(2, 1:3)';   % screen axes

% Paths in O^f on a common time grid, closest approach per problem
t = F{2}.res{1}.prop.t; pos = cell(2, 2); ca = struct('d', {}, 't', {}, 'q', {});
for m = 1:2
    for j = 1:2
        r = F{m}.res{pair(j)};
        pos{m, j} = interp1(r.prop.t, (r.prop.x(8:10,:) + r.p.rfp)', t)';
    end
    [dm, im] = min(vecnorm(pos{m, 1} - pos{m, 2}));
    ca(m).d = dm; ca(m).t = t(im); ca(m).q = [pos{m, 1}(:, im), pos{m, 2}(:, im)];
end
J = [F{1}.info.J, F{2}.info.J];

fig = figure('Color', bgc, 'Units', 'pixels', 'Position', [50 50 1100 1100], 'Visible', 'off');
[sx, sy, sz] = sphere(48); th = linspace(0, 2*pi, 100);
ttl = {sprintf('Problem 4: no collision constraint\n%.1f m apart', ca(1).d), ...
       sprintf('Problem 5: d \\geq %.0f m\n%.1f m apart', dmin, ca(2).d)};
cc = {bad, good}; axT = gobjects(1, 2);
dt5 = find(t >= 300, 1) - 1;           % samples per 5 min
for m = 1:2
    ax = axes(fig, 'Position', [0.015 + 0.49*(m - 1), 0.34, 0.48, 0.46], 'Color', bgc); hold(ax, 'on');
    c = mean(ca(m).q, 2);
    for j = 1:2
        P = pos{m, j}; k = pair(j);
        plot3(ax, P(1,:), P(2,:), P(3,:), '-', 'Color', [col(k,:) 0.25], 'LineWidth', 8);
        plot3(ax, P(1,:), P(2,:), P(3,:), '-', 'Color', col(k,:), 'LineWidth', 2.4);
        plot3(ax, P(1, 1:dt5:end), P(2, 1:dt5:end), P(3, 1:dt5:end), '.', 'Color', col(k,:), 'MarkerSize', 13);
        % direction of motion, just ahead of the sphere
        i0 = find(t >= ca(m).t, 1); v = P(:, min(i0 + 40, end)) - P(:, i0); v = v/norm(v);
        q0 = P(:, i0) + 1.25*rs*v;
        quiver3(ax, q0(1), q0(2), q0(3), 8*v(1), 8*v(2), 8*v(3), 0, 'Color', col(k,:), 'LineWidth', 2.5, ...
                'MaxHeadSize', 2.5);
        % spacecraft at true scale with its thrusters, inside the sphere
        r = F{m}.res{k}; xs = stateAt(r, ca(m).t); q = ca(m).q(:, j);
        h = drawSpacecraft(ax, p, 1);
        delete(findobj(h.body, '-depth', 1, 'Type', 'line'));
        T = thrustInWindow(r, ca(m).t - plumeWindow, ca(m).t + plumeWindow);
        setSpacecraftPose(h, quatToDcm(xs(1:4)), q, T, 9);
        surf(ax, q(1) + rs*sx, q(2) + rs*sy, q(3) + rs*sz, 'FaceColor', cc{m}, 'FaceAlpha', 0.16, ...
             'EdgeColor', 'none');
        plot3(ax, q(1) + rs*cos(th), q(2) + rs*sin(th), q(3) + 0*th, '-', 'Color', [cc{m} 0.8], 'LineWidth', 1.4);
        sgn = sign(ex'*(q - mean(ca(m).q, 2))); if sgn == 0, sgn = 2*j - 3; end
        if m == 1, sgn = 2*j - 3; end                  % overlapping pair: one left, one right
        ql = q + sgn*1.35*rs*ex + 0.9*rs*ey;
        text(ax, ql(1), ql(2), ql(3), sprintf('%d', k), 'Color', col(k,:), 'FontSize', 20, ...
             'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    end
    qa = ca(m).q(:, 1); qb = ca(m).q(:, 2);
    plot3(ax, [qa(1) qb(1)], [qa(2) qb(2)], [qa(3) qb(3)], '-', 'Color', [1 1 1 0.85], 'LineWidth', 1.5);
    light(ax, 'Position', [-1 0.3 0.8], 'Style', 'infinite', 'Color', [1 0.95 0.88]);
    light(ax, 'Position', [0.5 -0.6 0.6], 'Style', 'infinite', 'Color', 0.35*[0.7 0.8 1]);
    lighting(ax, 'gouraud'); material(ax, 'dull');
    axis(ax, 'equal'); axis(ax, [c(1) + [-1 1]*halfWidth, c(2) + [-1 1]*halfWidth, c(3) + [-1 1]*halfWidth/2]);
    view(ax, az, el); grid(ax, 'on'); box(ax, 'off');
    set(ax, 'XColor', dim, 'YColor', dim, 'ZColor', dim, 'GridColor', [0.5 0.55 0.7], 'GridAlpha', 0.15, ...
        'XTick', -500:10:500, 'YTick', -500:10:500, 'ZTick', -500:10:500, ...
        'XTickLabel', [], 'YTickLabel', [], 'ZTickLabel', []);
    annotation(fig, 'textbox', [0.015 + 0.49*(m - 1), 0.79, 0.48, 0.07], 'String', ttl{m}, 'Color', cc{m}, ...
        'FontSize', 18, 'FontWeight', 'bold', 'EdgeColor', 'none', 'HorizontalAlignment', 'center');
    annotation(fig, 'textbox', [0.015 + 0.49*(m - 1), 0.315, 0.48, 0.035], 'String', ...
        sprintf('closest approach at t = %.0f h %02.0f min  (grid: 10 m)', floor(ca(m).t/3600), ...
        mod(ca(m).t, 3600)/60), 'Color', dim, 'FontSize', 11, 'EdgeColor', 'none', 'HorizontalAlignment', 'center');

    % Thrust over the manoeuvre, encounter marked
    axT(m) = axes(fig, 'Position', [0.075 + 0.49*(m - 1), 0.165, 0.39, 0.12], 'Color', bgc); hold(axT(m), 'on');
    for j = 1:2
        r = F{m}.res{pair(j)}; tn = r.sol.tNode(1:end-1);
        stairs(axT(m), tn/3600, p.Tmax*sum(r.sol.U, 1), '-', 'Color', col(pair(j),:), 'LineWidth', 1.6);
    end
    xline(axT(m), ca(m).t/3600, '-', 'encounter: coasting', 'Color', cc{m}, 'LineWidth', 1.5, ...
          'LabelVerticalAlignment', 'top', 'FontSize', 10, 'LabelOrientation', 'horizontal');
    xlim(axT(m), [0 t(end)/3600]); grid(axT(m), 'on');
    set(axT(m), 'XColor', dim, 'YColor', dim, 'GridColor', [0.5 0.55 0.7], 'GridAlpha', 0.15, 'FontSize', 10);
    xlabel(axT(m), 'time (h)'); ylabel(axT(m), 'total thrust (N)');
end
linkaxes(axT, 'y');

% Text
annotation(fig, 'textbox', [0.03 0.925 0.94 0.065], 'String', 'Collision avoidance in formation flight', ...
    'Color', fg, 'FontSize', 28, 'FontWeight', 'bold', 'EdgeColor', 'none', 'HorizontalAlignment', 'center');
annotation(fig, 'textbox', [0.03 0.862 0.94 0.065], 'String', sprintf(['Collectors 1 and 3 of the LIFE ' ...
    'interferometer must cross during a 160\\circ, 4-hour slew. Spacecraft to scale, inside spheres of ' ...
    'radius d_{min}/2 = %.0f m: overlapping spheres = closer than d_{min}.'], rs), ...
    'Color', dim, 'FontSize', 13, 'EdgeColor', 'none', 'HorizontalAlignment', 'center');
annotation(fig, 'textbox', [0.03 0.07 0.94 0.05], 'String', sprintf(['Price of safety (all five spacecraft): ' ...
    '+%.1f N s total impulse (%+.1f%%)'], J(2) - J(1), 100*(J(2) - J(1))/J(1)), ...
    'Color', good, 'FontSize', 17, 'FontWeight', 'bold', 'EdgeColor', 'none', 'HorizontalAlignment', 'center');
annotation(fig, 'textbox', [0.03 0.018 0.94 0.05], 'String', ['Fuel-optimal thrust is bang-bang: the ' ...
    'thrusters fire mainly at the start and the end, and the spacecraft coast through the encounter, so ' ...
    'the avoidance is planned into those burns. Dots: every 5 min; arrows: direction of motion.'], ...
    'Color', dim, 'FontSize', 11, 'EdgeColor', 'none', 'HorizontalAlignment', 'center');

f = fullfile(projectRoot, 'results', 'problem5', 'p5_collision_3d.png');
exportgraphics(fig, f, 'Resolution', 300, 'BackgroundColor', bgc);
I = imread(f); n = max(size(I, 1:2)) + 160;           % pad to a square with a margin
S = repmat(reshape(uint8(255*bgc), 1, 1, 3), n, n);
r0 = floor((n - size(I, 1))/2); c0 = floor((n - size(I, 2))/2);
S(r0 + (1:size(I, 1)), c0 + (1:size(I, 2)), :) = I; imwrite(S, f);
fprintf('Written %s\n', f);
close(fig);
