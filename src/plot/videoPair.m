function videoPair(F, P4, p, pair, file, opts)
%VIDEOPAIR Problem 5 animation of one collision-constrained pair of
%   collectors (e.g. [1 3]) in the target formation frame O^f, in the
%   style of the Problem 1 formation video (videoFormation), from the saved
%   solutions (no re-solve). F: Problem 5 fleet (results/problem5), P4:
%   Problem 4 fleet (results/problem4), both with .res{i}.
%   left    overview in O^f at true scale: target formation (pyramid
%           clipped by the axes), initial formation at t = 0 (grey), the
%           two target points, the Problem 5 paths and spacecraft (true
%           size, plumes, z^i), translucent spheres of radius dmin/2 (they
%           touch at d = dmin), and the Problem 4 paths of the same pair
%           (dashed) with moving ghost markers, joined in red while closer
%           than dmin.
%   right   close-up from above following the midpoint of the pair (wider
%           once they separate),
%           separation d(t) of both problems with dmin, the 2 x 20
%           thrusters (peak since the last frame) and the anti-Sun angle.
%   The distances are frame-invariant; each problem is shown in its own
%   target formation frame (their arrival phases differ), where both
%   arrive at the same target points. Playback: opts.slow = [t0 t1] is
%   played opts.slowFactor times slower (the close approach).
arguments
    F struct
    P4 struct
    p struct
    pair (1,2) double
    file (1,:) char
    opts.fps (1,1) double = 29
    opts.duration (1,1) double = 40      % [s] of video
    opts.height (1,1) double = 1080
    opts.quality (1,1) double = 100
    opts.slow (1,2) double = [1000 7000] % [s] of manoeuvre time
    opts.slowFactor (1,1) double = 3
    opts.halfWidth (1,1) double = 32     % close-up half-width [m]
    opts.preview (1,:) double = []       % times [s]: PNG frames <file>_t<t>.png, no video
end
s = plotStyle(); cd = p.collision; rs = cd.dmin/2;
plumeLen = 5; activeD = cd.dmin + cd.margin + 0.1;
R5 = F.res(pair); R4 = P4.res(pair); tau = R5{1}.sol.tau;

% Paths in O^f (r^f_fi = r^f_pi + r_fp), both problems, on the first one's grid
pos5 = cell(1, 2); pos4 = cell(1, 2);
t5 = R5{1}.prop.t; t4 = R4{1}.prop.t;
for j = 1:2
    pos5{j} = interp1(R5{j}.prop.t, (R5{j}.prop.x(8:10,:) + R5{j}.p.rfp)', t5)';
    pos4{j} = interp1(R4{j}.prop.t, (R4{j}.prop.x(8:10,:) + R4{j}.p.rfp)', t4)';
end
d5 = vecnorm(pos5{1} - pos5{2}); d4 = vecnorm(pos4{1} - pos4{2});
at = @(P, tq, t) interp1(tq, P', min(t, tq(end)))';

% Frame times: uniform in a warped time, opts.slowFactor more frames in opts.slow
tg = linspace(0, tau, 20001);
wgt = 1 + (opts.slowFactor - 1)*(tg >= opts.slow(1) & tg <= opts.slow(2));
cw = cumtrapz(tg, wgt);
nF = round(opts.duration*opts.fps) + 1;
tFr = interp1(cw, tg, linspace(0, cw(end), nF));
speedBase = cw(end)/opts.duration;      % manoeuvre s per video s outside the slow window
if ~isempty(opts.preview), tFr = opts.preview; nF = numel(tFr); end

fig = newFigure('videoPair', [50 50 1280 720]); fig.Resize = 'off';
annotation(fig, 'textbox', [0.01 0.935 0.98 0.06], 'String', sprintf(['Problem 5: collectors %d and %d ' ...
    'avoid each other (d_{min} = %.0f m) in the target formation frame O^f, J_5^* = %.2f N s'], ...
    pair, cd.dmin, F.info.J), 'EdgeColor', 'none', 'FontSize', 15, 'FontWeight', 'bold');
hTime = annotation(fig, 'textbox', [0.01 0.885 0.60 0.05], 'EdgeColor', 'none', ...
    'FontSize', 12, 'FontName', 'FixedWidth');
c = s.sc(pair, :); red = [0.85 0.05 0.05];
[xs, ys, zs] = sphere(24); th = linspace(0, 2*pi, 73);
pk = R5{1}.p;

% Overview in O^f at true scale
ax = axes(fig, 'Position', [0.025 0.10 0.47 0.76]); hold(ax, 'on');
hf = drawFormation(ax, [pk.viz.collectors, pk.viz.combiner]);
h0 = drawFormation(ax, initialFormationPoints(pk), [0.55 0.55 0.55]);
for j = 1:2
    plot3(ax, pos4{j}(1,:), pos4{j}(2,:), pos4{j}(3,:), '--', 'Color', 0.55 + 0.45*c(j,:), 'LineWidth', 1.2);
    plot3(ax, pos5{j}(1,:), pos5{j}(2,:), pos5{j}(3,:), ':', 'Color', 0.4 + 0.6*c(j,:));
    rp = R5{j}.p.rfp;
    plot3(ax, rp(1), rp(2), rp(3), 'p', 'MarkerSize', 14, 'MarkerFaceColor', 'w', 'Color', c(j,:), 'LineWidth', 1.5);
end
ov = sceneObjects(ax, p, c, pair, xs, ys, zs, [0 -2.5*rs 0]);
lim = zoomLimits([pos5{:}, pos4{:}], 25, 0.15);
axis(ax, 'equal'); axis(ax, lim); grid(ax, 'on'); view(ax, 25, 58);
camlight(ax, 'headlight'); lighting(ax, 'gouraud'); set(ax, 'FontSize', 8);
xlabel(ax, 'x_f (m)'); ylabel(ax, 'y_f (m)'); zlabel(ax, 'z_f (m)');
title(ax, sprintf(['true scale (spacecraft, plumes %g m at T_{max}, spheres of radius d_{min}/2 = %.0f m); ' ...
    'stars: target points'], plumeLen, rs), 'FontSize', 9, 'FontWeight', 'normal');
lh = [hf.dots, h0.dots, ov.trail, ov.g4(1)];
ln = {'target formation', 'initial formation (t = 0)', sprintf('collector %d (Problem 5)', pair(1)), ...
      sprintf('collector %d (Problem 5)', pair(2)), 'Problem 4 (dashed paths and circles)'};
legend(ax, lh, ln, 'Location', 'southoutside', 'NumColumns', 3, 'FontSize', 8, 'AutoUpdate', 'off');

% Close-up following the pair
axC = axes(fig, 'Position', [0.53 0.47 0.45 0.40]); hold(axC, 'on');
for j = 1:2
    plot3(axC, pos5{j}(1,:), pos5{j}(2,:), pos5{j}(3,:), ':', 'Color', 0.4 + 0.6*c(j,:));
end
cl = sceneObjects(axC, p, c, pair, xs, ys, zs, NaN);
axis(axC, 'equal'); grid(axC, 'on'); view(axC, 0, 90);   % normal to the collector plane
hw = opts.halfWidth; axis(axC, [-hw hw -hw hw -hw/2 hw/2]);
camlight(axC, 'headlight'); lighting(axC, 'gouraud'); set(axC, 'FontSize', 7);
xlabel(axC, 'x_f (m)'); ylabel(axC, 'y_f (m)'); zlabel(axC, 'z_f (m)');
title(axC, 'close-up from above (along z_f), following the pair; dashed circles: Problem 4', 'FontSize', 9, 'FontWeight', 'normal');

% Separation
axD = axes(fig, 'Position', [0.57 0.295 0.40 0.12]); hold(axD, 'on'); grid(axD, 'on');
patch(axD, opts.slow([1 2 2 1]), [0 0 100 100], [0.93 0.93 0.97], 'EdgeColor', 'none');
plot(axD, t4, d4, '--', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.4);
plot(axD, t5, d5, 'k-', 'LineWidth', 1.8);
yline(axD, cd.dmin, 'r-', 'LineWidth', 1.3);
curD = xline(axD, 0, 'Color', [0.2 0.2 0.8], 'LineWidth', 1.3);
xlim(axD, [0 tau]); ylim(axD, [0 min(100, 1.05*max([d4, d5]))]); set(axD, 'FontSize', 7);
ylabel(axD, sprintf('d_{%d%d} (m)', pair)); set(axD, 'XTickLabel', []);
legend(axD, {'slow motion', sprintf('Problem 4: min %.1f m', min(d4)), ...
    sprintf('Problem 5: min %.1f m', min(d5)), sprintf('d_{min} = %.0f m', cd.dmin)}, ...
    'Location', 'east', 'FontSize', 7, 'AutoUpdate', 'off');

% Thrusters, 2 x 20
uMax = max(cellfun(@(r) max(r.sol.U(:)), R5));
axT = axes(fig, 'Position', [0.57 0.175 0.355 0.075]);
img = imagesc(axT, 1:p.nThr, 1:2, zeros(2, p.nThr)); hold(axT, 'on');
colormap(axT, flipud(hot)); clim(axT, [0 uMax]);
xline(axT, 5.5:5:15.5, '-', 'Color', [0.5 0.5 0.5]);
set(axT, 'YTick', 1:2, 'XTick', 3:5:18, 'XTickLabel', compose('pod %d', 1:4), 'FontSize', 7, ...
    'TickLength', [0 0]);
for j = 1:2, axT.YTickLabel{j} = sprintf('\\color[rgb]{%g,%g,%g}%d', c(j,:), pair(j)); end
cb = colorbar(axT); cb.Label.String = 'T/T_{max}'; cb.FontSize = 7;
title(axT, 'thrusters (peak since the last frame)', 'FontSize', 8, 'FontWeight', 'normal');

% Anti-Sun angle of z^i
lo = 180 - rad2deg(p.sun.thetaMax); hi = 180 - rad2deg(p.sun.thetaMin);
axA = axes(fig, 'Position', [0.57 0.05 0.40 0.08]); hold(axA, 'on'); grid(axA, 'on');
patch(axA, [0 tau tau 0], [lo lo hi hi], s.band, 'EdgeColor', 'none');
for j = 1:2, plot(axA, R5{j}.sun.t, R5{j}.sun.antiDeg, '-', 'Color', c(j,:), 'LineWidth', 1.2); end
curA = xline(axA, 0, 'Color', [0.2 0.2 0.8], 'LineWidth', 1.3);
xlim(axA, [0 tau]); ylim(axA, [lo - 5, hi + 5]); set(axA, 'FontSize', 7);
ylabel(axA, 'anti-Sun (deg)'); xlabel(axA, 'Time t (s)');

if isempty(opts.preview)
    vw = VideoWriter(file, 'MPEG-4'); vw.FrameRate = opts.fps; vw.Quality = opts.quality;
    open(vw); cleanup = onCleanup(@() close(vw));
end
warnState = warning('off', 'MATLAB:hg:DiceyTransformMatrix');
restore = onCleanup(@() warning(warnState));
for f = 1:nF
    t = tFr(f); tPrev = tFr(max(f - 1, 1));
    q = cell(1, 2); g = cell(1, 2); T = zeros(2, p.nThr);
    for j = 1:2
        r = R5{j}; ti = min(t, r.prop.t(end));
        xs5 = stateAt(r, ti);
        T(j,:) = thrustInWindow(r, min(tPrev, ti), ti)';
        q{j} = xs5(8:10) + r.p.rfp; Rq = quatToDcm(xs5(1:4));
        g{j} = at(pos4{j}, t4, t);
        upto = t5 <= t;
        for o = [ov, cl]
            setSpacecraftPose(o.sc{j}, Rq, q{j}, T(j,:)', plumeLen);
            set(o.sph(j), 'XData', q{j}(1) + rs*xs, 'YData', q{j}(2) + rs*ys, 'ZData', q{j}(3) + rs*zs);
            set(o.trail(j), 'XData', [pos5{j}(1,upto) q{j}(1)], 'YData', [pos5{j}(2,upto) q{j}(2)], ...
                'ZData', [pos5{j}(3,upto) q{j}(3)]);
            z = Rq(:, 3)*1.6*rs;
            set(o.zl(j), 'XData', q{j}(1) + [0 z(1)], 'YData', q{j}(2) + [0 z(2)], 'ZData', q{j}(3) + [0 z(3)]);
        end
        for o = [ov, cl]                % circle of radius dmin/2 in the collector plane
            set(o.g4(j), 'XData', g{j}(1) + rs*cos(th), 'YData', g{j}(2) + rs*sin(th), ...
                'ZData', g{j}(3) + 0*th);
        end
        ov.lbl(j).Position = q{j}' + [0 0 1.8*rs];
        cl.lbl(j).Position = q{j}' + [0 0 1.5*rs];
    end
    % Problem 5 link: red at the bound, grey otherwise (within 40 m)
    dd = norm(q{1} - q{2}); mid = (q{1} + q{2})/2;
    for o = [ov, cl]
        if dd < 40
            col = [0.4 0.4 0.4]; str = sprintf('%.1f m', dd);
            if dd < activeD, col = red; str = sprintf('%.1f m (at bound)', dd); end
            set(o.link, 'XData', [q{1}(1) q{2}(1)], 'YData', [q{1}(2) q{2}(2)], ...
                'ZData', [q{1}(3) q{2}(3)], 'Color', col);
            set(o.linkTxt, 'Position', mid' + [0 0 2.6*rs], 'String', str, 'Color', col, 'EdgeColor', col);
        else
            set(o.link, 'XData', nan, 'YData', nan, 'ZData', nan); set(o.linkTxt, 'String', '');
        end
    end
    hwt = max(hw, 0.5*dd + 1.6*rs);     % close-up widens once the pair separates
    % Problem 4 ghosts: red link while closer than dmin
    d4t = norm(g{1} - g{2});
    for o = [ov, cl]
        if d4t < cd.dmin
            set(o.g4link, 'XData', [g{1}(1) g{2}(1)], 'YData', [g{1}(2) g{2}(2)], 'ZData', [g{1}(3) g{2}(3)]);
            tp = (g{1}' + g{2}')/2 + o.txtOff;
            if isnan(o.txtOff), tp = [mid(1), mid(2) - 0.85*hwt, mid(3)]; end   % close-up: bottom
            set(o.g4txt, 'Position', tp, ...
                'String', sprintf('Problem 4: %.1f m < d_{min}', d4t));
            set(o.g4, 'Color', red);
        else
            set(o.g4link, 'XData', nan, 'YData', nan, 'ZData', nan); set(o.g4txt, 'String', '');
            for j = 1:2, o.g4(j).Color = 0.3*c(j,:); end
        end
    end
    axis(axC, [mid(1) + [-hwt hwt], mid(2) + [-hwt hwt], mid(3) + [-hwt/2 hwt/2]]);
    img.CData = T/p.Tmax;
    curD.Value = t; curA.Value = t;
    slow = t >= opts.slow(1) && t <= opts.slow(2);
    sp = speedBase/(1 + (opts.slowFactor - 1)*slow);
    tr = round(t, 1);
    hTime.String = sprintf('t = %7.1f s (%02d:%02d:%04.1f)   playback x%.0f%s', t, floor(tr/3600), ...
        floor(mod(tr, 3600)/60), mod(tr, 60), sp, repmat(' (slow motion)', 1, double(slow)));
    if isempty(opts.preview)
        writeVideo(vw, grabFrame(fig, opts.height));
    else
        [fd, fn] = fileparts(file);
        imwrite(grabFrame(fig, opts.height), fullfile(fd, sprintf('%s_t%05.0f.png', fn, t)));
    end
end
end

function o = sceneObjects(ax, p, c, pair, xs, ys, zs, txtOff)
% Moving objects of one view: spacecraft (true size), spheres, trails,
% z^i lines, labels, the pair link, Problem 4 ghost rings and their label
% (offset txtOff from their midpoint)
for j = 1:2
    o.trail(j) = plot3(ax, nan, nan, nan, '-', 'Color', c(j,:), 'LineWidth', 2);
    o.sph(j) = surf(ax, xs, ys, zs, 'FaceColor', c(j,:), 'FaceAlpha', 0.18, 'EdgeColor', 'none');
    o.sc{j} = drawSpacecraft(ax, p, 1);
    o.zl(j) = plot3(ax, nan, nan, nan, '-', 'Color', 0.6*c(j,:), 'LineWidth', 2);
    o.lbl(j) = text(ax, 0, 0, 0, sprintf('%d', pair(j)), 'Color', c(j,:), 'FontWeight', 'bold', ...
                    'FontSize', 11, 'HorizontalAlignment', 'center', 'Clipping', 'on');
end
o.link = plot3(ax, nan, nan, nan, '-', 'LineWidth', 2.5);
o.linkTxt = text(ax, 0, 0, 0, '', 'FontWeight', 'bold', 'FontSize', 9, 'BackgroundColor', 'w', ...
                 'Margin', 1, 'HorizontalAlignment', 'center', 'Clipping', 'on');
for j = 1:2
    o.g4(j) = plot3(ax, nan, nan, nan, '--', 'LineWidth', 1.6, 'Color', 0.3*c(j,:));
end
o.g4link = plot3(ax, nan, nan, nan, '-', 'Color', [0.85 0.05 0.05], 'LineWidth', 1.5, 'LineStyle', '--');
o.g4txt = text(ax, 0, 0, 0, '', 'Color', [0.85 0.05 0.05], 'FontSize', 8, 'FontWeight', 'bold', ...
               'HorizontalAlignment', 'center', 'Clipping', 'on');
o.txtOff = txtOff;
end
