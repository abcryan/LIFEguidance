%% Poster image: the LIFE formation braking into its target formation
%  One cinematic frame from the saved Problem 5 solution (results/problem5,
%  no re-solve), in SER-parallel axes centred on the formation: the five
%  spacecraft during the braking burn before arrival
%  (t = pst.tHero), their firing thrusters glowing (peak thrust within
%  +-pst.burnWindow), the trails of the whole reconfiguration behind
%  them, the initial (faint) and target formation with the light paths
%  collector -> combiner and the target star, the Sun glare from the Sun
%  direction (-x_b). Spacecraft drawn magnified pst.mag times (they are
%  at least 80 m apart at tHero); perspective camera pst.cam.
%  Writes results/poster/poster.png (set pst.resolution, pst.cam, pst.name before running for test renders).
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectRoot, 'src')));
if ~exist('pst', 'var') || ~isfield(pst, 'resolution')
    pst.resolution = 400;           % [dpi] on a 16 x 9 in figure: 6400 x 3600 px
end
pst.tHero      = 13900;             % [s] braking burn of all five before arrival
pst.burnWindow = 150;               % [s] thrust shown: peak within +-window
pst.mag        = 8;                 % spacecraft drawn magnified (>= 80 m apart at tHero)
if ~isfield(pst, 'cam'), pst.cam = [200 10 1.3]; end   % [azimuth, elevation (deg), zoom]
if ~isfield(pst, 'name'), pst.name = 'poster.png'; end

outDir = fullfile(projectRoot, 'results', 'poster');
if ~isfolder(outDir), mkdir(outDir); end
pNow = lifeParameters();
d5 = load(fullfile(projectRoot, 'results', 'problem5', 'solution.mat'), 'fleet');
for i = 1:numel(d5.fleet.res), d5.fleet.res{i}.p.viz = pNow.viz; end
fig = drawPoster(d5.fleet, pNow, pst);
exportgraphics(fig, fullfile(outDir, pst.name), 'Resolution', pst.resolution, 'BackgroundColor', 'k');
fprintf('Written %s\n', fullfile(outDir, pst.name));
close(fig);

function fig = drawPoster(F, p, opt)
R = F.res; nS = numel(R); pk = R{1}.p; tau = R{1}.sol.tau; tH = opt.tHero;
neon = [0.20 0.90 1.00; 1.00 0.35 0.80; 0.55 1.00 0.35; 0.70 0.60 1.00; 1.00 0.78 0.25];
fig = figure('Color', 'k', 'Units', 'inches', 'Position', [0.5 0.5 16 9], ...
             'Visible', 'off');

% Background: nebula, Sun glare (left), stars
bg = axes(fig, 'Position', [0 0 1 1]); hold(bg, 'on');
image(bg, [0 1], [0 1], background(900, 1600)); set(bg, 'YDir', 'normal');
rng(7); nStar = 2600;
xs = rand(1, nStar); ys = rand(1, nStar); mg = rand(1, nStar).^6;
tint = [0.75 0.85 1; 1 1 1; 1 0.92 0.8];
cs = tint(randi(3, 1, nStar), :);
scatter(bg, xs, ys, 0.6 + 14*mg, cs, 'filled', 'MarkerFaceAlpha', 'flat', 'AlphaData', 0.2 + 0.8*mg, ...
        'MarkerEdgeColor', 'none');
big = mg > 0.7;
scatter(bg, xs(big), ys(big), 160*mg(big), cs(big,:), 'filled', 'MarkerFaceAlpha', 0.06, ...
        'MarkerEdgeColor', 'none');
axis(bg, [0 1 0 1]); axis(bg, 'off');

% Scene in SER-parallel axes centred on the formation
ax = axes(fig, 'Position', [0 0 1 1], 'Color', 'none'); hold(ax, 'on');
P = cell(1, nS); q = zeros(3, nS);
for i = 1:nS
    r = R{i}; n = numel(r.prop.t); P{i} = zeros(3, n);
    for k = 1:n, P{i}(:,k) = r.Rbf(:,:,k)*(r.prop.x(8:10,k) + r.p.rfp); end
    q(:, i) = interp1(r.prop.t, P{i}', tH)';
end
V = [pk.viz.collectors, pk.viz.combiner];
Rf = frames(tau, pk).Rbf; XT = Rf*V; u1 = Rf(:, 3);
X0 = frames(0, pk).Rbf*initialFormationPoints(pk);

pyramid(ax, X0, [0.55 0.65 0.85], 0.30);
pyramid(ax, XT, [0.55 0.85 1.00], 0.55);
for c = 1:4                                  % starlight collector -> combiner
    glowLine(ax, [XT(:, c), XT(:, 5)], [1 0.85 0.45], [0.3 0.3], [10 5 1.8 0.8]);
end

for i = 1:nS                                 % trails of the reconfiguration
    t = R{i}.prop.t; done = t <= tH;
    keep = false(size(t)); keep(1:25:end) = true; keep(end) = true; done = done & keep;   % fewer joints: smooth glow
    a = 0.35 + 0.65*linspace(0, 1, nnz(done)).^1.2;
    glowLine(ax, [P{i}(:, done), q(:, i)], neon(i,:), [a, 1], [34 16 6 2.4]);
    glowLine(ax, P{i}(:, t > tH & keep), neon(i,:), 0.25*[1 1], [6 2.5 1 0.6]);
end

% Spacecraft (magnified) with their firing thrusters
plumeLen = 5;
for i = 1:nS
    r = R{i}; xs5 = stateAt(r, tH);
    Rq = R{i}.Rbf(:,:,find(r.prop.t <= tH, 1, 'last'))*quatToDcm(xs5(1:4));
    T = thrustInWindow(r, tH - opt.burnWindow, tH + opt.burnWindow);
    h = drawSpacecraft(ax, p, opt.mag);
    delete(findobj(h.body, '-depth', 1, 'Type', 'line'));   % no body-axis sticks
    setSpacecraftPose(h, Rq, q(:, i), T, plumeLen);
    plumeGlow(ax, h, opt.mag*Rq, q(:, i), T, p.Tmax, opt.mag*plumeLen);
    glowPoint(ax, q(:, i), neon(i,:), 0.35);
end
light(ax, 'Position', [-1 0.15 0.35], 'Style', 'infinite', 'Color', [1 0.93 0.8]);   % the Sun
light(ax, 'Position', [0.6 -0.5 -0.4], 'Style', 'infinite', 'Color', 0.18*[0.6 0.7 1]);
lighting(ax, 'gouraud'); material(ax, 'shiny');
allP = [cell2mat(P), XT, X0];
axis(ax, 'equal'); axis(ax, reshape([min(allP, [], 2) - 60, max(allP, [], 2) + 60]', 1, []));
axis(ax, 'off'); axis(ax, 'vis3d'); camproj(ax, 'perspective');
view(ax, opt.cam(1), opt.cam(2));
camtarget(ax, (0.45*q(:, 5) + 0.55*mean(q(:, 1:4), 2))');   % centre the formation
camzoom(ax, opt.cam(3));
end

function I = background(h, w)
% Deep-space background: dark gradient, faint nebula, Sun glare left
[x, y] = meshgrid(linspace(0, 1, w), linspace(0, 1, h));
I = zeros(h, w, 3);
tintB = [0.2 0.3 1]; base = [0.006 0.008 0.025];
for c = 1:3, I(:,:,c) = base(c) + 0.02*(1 - y)*tintB(c); end
rng(3); nb = zeros(h, w);
for k = 1:60
    cx = rand; cy = 0.35 + 0.45*(cx - 0.5) + 0.12*randn;
    s = 0.04 + 0.12*rand;
    nb = nb + rand*exp(-((x - cx).^2 + (y - cy).^2)/(2*s^2));
end
nb = nb/max(nb(:));
I = I + 0.55*(cat(3, 0.25*nb, 0.10*nb, 0.35*nb) + cat(3, 0.02*nb.^3, 0.10*nb.^3, 0.20*nb.^3));
sx = -0.06; sy = 0.72;
d = sqrt(((x - sx)*w/h).^2 + (y - sy).^2);
glare = 0.9*exp(-d/0.10) + 0.35*exp(-d/0.35);
streak = 0.25*exp(-abs(y - sy)/0.006).*exp(-max(x - sx, 0)/0.45);
cg = [1 0.82 0.55]; cs = [1 0.9 0.75];
for c = 1:3, I(:,:,c) = I(:,:,c) + cg(c)*glare + cs(c)*streak; end
I = min(I, 1);
end

function glowLine(ax, P, col, alpha, widths)
% Light trail: layered lines, widest faintest; alpha per point or [start
% end]. Drawn as chunks of plain lines with constant RGBA (per-vertex
% alpha renders with a stipple pattern).
if size(P, 2) < 2, return, end
n = size(P, 2);
if numel(alpha) == 2 && n ~= 2, alpha = linspace(alpha(1), alpha(2), n); end
alpha = alpha(:)';
nC = min(40, n - 1); edges = round(linspace(1, n, nC + 1));
layerA = [0.10 0.22 0.60 1];
for L = 1:numel(widths)
    cc = col + (1 - col)*(L == numel(widths))*0.55;   % whitish core
    for k = 1:nC
        ix = edges(k):edges(k + 1);
        a = mean(alpha(ix))*layerA(L);
        line(ax, P(1, ix), P(2, ix), P(3, ix), 'Color', [cc, min(a, 1)], 'LineWidth', widths(L));
    end
end
end

function glowPoint(ax, q, col, a)
sz = [5200 1500 420 90]; al = [0.04 0.10 0.30 1];
for L = 1:4
    cc = col + (1 - col)*(L == 4)*0.7;
    scatter3(ax, q(1), q(2), q(3), a*sz(L), cc, 'filled', 'MarkerFaceAlpha', a*al(L), 'MarkerEdgeColor', 'none');
end
end

function starGlyph(ax, q, a)
sz = [4000 1200 350 90]; al = [0.05 0.10 0.30 1];
for L = 1:4
    scatter3(ax, q(1), q(2), q(3), a*sz(L), [1 0.97 0.9], 'filled', 'MarkerFaceAlpha', a*al(L), 'MarkerEdgeColor', 'none');
end
end

function plumeGlow(ax, h, Rq, r, T, Tmax, plumeLen)
% Exhaust glow along each firing plume (sprites, warm to white at the nozzle)
for k = 1:numel(T)
    u = min(T(k)/Tmax, 1);
    if u < 1e-3, continue, end
    len = plumeLen*(0.3 + 0.7*u);
    p0 = r + Rq*h.exit(:, k); dk = -Rq*h.thrDir(:, k);
    for s = linspace(0, 1, 45)
        pp = p0 + s*len*dk; w = (1 - 0.7*s);
        scatter3(ax, pp(1), pp(2), pp(3), 1100*w*(0.5 + u), [1 0.45 0.10], 'filled', ...
                 'MarkerFaceAlpha', 0.025*(0.5 + u), 'MarkerEdgeColor', 'none');
        scatter3(ax, pp(1), pp(2), pp(3), 260*w*(0.5 + u), [1 0.78 0.45], 'filled', ...
                 'MarkerFaceAlpha', 0.06*(0.5 + u)*(1 - 0.7*s), 'MarkerEdgeColor', 'none');
        scatter3(ax, pp(1), pp(2), pp(3), 60*w*(0.5 + u), [1 0.97 0.9], 'filled', ...
                 'MarkerFaceAlpha', 0.20*(0.5 + u)*max(1 - 1.6*s, 0), 'MarkerEdgeColor', 'none');
    end
end
end

function pyramid(ax, X, col, a)
% Formation pyramid: base rectangle (points 1-4 in order) and edges to the apex
glowLine(ax, X(:, [1 2 3 4 1]), col, a*[1 1], [8 4 1.5 1]);
for c = 1:4, glowLine(ax, [X(:, c), X(:, 5)], col, 0.7*a*[1 1], [6 3 1.2 0.7]); end
end
