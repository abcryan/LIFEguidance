function sel = stage7Select()
%STAGE7SELECT The 19 additional Stage 7 reconfigurations of the final pass
%   (plan of 2026-12-21), drawn by a fixed rule from the 512 independent
%   seed-9 test points (results/lut/final3; random placement, so H1 is part
%   of the validation). Only points whose Problem 7 optimum passed
%   p7Verify are eligible.
%   1. Deliberate worst cases (4): the two largest table losses l_int at
%      Theta >= 90 deg (branch point of the switching curve), the largest
%      at Theta < 3 deg (degenerate centre line), and the point nearest to
%      the failing case T40 (Theta 40 deg, rho 2) with Theta in [30, 50]
%      deg and rho >= 1.5.
%   2. Stratified (9): one point per cell of Theta in {[0,30), [30,90),
%      [90,170]} deg x log2(rho) in {< -0.5, [-0.5, 0.5], > 0.5}, the one
%      nearest to the cell's mean in (Theta/170, log2(rho)/4).
%   3. Coverage (6): farthest-point sampling in (Theta/170, psi0 mod 180
%      / 180 (periodic), log2(rho)/4) against all cases already chosen,
%      including the first six: four among the slews that cross the
%      anti-Sun keep-out (crossesKeepOut); then twice the point nearest to
%      the midpoint of the largest remaining gap in Theta alone (19 cases).
%   Writes results/lut/stage7/selection.{mat,json} (sel, D); stage7Cases
%   appends these cases as Sxxx.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src')));
S = load(fullfile(root, 'results', 'lut', 'final3', 'tests.mat'), 'tests', 'D');
D = S.D; tests = S.tests; n = numel(D);
p = lifeParameters(); ref = propagateReference(p, p.tf);
Th = rad2deg([D.Theta]); Ps = mod(rad2deg([D.psi0]), 180); Lr = log2([D.rho]);
ok = false(1, n); li = NaN(1, n); cr = false(1, n); aMin = NaN(1, n);
for k = 1:n
    r = tests{k};
    ok(k) = isempty(r.error) && r.ver.pass;
    if ok(k), li(k) = r.loss.full; end
    rs = RandStream('mt19937ar', 'Seed', 5000 + k);
    rc = randomPlacement(D(k).Theta, D(k).psi0, D(k).B0, D(k).B1, p, ref, rs);
    [cr(k), aMin(k)] = crossesKeepOut(rc, ref, p);
end
fprintf('[select] %d eligible points, %d cross the keep-out\n', nnz(ok), nnz(cr & ok));
chosen = []; why = {};
    function take(k, w)
        chosen(end + 1) = k; why{end + 1} = w;
    end
% 1. deliberate worst cases
c = find(ok & Th >= 90); [~, o] = sort(li(c), 'descend');
take(c(o(1)), 'largest l_int, Theta >= 90'); take(c(o(2)), '2nd largest l_int, Theta >= 90');
c = find(ok & Th < 3); [~, o] = max(li(c)); take(c(o), 'largest l_int, Theta < 3');
c = find(ok & Th >= 30 & Th <= 50 & [D.rho] >= 1.5 & ~ismember(1:n, chosen));
[~, o] = min(hypot((Th(c) - 40)/170, (Lr(c) - 1)/4)); take(c(o), 'near T40');
% 2. stratified cells
tb = [0 30; 30 90; 90 171]; rb = [-inf -0.5; -0.5 0.5; 0.5 inf];
for a = 1:3
    for b = 1:3
        c = find(ok & Th >= tb(a, 1) & Th < tb(a, 2) & Lr >= rb(b, 1) & Lr <= rb(b, 2) & ~ismember(1:n, chosen));
        if isempty(c), continue, end
        m = [mean(Th(c)), mean(Lr(c))];
        [~, o] = min(hypot((Th(c) - m(1))/170, (Lr(c) - m(2))/4));
        take(c(o), sprintf('cell Theta %d-%d, rho class %d', tb(a, 1), min(tb(a, 2), 170), b));
    end
end
% 3. coverage, farthest-point sampling
E = jsonCases(root);                          % the first six cases
Pt = [Th(chosen)', Ps(chosen)', Lr(chosen)'; E];
for m = 1:4
    c = find(ok & cr & ~ismember(1:n, chosen));
    dmin = inf(size(c));
    for j = 1:size(Pt, 1)
        dps = abs(Ps(c) - Pt(j, 2)); dps = min(dps, 180 - dps);
        d = sqrt(((Th(c) - Pt(j, 1))/170).^2 + (dps/180).^2 + ((Lr(c) - Pt(j, 3))/4).^2);
        dmin = min(dmin, d);
    end
    [~, o] = max(dmin); k = c(o);
    take(k, 'keep-out crossing, farthest point');
    Pt(end + 1, :) = [Th(k), Ps(k), Lr(k)]; %#ok<AGROW>
end
for m = 1:2
    ts = sort([Pt(:, 1); 0; 170]); [~, j] = max(diff(ts)); tm = (ts(j) + ts(j + 1))/2;
    c = find(ok & ~ismember(1:n, chosen)); [~, o] = min(abs(Th(c) - tm));
    take(c(o), sprintf('largest Theta gap %.0f-%.0f deg', ts(j), ts(j + 1)));
    Pt(end + 1, :) = [Th(c(o)), Ps(c(o)), Lr(c(o))]; %#ok<AGROW>
end
sel = struct('k', num2cell(chosen), 'why', why, 'ThetaDeg', num2cell(Th(chosen)), ...
    'psi0Deg', num2cell(rad2deg([D(chosen).psi0])), 'rho', num2cell([D(chosen).rho]), ...
    'B0', num2cell([D(chosen).B0]), 'lint', num2cell(li(chosen)), 'crosses', num2cell(cr(chosen)), ...
    'minAntiSunDeg', num2cell(aMin(chosen)));
for m = 1:numel(sel)
    fprintf('  S%03d  Theta %6.1f  psi0 %6.1f  rho %5.2f  B0 %5.1f  l_int %.3f %%  crosses %d  (%s)\n', sel(m).k, ...
        sel(m).ThetaDeg, sel(m).psi0Deg, sel(m).rho, sel(m).B0, 100*sel(m).lint, sel(m).crosses, sel(m).why);
end
fprintf('[select] %d cases, %d crossing the keep-out\n', numel(sel), nnz([sel.crosses]));
out = fullfile(root, 'results', 'lut', 'stage7');
save(fullfile(out, 'selection.mat'), 'sel', 'D');
fid = fopen(fullfile(out, 'selection.json'), 'w'); fprintf(fid, '%s', jsonencode(sel, 'PrettyPrint', true)); fclose(fid);
end

function E = jsonCases(root)
E = zeros(0, 3);
for nm = {'bench', 'A', 'B', 'T15', 'T40', 'T120'}
    R = jsondecode(fileread(fullfile(root, 'results', 'lut', 'stage7', [nm{1} '.json'])));
    E(end + 1, :) = [R.ThetaDeg, mod(R.psi0Deg, 180), log2(R.rho)]; %#ok<AGROW>
end
end
