function C = stage7Cases(p, ref)
%STAGE7CASES The validation reconfigurations of Stage 7: the six of the
%   first pass (benchmark and targets A, B of Sec. 5.1, B0 25 m -> B1 80 m,
%   phi0 = 0; three canonical placements (eq. (127)) of table points) and,
%   if results/lut/stage7/selection.mat exists (stage7Select, final pass
%   of 2026-12-21), the selected seed-9 test points in their random
%   placement (randomPlacement with seed 5000 + k, as finalTests), named
%   Sxxx. crosses: crossesKeepOut (slew within 50 deg of anti-Sun).
sA = [cosd(80); 0; sind(80)];
sB = [0.574; -0.579; -0.579]; sB = sB/norm(sB);
C = struct('name', {}, 'label', {}, 'rc', {}, 'crosses', {});
add('bench', 'benchmark, 160 deg slew', reconfiguration(p.init.sky, p.target.sky, 0, 25, 80, p));
add('A', 'target A, 88 deg slew', reconfiguration(p.init.sky, sA, 0, 25, 80, p));
add('B', 'target B, 48 deg slew', reconfiguration(p.init.sky, sB, 0, 25, 80, p));
add('T15', 'table point Theta 15 deg', canonicalPlacement(deg2rad(15), deg2rad(90), 50, 25, p, ref));
add('T40', 'table point Theta 40 deg', canonicalPlacement(deg2rad(40), deg2rad(30), 30, 60, p, ref));
add('T120', 'table point Theta 120 deg', canonicalPlacement(deg2rad(120), deg2rad(135), 40, 60, p, ref));
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
fs = fullfile(root, 'results', 'lut', 'stage7', 'selection.mat');
if isfile(fs)
    Sel = load(fs, 'sel', 'D');
    for m = 1:numel(Sel.sel)
        k = Sel.sel(m).k; d = Sel.D(k);
        rs = RandStream('mt19937ar', 'Seed', 5000 + k);
        add(sprintf('S%03d', k), sprintf('test point %d (%s)', k, Sel.sel(m).why), ...
            randomPlacement(d.Theta, d.psi0, d.B0, d.B1, p, ref, rs));
    end
end

    function add(name, label, rc)
        C(end + 1) = struct('name', name, 'label', label, 'rc', rc, 'crosses', crossesKeepOut(rc, ref, p));
    end
end
