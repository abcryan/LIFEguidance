function [c, a] = crossesKeepOut(rc, ref, p)
%CROSSESKEEPOUT Whether the great-circle slew from rc.s0 to rc.s1 passes
%   within 50 deg of the anti-Sun direction (the inner bound of the
%   field-of-regard band) at t0 = 0. a: minimum anti-Sun angle [deg].
r0 = ref.eval(0);
sas = rot1(p.obliquity)*(r0(1:3) - p.rbs); sas = sas/norm(sas);   % anti-Sun in c
a = inf;
for t = linspace(0, 1, 200)
    s = slerpVec(rc.s0, rc.s1, t);
    a = min(a, acosd(max(-1, min(1, s'*sas))));
end
c = a < 50;
end

function s = slerpVec(a, b, t)
om = acos(max(-1, min(1, a'*b)));
if om < 1e-9, s = a; return, end
s = (sin((1 - t)*om)*a + sin(t*om)*b)/sin(om);
end
