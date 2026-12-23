function rc = randomPlacement(Theta, psi0, B0, B1, p, ref, rs)
%RANDOMPLACEMENT A random physical realization of a reduced point
%   (Theta, psi0, B0, B1) for the placement check H1 (Sec. 6.4): s0
%   uniform on the field of regard (anti-Sun angle in [50, 85] deg, area
%   uniform), s1 at angle Theta from s0 along a uniform random azimuth,
%   both in the field of regard (rejection), specified in the SER frame at
%   the epoch t0 = 0 (eq. (121)) and mapped to the inertial frame with
%   R^c_b(0); phi0 from psi0 (eq. (124)). rs: RandStream. Returns
%   reconfiguration(...) with rc.s0, rc.s1 and rc.tries.
r0 = ref.eval(0);
sas = r0(1:3) - p.rbs; sas = sas/norm(sas);
en = [0; 0; 1]; ee = cross(en, sas); ee = ee/norm(ee); en = cross(sas, ee);
gMin = deg2rad(50); gMax = deg2rad(85);
Rcb0 = rot1(p.obliquity);
tries = 0;
while true
    tries = tries + 1;
    assert(tries < 1e5, 'randomPlacement: no placement for Theta %.2f deg', rad2deg(Theta));
    % s0: area-uniform in the band, with gamma0 >= Theta - gMax (else no s1)
    cLo = cos(gMax); cHi = cos(max(gMin, Theta - gMax));
    g0 = acos(cLo + rand(rs)*(cHi - cLo)); l0 = 2*pi*rand(rs);
    s0b = cos(g0)*sas + sin(g0)*(cos(l0)*ee + sin(l0)*en);
    e1 = cross(s0b, sas); if norm(e1) < 1e-9, e1 = ee; end
    e1 = e1/norm(e1); e2 = cross(s0b, e1);
    a = 2*pi*rand(rs);
    s1b = cos(Theta)*s0b + sin(Theta)*(cos(a)*e1 + sin(a)*e2);
    g1 = acos(max(-1, min(1, s1b'*sas)));
    if g1 < gMin || g1 > gMax, continue, end
    s0 = Rcb0*s0b; s1 = Rcb0*s1b;
    try
        rc = reconfiguration(s0, s1, phi0FromPsi(s0, s1, Theta, psi0), B0, B1, p);
    catch
        continue                         % pole assert: draw again
    end
    break
end
rc.s0 = s0; rc.s1 = s1; rc.tries = tries;
end

function phi0 = phi0FromPsi(s0, s1, Theta, psi0)
% eq. (124): x_f0 = cos(psi0) t0 + sin(psi0) (s0 x t0)
if Theta > 1e-9
    t0 = (s1 - cos(Theta)*s0)/sin(Theta);
else
    R = skyBasis(s0); t0 = R(:,1);
end
xf0 = cos(psi0)*t0 + sin(psi0)*cross(s0, t0);
R = skyBasis(s0); xs = R(:,1);
phi0 = atan2(s0'*cross(xs, xf0), xs'*xf0);
end
