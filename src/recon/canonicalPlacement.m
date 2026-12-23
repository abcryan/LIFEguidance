function rc = canonicalPlacement(Theta, psi0, B0, B1, p, ref)
%CANONICALPLACEMENT Canonical physical realization of a reduced point
%   (Theta, psi0, B0, B1), eq. (127): both lines of sight at the anti-Sun
%   angle beta = min(max(67.5 deg, Theta/2), 85 deg), symmetric about the
%   ecliptic, specified in the SER frame at the epoch t0 = 0 with
%   eq. (121) and mapped to the inertial frame with R^c_b(0); phi0 follows
%   from psi0 via eq. (124). Returns reconfiguration(...).
r0 = ref.eval(0);
sas = r0(1:3) - p.rbs; sas = sas/norm(sas);   % anti-Sun direction (SER)
en = [0; 0; 1];                          % ecliptic normal z_b
ee = cross(en, sas); ee = ee/norm(ee);   % Gram-Schmidt (sas has a small z part)
en = cross(sas, ee);
sb = @(g, l) cos(g)*sas + sin(g)*(cos(l)*ee + sin(l)*en);   % eq. (121)
beta = min(max(deg2rad(67.5), Theta/2), deg2rad(85));
cl = (cos(Theta) - cos(beta)^2)/sin(beta)^2;
lamT = acos(max(-1, min(1, cl)));
ep = 0; if isfield(p, 'epoch'), ep = p.epoch; end
Rcb0 = rot1(p.obliquity)*rot3(p.Om*ep);  % R^c_b(0), eq. (90) (p.epoch: shiftEpoch)
s0 = Rcb0*sb(beta, -lamT/2);
s1 = Rcb0*sb(beta, +lamT/2);
% phi0 from psi0: x_f0 = cos(psi0) t0 + sin(psi0) (s0 x t0)
if Theta > 1e-9
    t0 = (s1 - cos(Theta)*s0)/sin(Theta);
else
    R = skyBasis(s0); t0 = R(:,1);
end
xf0 = cos(psi0)*t0 + sin(psi0)*cross(s0, t0);
R = skyBasis(s0); xs = R(:,1);
phi0 = atan2(s0'*cross(xs, xf0), xs'*xf0);
rc = reconfiguration(s0, s1, phi0, B0, B1, p);
end
