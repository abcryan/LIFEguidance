function [dphi, D] = geoPhase(rc, p, chi, n)
%GEOPHASE Kinematic predictor of the arrival phase (no optimization): the
%   extra rotation Delta phi that minimizes the summed minimum-effort
%   cost of the five spacecraft treated as free double integrators in the
%   target pointing frame O* (gravity gradient and SRP neglected). For
%   spacecraft i from (r0, v0) to the slot (r1, v1) = (Rz(phiTau) r_fp,i +
%   chi delta5, w x Rz(phiTau) r_fp,i) in T = tf, the minimum of the
%   integral of |u|^2 is
%     E_i = 12/T^3 |e|^2 - 12/T^2 e.(v1 - v0) + 4/T |v1 - v0|^2,
%   e = r1 - r0 - v0 T, and D(Delta phi) = sum_i sqrt(T E_i) [m/s], the
%   impulse of that profile up to a shape factor. phiTau =
%   rc.toPhiTau(Delta phi, tf) on n grid phases (default 720).
%   chi: centre offset fraction (default 0). Returns the minimizer and D
%   on the grid (-pi ... pi).
if nargin < 3 || isempty(chi), chi = 0; end
if nargin < 4, n = 720; end
g = -pi + (0:n - 1)*2*pi/n;
ph = rc.toPhiTau(g, p.tf);
T = p.tf; w = [0; 0; rc.p.target.rate];
r0 = rc.y0(1:3, :); v0 = rc.y0(4:6, :);
D = zeros(1, n);
for k = 1:n
    c = cos(ph(k)); s = sin(ph(k));
    rt = [c -s 0; s c 0; 0 0 1]*rc.rfp;
    r1 = rt + chi*rc.delta5; v1 = cross(repmat(w, 1, size(rt, 2)), rt);
    e = r1 - r0 - v0*T; dv = v1 - v0;
    E = 12/T^3*sum(e.^2) - 12/T^2*sum(e.*dv) + 4/T*sum(dv.^2);
    D(k) = sum(sqrt(T*max(E, 0)));
end
[~, k] = min(D);
dphi = g(k);
end
