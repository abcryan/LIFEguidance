function x = targetState(phiTau, p)
%TARGETSTATE Target state x_i^tgt(phiTau) in the pointing frame O*,
%   eq. (39): R*_i = Rz(phiTau), w*_*i = phidot e3, r*_*i = Rz(phiTau) r_fp,
%   rdot*_*i = phidot e3 x Rz(phiTau) r_fp. Double or CasADi phiTau.
%   Problem 6, eq. (70): with p.centreOffset (the formation-centre offset
%   chi*delta_5 in O*, double or CasADi), r*_*i = offset + Rz(phiTau) r_fp;
%   attitude, rate and velocity are unchanged (the formation spins about
%   its own, shifted centre).
Rz = rot3(phiTau);
w = [0; 0; p.target.rate];
r = Rz*p.rfp;
v = cross(w, r);
if isfield(p, 'centreOffset'), r = r + p.centreOffset; end
x = [cos(phiTau/2); 0; 0; sin(phiTau/2); w; r; v];
end
