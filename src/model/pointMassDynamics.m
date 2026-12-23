function yDot = pointMassDynamics(t, y, f, rbf, p)
%POINTMASSDYNAMICS Point-mass relative dynamics of Problem 7, eq. (101),
%   in the non-spinning pointing frame O*: the translational part of
%   relativeDynamics with the control force f* resolved in O* (no body
%   frame, eq. (100)). Call with p = pointingParams(p).
%   y   = [r*_*i; rdot*_*i] (6x1, SI)
%   f   = control force f*_i in O* (3x1) [N]
%   rbf = reference position in the SER frame [m]
%   Works for double and CasADi inputs.
r = y(1:3); v = y(4:6);
fr = frames(t, p);
dB  = fr.Rbf*r;                         % r_bi - r_bf, resolved in b
dvB = fr.Rbf*(v + skew(fr.wbf)*r);      % rdot^b_bi - rdot^b_bf
rbi = rbf + dB;
srp = p.beta*(rbi - p.rbs)/((rbi - p.rbs)'*(rbi - p.rbs))^1.5;
ddB = 2*p.Om*p.K*dvB - p.Om^2*(p.K*p.K)*dB ...       % (15) - (14)
      + gravityDifference(rbf - p.rbs, dB, p.mus) ...
      + gravityDifference(rbf - p.rbe, dB, p.mue) ...
      + srp + fr.Rbf*f/p.m;             % a_ctrl, eq. (100)
Rfb = fr.Rbf';
rDD = Rfb*ddB - 2*skew(fr.wbf)*(Rfb*dvB) - skew(fr.wbfDot)*r ...
      + skew(fr.wbf)*(skew(fr.wbf)*r);
yDot = [v; rDD];
end
