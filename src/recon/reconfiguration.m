function rc = reconfiguration(s0, s1, phi0, B0, B1, p)
%RECONFIGURATION A reconfiguration of Sec. 6.3, p_phys = (s0, s1, phi0,
%   B0, B1), eq. (120): initial and target lines of sight s0, s1 (unit
%   vectors in the inertial frame c), the phase phi0 of the initial
%   formation at t = 0, R^c_f0(0) = R^c_*(s0) Rz(phi0), and the initial and
%   target nulling baselines (shape of eq. (119)). Returns
%     p       lifeParameters with p.init / p.target of this reconfiguration
%     Theta, psi0, rho   reduced parameters, eqs. (124), (126)
%     Rsl, phiSl         slew rotation and phase, eqs. (122)-(123)
%     delta5             centre line of eq. (69) in O* [m]
%     y0 (6x5), rfp (3x5) initial translational states and target points
%     toDphi(phiTau, tau), toPhiTau(dphi, tau)   eq. (123), wrapped
%   CHOICE (deviation 2 of the plan): the pointing frame of eq. (91) only
%   needs s1 away from +-z_c; asserted |s1 x z_c| > sin 2 deg (the
%   document's 0.5 would reject ~19 % of the field of regard).
s0 = s0(:)/norm(s0); s1 = s1(:)/norm(s1);
assert(norm(cross(s1, [0; 0; 1])) > sind(2), 'LIFE:pole', 'Target line of sight within 2 deg of a celestial pole.');
p.init.sky = s0; p.init.phase0 = phi0; p.init = formationShape(p.init, B0);
p.target.sky = s1; p.target.phase0 = 0; p.target = formationShape(p.target, B1);
p = deriveFormations(p);
rc.p = p; rc.s0 = s0; rc.s1 = s1; rc.phi0 = phi0; rc.B0 = B0; rc.B1 = B1;

% Slew rotation and slew-relative phases, eqs. (122)-(124)
c = max(-1, min(1, s0'*s1));
rc.Theta = acos(c);
ax = cross(s0, s1);
if norm(ax) < 1e-12
    rc.Rsl = eye(3);
else
    a = ax/norm(ax); th = rc.Theta;
    rc.Rsl = cos(th)*eye(3) + sin(th)*skew(a) + (1 - cos(th))*(a*a');
end
Rf0 = skyBasis(s0)*rot3(phi0);          % R^c_f0(0)
M = skyBasis(s1)'*rc.Rsl*Rf0;            % = Rz(phiSl)
assert(abs(M(3,3) - 1) < 1e-9, 'LIFE:slew', 'Slew rotation does not map s0 to s1.');
rc.phiSl = atan2(M(2,1), M(1,1));
rc.t0 = slewDirection(s0, s1, rc.Theta);
xf0 = Rf0(:,1);
rc.psi0 = mod(atan2(s0'*cross(rc.t0, xf0), rc.t0'*xf0), 2*pi);
rc.rho = B1/B0;
rate = p.target.rate;
rc.toDphi = @(phiTau, tau) wrapPi(phiTau - rc.phiSl - rate*tau);
rc.toPhiTau = @(dphi, tau) wrapPi(rc.phiSl + rate*tau + dphi);

% Spacecraft: initial translational states and target points
nS = numel(p.fleet.point);
rc.y0 = zeros(6, nS); rc.rfp = zeros(3, nS);
for i = 1:nS
    pk = spacecraftParams(p, i);
    x0 = initialRelativeState(pk);
    rc.y0(:,i) = x0(8:13);
    rc.rfp(:,i) = pk.rfp;
end
rc.delta5 = centreLine(p);
end

function t0 = slewDirection(s0, s1, Theta)
% unit slew direction at s0, eq. (124); for Theta = 0 the x axis of
% R^c_*(s0) (CHOICE: psi0 measured from x_*(s0))
if Theta > 1e-9
    t0 = (s1 - cos(Theta)*s0)/sin(Theta);
else
    R = skyBasis(s0); t0 = R(:,1);
end
end

function a = wrapPi(a)
a = mod(a + pi, 2*pi) - pi;
end
