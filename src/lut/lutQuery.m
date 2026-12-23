function q = lutQuery(T, which, Theta, psi0, rho)
%LUTQUERY Shared variables from a look-up table (Sec. 6.3): interpolates
%   the cost-vs-phase landscape J(Theta, psi0, log rho, Delta phi)
%   multilinearly (periodic in psi0 and Delta phi, clamped in Theta and
%   rho) at the grid phases, refines the minimum with a parabola through
%   the three grid phases around it (piecewise-linear interpolation would
%   always place it on a grid phase), and reads chi there (in [0, 1]).
%   which: 'col' (collision table) or 'free' (collision-free table).
%   Returns dphi, chi and the interpolated J.
F = T.(which);
th = min(max(Theta, T.Theta(1)), T.Theta(end));
lr = min(max(log(rho), T.logRho(1)), T.logRho(end));
ps = mod(psi0, 2*pi);
dg = T.dphi; n = numel(dg); h = 2*pi/n; o = ones(1, n);
Jg = F.J(th*o, ps*o, lr*o, dg);
[~, k] = min(Jg);
Jm = Jg(mod(k - 2, n) + 1); J0 = Jg(k); Jp = Jg(mod(k, n) + 1);
den = Jm - 2*J0 + Jp;
x = 0; if den > 0, x = max(-1, min(1, 0.5*(Jm - Jp)/den)); end
q.dphi = mod(dg(k) + x*h + pi, 2*pi) - pi;
q.J = J0 - 0.25*(Jm - Jp)*x;
q.chi = min(1, max(0, F.chi(th, ps, lr, q.dphi)));
end
