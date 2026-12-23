function q = treeMin(dphi, J, chi)
%TREEMIN Minimum of a periodic grid landscape J(dphi_k) (Sec. 6.3, Stage 5:
%   interpolate the landscape, not the optimum): the best grid phase,
%   refined by a parabola through it and its two neighbours, and chi at
%   that phase (periodic linear interpolation, clipped to [0, 1]). Also
%   the second-best local minimum (gap12 = J2/J1 - 1, Inf if unique).
n = numel(J); h = 2*pi/n;
[J0, k] = min(J);
Jm = J(mod(k - 2, n) + 1); Jp = J(mod(k, n) + 1);
den = Jm - 2*J0 + Jp; x = 0;
if den > 0, x = max(-1, min(1, 0.5*(Jm - Jp)/den)); end
q.dphi = mod(dphi(k) + x*h + pi, 2*pi) - pi;
q.J = J0 - 0.25*(Jm - Jp)*x;
s = mod(q.dphi - dphi(1), 2*pi)/h;        % position on the periodic grid
i0 = floor(s); f = s - i0;
q.chi = min(1, max(0, (1 - f)*chi(mod(i0, n) + 1) + f*chi(mod(i0 + 1, n) + 1)));
isMin = J <= circshift(J, 1) & J <= circshift(J, -1);
Jl = sort(J(isMin));
q.gap12 = Inf; if numel(Jl) > 1, q.gap12 = Jl(2)/Jl(1) - 1; end
end
