function [J, chi, m, d5i] = treeLandscape(C, u, v, rho, rhoNodes, d5q)
%TREELANDSCAPE Interpolated phase landscape inside one table cell: the
%   cost J(Delta phi_k) and the optimal offset chi(Delta phi_k) at the grid
%   phases, bilinear in (Theta, psi0) between the cell's four corner nodes
%   C(1..4) = (a,c), (b,c), (a,d), (b,d) at the cell fractions u, v, and
%   linear in log rho between the bracketing rho nodes (clamped).
%   Each corner holds J and chi as nRho x nPhi arrays and d5 = |delta_5| [m]
%   per rho (node B0 from lutB0Node).
%
%   The offset is interpolated in metres, normalised by B0: m = chi |delta_5|/B0.
%   chi itself is ill-defined where delta_5 -> 0 (Theta -> 0, rho -> 1) and
%   jumps there, while the offset in metres is smooth. The query's chi is
%   chi = m/d5q with d5q = |delta_5|/B0 of the queried reconfiguration;
%   without d5q the interpolated node value d5i is used. Below
%   d5q = 1e-3 (offset < 0.1 m) chi is irrelevant and the plain chi
%   interpolation is returned.
%
%   Extra rho rows (2026-12-19): nodes at small Theta also carry rows at
%   rhoX = 2^(+-0.25) (fields rhoX, Jx, chix, d5x), where the offset changes
%   fastest with rho. They are used when all four corners have them.
if isfield(C, 'Jx') && all(arrayfun(@(c) ~isempty(c.Jx), C))
    [rhoNodes, o] = sort([rhoNodes(:)', C(1).rhoX(:)']);
    for k = 1:4
        J0 = [C(k).J; C(k).Jx]; c0 = [C(k).chi; C(k).chix]; d0 = [C(k).d5(:)', C(k).d5x(:)'];
        C2(k) = struct('J', J0(o, :), 'chi', c0(o, :), 'd5', d0(o)); %#ok<AGROW>
    end
    C = C2;
end
lr = log2(rhoNodes);
x = min(max(log2(rho), lr(1)), lr(end));
i = find(x >= lr, 1, 'last'); i = min(i, numel(lr) - 1);
t = (x - lr(i))/(lr(i + 1) - lr(i));
w = [(1 - u)*(1 - v), u*(1 - v), (1 - u)*v, u*v];
b = lutB0Node(rhoNodes([i, i + 1]));
J = 0; chiLin = 0; m = 0; d5i = 0;
for k = 1:4
    J = J + w(k)*((1 - t)*C(k).J(i, :) + t*C(k).J(i + 1, :));
    chiLin = chiLin + w(k)*((1 - t)*C(k).chi(i, :) + t*C(k).chi(i + 1, :));
    dn = C(k).d5([i, i + 1])./b;
    m = m + w(k)*((1 - t)*C(k).chi(i, :)*dn(1) + t*C(k).chi(i + 1, :)*dn(2));
    d5i = d5i + w(k)*((1 - t)*dn(1) + t*dn(2));
end
if nargin < 6 || isempty(d5q), d5q = d5i; end
if d5q < 1e-3
    chi = chiLin;
else
    chi = min(1, max(0, m/d5q));
end
end
