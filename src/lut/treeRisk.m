function r = treeRisk(T, Theta, psi0, rho, d5q, thr)
%TREERISK Query-time self-diagnosis of the adaptive look-up table T: is
%   the table answer at (Theta, psi0, rho) at risk of a large loss? The
%   table interpolates landscapes inside a cell; it can be wrong where the
%   optimum switches between two minima inside the cell (near the
%   switching curve and its branch point) or where chi is ill-defined
%   (Theta -> 0). Indicators, all from the stored table (no solves):
%     gap12       relative cost gap between the best and second-best
%                 minimum of the interpolated landscape (Inf if unique);
%     phaseSpread largest difference between the optimal phases of the
%                 cell's four corners at this rho [deg];
%     chiSpread   largest difference between their optimal chi;
%   flag = gap12 < thr.gap | phaseSpread > thr.phase | chiSpread > thr.chi
%          | Theta < thr.theta.
%   Default thresholds (gap 0.02, phase 30 deg, chi 0.05, Theta 3 deg)
%   were chosen on the seed-9 test set (they flag all six points above
%   eps/2 there) and are checked on the independent seed-8 set
%   (studies/lut/riskRule.m). A flagged query falls back to solving
%   Problem 7 (p7Optimum) instead of using the table.
%   d5q = |delta_5|/B0 of the queried reconfiguration (as treeQuery).
if nargin < 6 || isempty(thr), thr = struct('gap', 0.02, 'phase', 30, 'chi', 0.05, 'theta', 3); end
q = treeQuery(T, Theta, psi0, rho, 'full', d5q);
r.gap12 = q.gap12;
[C, u, v] = leafCell(T, Theta, psi0); %#ok<ASGLU>
uv = [0 0; 1 0; 0 1; 1 1]; ph = zeros(1, 4); cc = ph;
for m = 1:4
    [J, chi] = treeLandscape(C, uv(m, 1), uv(m, 2), rho, T.rho, d5q);
    qm = treeMin(T.dphi, J, chi); ph(m) = qm.dphi; cc(m) = qm.chi;
end
dd = abs(angle(exp(1i*(ph - ph.'))));
r.phaseSpread = rad2deg(max(dd(:)));
r.chiSpread = max(cc) - min(cc);
r.flag = r.gap12 < thr.gap || r.phaseSpread > thr.phase || r.chiSpread > thr.chi || rad2deg(Theta) < thr.theta;
r.thr = thr;
end

function [C, u, v] = leafCell(T, Theta, psi0)
% the leaf cell of (Theta, psi0 mod pi) and its four corner nodes (as treeQuery)
th = min(max(Theta, T.thetaRange(1)), T.thetaRange(2));
ps = mod(psi0, pi);
L = T.L; tol = 1e-12;
k = find(th >= L(:,1) - tol & th <= L(:,2) + tol & ps >= L(:,3) - tol & ps <= L(:,4) + tol, 1);
a = L(k,1); b = L(k,2); c = L(k,3); d = L(k,4);
u = (th - a)/(b - a); v = (ps - c)/(d - c);
C = T.nodes([treeKey(T, a, c), treeKey(T, b, c), treeKey(T, a, d), treeKey(T, b, d)]);
end
