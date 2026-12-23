function q = treeQuery(T, Theta, psi0, rho, mode, d5q)
%TREEQUERY Shared variables (Delta phi, chi) from the adaptive look-up
%   table T (studies/lut/adaptive.m) for a reduced reconfiguration
%   (Theta, psi0, rho). psi0 is used mod pi (identity J(psi0 + pi, Dphi) =
%   J(psi0, Dphi)). The leaf cell containing the point gives the
%   interpolated landscape (treeLandscape), minimized on the phase circle
%   (treeMin). mode (Stage 6, loss of dropping an input):
%     'full'      (default) the table;
%     'noRho'     ignores rho: landscape J/min J averaged over 9 rho values;
%     'noPsi'     ignores psi0: averaged over 12 psi0 values;
%     'thetaOnly' ignores rho and psi0;
%     'const'     one (Delta phi, chi) for every reconfiguration (T.const);
%     'direct'    interpolates the node optima (Delta phi on the circle,
%                 chi) instead of the landscape (doc Stage 5 comparison).
%   d5q = |delta_5|/B0 of the queried reconfiguration (rc.delta5, rc.B0).
%   The offset is interpolated in metres (chi |delta_5|/B0, see
%   treeLandscape) and converted back with d5q. Without d5q the
%   interpolated node value is used (adequate for Delta phi maps only).
%   The input-dropping modes average chi itself over their samples.
if nargin < 5 || isempty(mode), mode = 'full'; end
if nargin < 6, d5q = []; end
rs = 2.^linspace(log2(T.rho(1)), log2(T.rho(end)), 9);
ps = (0:11)*pi/12;
switch mode
    case 'full'
        [J, chi] = land(T, Theta, psi0, rho, d5q); q = treeMin(T.dphi, J, chi);
    case 'noRho'
        q = avgMin(T, Theta*ones(1, 9), psi0*ones(1, 9), rs, d5q);
    case 'noPsi'
        q = avgMin(T, Theta*ones(1, 12), ps, rho*ones(1, 12), d5q);
    case 'thetaOnly'
        [P, R] = meshgrid(ps, rs);
        q = avgMin(T, Theta*ones(1, numel(P)), P(:)', R(:)', d5q);
    case 'const'
        q = T.const;
    case 'direct'
        [C, u, v] = cell4(T, Theta, psi0);
        lr = log2(T.rho); x = min(max(log2(rho), lr(1)), lr(end));
        i = min(find(x >= lr, 1, 'last'), numel(lr) - 1); t = (x - lr(i))/(lr(i + 1) - lr(i));
        w = [(1 - u)*(1 - v), u*(1 - v), (1 - u)*v, u*v];
        b = lutB0Node(T.rho([i, i + 1]));
        z = 0; c = 0; mo = 0; di = 0;
        for m = 1:4
            dp = (1 - t)*exp(1i*C(m).dphiOpt(i)) + t*exp(1i*C(m).dphiOpt(i + 1));
            z = z + w(m)*dp/max(abs(dp), eps);
            c = c + w(m)*((1 - t)*C(m).chiOpt(i) + t*C(m).chiOpt(i + 1));
            dn = C(m).d5([i, i + 1])./b;
            mo = mo + w(m)*((1 - t)*C(m).chiOpt(i)*dn(1) + t*C(m).chiOpt(i + 1)*dn(2));
            di = di + w(m)*((1 - t)*dn(1) + t*dn(2));
        end
        if isempty(d5q), d5q = di; end
        if d5q >= 1e-3, c = mo/d5q; end
        q = struct('dphi', angle(z), 'chi', min(1, max(0, c)), 'J', NaN, 'gap12', NaN);
    otherwise
        error('treeQuery: unknown mode %s', mode);
end
end

function [J, chi, m, d5i] = land(T, Theta, psi0, rho, d5q)
[C, u, v] = cell4(T, Theta, psi0);
[J, chi, m, d5i] = treeLandscape(C, u, v, rho, T.rho, d5q);
end

function q = avgMin(T, Th, Ps, Rh, d5q)
% minimize the mean relative landscape over the samples; chi itself (not
% the offset in metres) is averaged: |delta_5| changes strongly with rho
% and psi0 while chi* does not, so a table without these inputs stores chi
Js = 0; cs = 0; n = numel(Th);
for k = 1:n
    [J, chi] = land(T, Th(k), Ps(k), Rh(k), []);
    Js = Js + J/min(J); cs = cs + chi;
end
cs = min(1, max(0, cs/n));
if isscalar(cs), cs = cs*ones(size(Js)); end
q = treeMin(T.dphi, Js/n, cs);
end

function [C, u, v] = cell4(T, Theta, psi0)
% the leaf cell of (Theta, psi0 mod pi) and its four corner nodes
th = min(max(Theta, T.thetaRange(1)), T.thetaRange(2));
ps = mod(psi0, pi);
L = T.L; tol = 1e-12;
k = find(th >= L(:,1) - tol & th <= L(:,2) + tol & ps >= L(:,3) - tol & ps <= L(:,4) + tol, 1);
a = L(k,1); b = L(k,2); c = L(k,3); d = L(k,4);
u = (th - a)/(b - a); v = (ps - c)/(d - c);
C = T.nodes([treeKey(T, a, c), treeKey(T, b, c), treeKey(T, a, d), treeKey(T, b, d)]);
end
