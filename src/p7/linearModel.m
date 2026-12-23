function lm = linearModel(p, ref, N, Mc)
%LINEARMODEL Exact discretization of the point-mass dynamics (101),
%   linearized about the reference (r*_*i = 0), eq. (129):
%     ydot = A(t) y + B f + c(t),
%   with A, B, c from the CasADi Jacobian of pointMassDynamics at y = 0
%   (c: the SRP acceleration at the reference). One ode89 integration of
%     Phi' = A Phi,  W' = -W A (W = Phi^-1),  K' = W B,  k' = W c
%   over [0, tf] gives, for piecewise-constant forces on N equal intervals,
%     y(t) = Phi(t) [y0 + sum_m dK_m f_m + (K(t) - K(t_n)) f_n + k(t)],
%   i.e. the terminal map yN = PhiTf y0 + G f + cTf, and the positions at
%   check times (the N nodes after t = 0 and Mc interior points per
%   interval): R = Ppos*f + Phi13*y0 + offK. Shared by all spacecraft with
%   the same mass; depends on the placement through the target pointing.
%   p: parameters of the reconfiguration (reconfiguration(...).p).
import casadi.*
tf = p.tf;
pP = pointingParams(p);
t = SX.sym('t'); y = SX.sym('y', 6); f = SX.sym('f', 3);
g = pointMassDynamics(t, y, f, chebEvalRef(ref, t), pP);
z9 = zeros(9, 1);
abc = substitute([reshape(jacobian(g, y), 36, 1); reshape(jacobian(g, f), 18, 1); g], [y; f], z9);
F = Function('abc', {t}, {abc});

tB = tic;
tNode = (0:N)*tf/N;
h = tf/N;
tInt = tNode(1:N) + (1:Mc)'/(Mc + 1)*h;  % Mc x N interior check times
tChk = sort([tNode(2:end), tInt(:)']);   % check times (t > 0)
tOut = [0, tChk];
z0 = [reshape(eye(6), [], 1); reshape(eye(6), [], 1); zeros(18, 1); zeros(6, 1)];
opts = odeset('RelTol', 1e-12, 'AbsTol', 1e-14);
sol = ode89(@(tt, zz) rhs(tt, zz, F), [0, tf], z0, opts);
Z = deval(sol, tOut);
lm.integrationTime = toc(tB);

nK = numel(tChk);
Phi = @(k) reshape(Z(1:36, k), 6, 6);
Kof = @(k) reshape(Z(73:90, k), 6, 3);
kof = @(k) Z(91:96, k);
% node indices in tOut
[~, iNode] = ismember(tNode, tOut);
dK = zeros(6, 3*N);
for m = 1:N
    dK(:, 3*m-2:3*m) = Kof(iNode(m+1)) - Kof(iNode(m));
end
lm.PhiTf = Phi(iNode(end));
lm.G = lm.PhiTf*dK;                       % 6 x 3N
lm.cTf = lm.PhiTf*kof(iNode(end));        % drift of the forcing c
lm.kTf = kof(iNode(end));

% Positions at the check times
Ppos = zeros(3*nK, 3*N);
Phi13 = zeros(3*nK, 6);
offK = zeros(3*nK, 1);
for k = 1:nK
    j = k + 1;                            % index in tOut
    n = find(tNode <= tChk(k)*(1 + 1e-12), 1, 'last');   % interval start (node n)
    if n > N, n = N; end
    P = Phi(j); P = P(1:3, :);
    rows = 3*k-2:3*k;
    M = zeros(6, 3*N);
    M(:, 1:3*(n-1)) = dK(:, 1:3*(n-1));
    M(:, 3*n-2:3*n) = Kof(j) - Kof(iNode(n));
    Ppos(rows, :) = P*M;
    Phi13(rows, :) = P;
    offK(rows) = P*kof(j);
end
lm.Ppos = Ppos; lm.Phi13 = Phi13; lm.offK = offK;
lm.N = N; lm.Mc = Mc; lm.tf = tf; lm.tNode = tNode; lm.tChk = tChk;
lm.isNode = ismember(tChk, tNode);
lm.m = p.m;
end

function dz = rhs(t, z, F)
v = full(F(t));
A = reshape(v(1:36), 6, 6); B = reshape(v(37:54), 6, 3); c = v(55:60);
Phi = reshape(z(1:36), 6, 6); W = reshape(z(37:72), 6, 6);
dz = [reshape(A*Phi, [], 1); reshape(-W*A, [], 1); reshape(W*B, [], 1); W*c];
end
