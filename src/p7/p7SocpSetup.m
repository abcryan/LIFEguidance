function prob = p7SocpSetup(lm, rc, Fmax, base)
%P7SOCPSETUP Condensed SOCP of Problem 7 at fixed (tau = tf, phiTau),
%   Sec. 6.5: variables x = [f_1; Gamma_1; ...; f_nS; Gamma_nS; chi] with
%   f_i (3N, force per interval in O* [N]) and Gamma_i (N, slack),
%     min (tf/N) sum Gamma   s.t.  G f_i - chi [delta5; 0] = y_tgt,i(phi)
%                                  - PhiTf y_i0 - cTf   (6 rows each),
%                                  |f_i,n| <= Gamma_i,n <= Fmax, 0 <= chi <= 1.
%   Velocity rows are scaled by tf. base: the reconfiguration-independent
%   part (cones, objective, bounds, G rows) from an earlier call with the
%   same linear model lm (reused across psi0 and rho at one Theta node);
%   only the chi column, the initial states and the targets change.
nS = size(rc.y0, 2);
if nargin < 4 || isempty(base)
    base = buildBase(lm, nS, Fmax);
end
prob = base;
D = [ones(3, 1); lm.tf*ones(3, 1)];
col = repmat(-D.*[rc.delta5; zeros(3, 1)], nS, 1);
prob.Aeq(:, base.iChi) = sparse(col);
% Row equilibration (unit 2-norm rows; beq is scaled alike in p7SocpSolve):
% without it coneprog stalls (exitflag -7) once collision rows are added.
prob.nq = full(sqrt(sum(prob.Aeq.^2, 2)));
prob.AeqS = prob.Aeq./prob.nq;
prob.yFree = lm.PhiTf*rc.y0 + lm.cTf;    % 6 x nS: drift without control
prob.off = lm.Phi13*rc.y0 + lm.offK;     % 3nK x nS: check-time positions without control
prob.rfp = rc.rfp; prob.rate = rc.p.target.rate; prob.delta5 = rc.delta5;
prob.D = D;
prob.Ppos = lm.Ppos;
prob.nK = numel(lm.tChk); prob.tChk = lm.tChk; prob.tf = lm.tf;
prob.y0 = rc.y0;
end

function b = buildBase(lm, nS, Fmax)
tB = tic;
N = lm.N; nb = 4*N; nv = nS*nb + 1;
D = [ones(3, 1); lm.tf*ones(3, 1)];
b.nS = nS; b.N = N; b.nv = nv; b.iChi = nv;
b.fIdx = cell(1, nS); b.gIdx = cell(1, nS);
I = []; J = []; V = [];
b.fobj = zeros(nv, 1);
b.lb = -inf(nv, 1); b.ub = inf(nv, 1);
DG = D.*lm.G;
[ri, ci, vi] = find(sparse(DG));
for i = 1:nS
    b.fIdx{i} = (i - 1)*nb + (1:3*N);
    b.gIdx{i} = (i - 1)*nb + 3*N + (1:N);
    I = [I; 6*(i - 1) + ri]; J = [J; b.fIdx{i}(ci)']; V = [V; vi]; %#ok<AGROW>
    b.fobj(b.gIdx{i}) = lm.tf/N;          % J = fobj'*x [N s]
    b.lb(b.gIdx{i}) = 0; b.ub(b.gIdx{i}) = Fmax;
end
b.lb(nv) = 0; b.ub(nv) = 1;
b.Aeq = sparse(I, J, V, 6*nS, nv);
b.G = lm.G; b.Gpinv = pinv(lm.G);        % terminal map, for the gate correction (p7Verify)
b.fobjS = b.fobj/(lm.tf/N);              % normalized objective passed to coneprog
% |f_i,n| <= Gamma_i,n as nS*N second-order cones
k = 0;
for i = 1:nS
    for n = 1:N
        k = k + 1;
        A = sparse(1:3, b.fIdx{i}(3*n-2:3*n), 1, 3, nv);
        d = sparse(b.gIdx{i}(n), 1, 1, nv, 1);
        soc = secondordercone(A, zeros(3, 1), d, 0);
        if k == 1, socs = repmat(soc, nS*N, 1); end
        socs(k) = soc;
    end
end
b.socs = socs;
% CHOICE: default tolerances (1e-6); 1e-7 and below stop with exitflag -7
% (no progress) on the benchmark. Collision-free: Schur (fastest). With the
% dense collision rows Schur stalls; prodchol converges (opts.collision).
b.opts = optimoptions('coneprog', 'Display', 'off', 'LinearSolver', 'schur', ...
    'OptimalityTolerance', 1e-6, 'ConstraintTolerance', 1e-6);
b.optsIn = optimoptions(b.opts, 'LinearSolver', 'prodchol');
b.optsFallback = optimoptions(b.opts, 'LinearSolver', 'augmented');
b.setupTime = toc(tB);
end
