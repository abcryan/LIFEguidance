function s = p7SocpSolve(prob, phiTau, chiFix, Ain, bin)
%P7SOCPSOLVE One solve of the condensed Problem 7 SOCP (p7SocpSetup) at the
%   arrival phase phiTau [rad], with chi free in [0, 1] (chiFix = NaN or
%   omitted) or fixed, and optional linear inequalities Ain*x <= bin (the
%   affine collision rows of the SCP). Returns the fleet impulse J [N s],
%   J_i, chi, forces F{i} (3 x N), check-time positions R (3nK x nS), the
%   exit flag and the wall time.
if nargin < 3 || isempty(chiFix), chiFix = NaN; end
if nargin < 4, Ain = []; bin = []; end
nS = prob.nS;
Rz = rot3(phiTau); w = [0; 0; prob.rate];
beq = zeros(6*nS, 1);
for i = 1:nS
    rt = Rz*prob.rfp(:,i);
    beq(6*i-5:6*i) = prob.D.*([rt; cross(w, rt)] - prob.yFree(:,i));
end
lb = prob.lb; ub = prob.ub;
if ~isnan(chiFix), lb(prob.iChi) = chiFix; ub(prob.iChi) = chiFix; end
opts = prob.opts;
if ~isempty(Ain)
    ni = full(sqrt(sum(Ain.^2, 2)));
    Ain = Ain./ni; bin = bin./ni;
    opts = prob.optsIn;
end
tS = tic;
[x, ~, flag, out] = coneprog(prob.fobjS, prob.socs, Ain, bin, prob.AeqS, beq./prob.nq, lb, ub, opts);
s.fallback = false;
if flag <= 0 && ~isempty(Ain)
    % prodchol stalls now and then (exitflag -7) on the dense collision
    % rows; the augmented-system solver is ~4x slower but has not failed.
    [x, ~, flag, out] = coneprog(prob.fobjS, prob.socs, Ain, bin, prob.AeqS, beq./prob.nq, lb, ub, prob.optsFallback);
    s.fallback = true;
end
s.time = toc(tS);
s.flag = flag; s.iter = out.iterations; s.phiTau = phiTau;
% Largest primal residual in the equilibrated rows, cones and bounds.
s.resid = NaN;
if ~isempty(x)
    rEq = max(abs(prob.AeqS*x - beq./prob.nq));
    rIn = 0; if ~isempty(Ain), rIn = max([0; Ain*x - bin]); end
    rB = max([0; lb - x; x - ub]);
    rC = 0;
    for i = 1:nS
        fi = reshape(x(prob.fIdx{i}), 3, []);
        rC = max(rC, max(vecnorm(fi) - x(prob.gIdx{i})'));
    end
    s.resid = max([rEq, rIn, rB, rC]);
end
if flag <= 0 || isempty(x)
    s.J = Inf; s.Ji = inf(1, nS); s.chi = NaN; s.F = {}; s.R = []; s.x = x;
    return
end
s.J = prob.fobj'*x; s.x = x; s.chi = x(prob.iChi);
s.Ji = zeros(1, nS); s.F = cell(1, nS);
s.R = zeros(3*prob.nK, nS);
for i = 1:nS
    s.Ji(i) = prob.fobj(prob.gIdx{i})'*x(prob.gIdx{i});
    fi = x(prob.fIdx{i});
    s.F{i} = reshape(fi, 3, []);
    s.R(:,i) = prob.Ppos*fi + prob.off(:,i);
end
end
