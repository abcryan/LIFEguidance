function o = p7Optimum(rc, ref, st, p, lm)
%P7OPTIMUM Problem 7 optimum of one reconfiguration at tau = tf (Sec. 6.5):
%   linear model (unless lm is given), the cost-vs-phase landscape on the
%   grid phases st.grid.dphi (p7SweepSkip, collision SCP under the skip
%   rule), golden refinement of the best grid phase (p7Golden) and the
%   verification of the optimum (p7Verify: sampled separations, exact
%   minima of all pairs, arrival gates).
%   st: N, Mc, Fmax, opt, grid.dphi, maxEval (0: no refinement, the best
%   grid phase is the optimum, as at the table nodes). Returns the optimum (J,
%   phiTau, dphi, chi, solution s with positions R), the landscape (J and
%   chi per grid phase, collision-free values), its local minima (dphi, J,
%   sorted by cost) and the verification summary.
if nargin < 5 || isempty(lm), lm = linearModel(rc.p, ref, st.N, st.Mc); end
t0 = tic;
base = [];
if isfield(lm, 'base'), base = lm.base; end   % cached SOCP base (p7LinearCached)
prob = p7SocpSetup(lm, rc, st.Fmax, base);
phis = rc.toPhiTau(st.grid.dphi, p.tf);
sw = p7SweepSkip(prob, phis, st.opt);
if st.maxEval > 0
    g = p7Golden(prob, sw, st.opt, false, st.maxEval);
else                                      % node: best grid phase only
    g = struct('J', sw.J(sw.kBest), 'phi', phis(sw.kBest), 'chi', sw.chi(sw.kBest), 's', sw.best);
end
o.J = g.J; o.phiTau = g.phi; o.dphi = rc.toDphi(g.phi, p.tf); o.chi = g.chi; o.s = g.s;
o.land = struct('dphi', st.grid.dphi, 'J', sw.J, 'chi', sw.chi, 'Jfree', sw.Jfree, ...
    'chiFree', sw.chiFree, 'cross', sw.cross, 'skipped', sw.skipped);
o.minima = landscapeMinima(st.grid.dphi, sw.J);
o.ver = p7Verify(prob, rc, g.s, p, st.opt.dmin, st.opt.margin);
o.prob = prob;
o.time = toc(t0);
end

function m = landscapeMinima(x, J)
% local minima of a periodic grid landscape, sorted by cost
n = numel(J);
isMin = false(1, n);
for k = 1:n
    isMin(k) = J(k) <= J(mod(k - 2, n) + 1) && J(k) <= J(mod(k, n) + 1) && isfinite(J(k));
end
k = find(isMin);
[~, a] = sort(J(k));
m = struct('dphi', x(k(a)), 'J', J(k(a)));
end
