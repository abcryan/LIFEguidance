function rf = p7Refine(prob, sw, opt, maxEval)
%P7REFINE Refines the best grid phase of a sweep (p7Sweep) with fminbnd
%   within +-1 grid step. Every evaluation is the collision-free SOCP,
%   followed by the collision SCP if a pair crosses: the first SCP with
%   the best passing-side pattern of the best grid phase (all patterns if
%   it had none), later ones warm-started from the last SCP solution (one
%   start). Returns phi, J, chi, the solution at phi, the number of
%   evaluations and the time.
if nargin < 4, maxEval = 12; end
[~, k] = min(sw.J);
dp = 2*pi/numel(sw.phis);               % grid step (the grid is wrapped, not monotonic)
optR = opt;
if sw.active(k)
    st = sw.starts{k}; [~, a] = min([st.J]);
    optR.patterns = st(a).pattern;
end
Rwarm = [];
tR = tic;
o = optimset('TolX', 1e-4, 'MaxFunEvals', maxEval, 'Display', 'off');
[phiR, Jmin, ~, out] = fminbnd(@costAt, sw.phis(k) - dp, sw.phis(k) + dp, o);
sR = solveAt(phiR);
rf.time = toc(tR); rf.nEval = out.funcCount + 1;
rf.phi = phiR; rf.J = sR.J; rf.chi = sR.chi; rf.s = sR;
rf.Jgrid = sw.J(k); rf.phiGrid = sw.phis(k); rf.Jmin = Jmin;

    function Jx = costAt(x)
        sx = solveAt(x);
        Jx = sx.J;
    end

    function sx = solveAt(x)
        sx = p7SocpSolve(prob, x, opt.chiFix);
        if ~opt.collision || sx.flag <= 0, return, end
        o1 = optR;
        if ~isempty(Rwarm), o1.R0 = Rwarm; end
        sc = p7Scp(prob, x, sx, o1);
        if sc.nc == 0, return, end
        if isempty(sc.best)
            sx.J = Inf; sx.chi = NaN;
        else
            sx = sc.best; Rwarm = sx.R;
        end
    end
end
