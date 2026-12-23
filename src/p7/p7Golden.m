function g = p7Golden(prob, sw, opt, useFree, maxEval)
%P7GOLDEN Golden-section refinement of the best grid phase of a landscape
%   (p7SweepSkip) within +-1 grid step, at most maxEval evaluations (8).
%   useFree: refine the collision-free landscape (SOCP only). Otherwise
%   each evaluation is the collision-free SOCP followed, if a pair crosses,
%   by the collision SCP: the passing side fixed from the best grid
%   phase's best start (all opt.maxStarts patterns if it had none), later
%   SCPs warm-started from the last SCP solution (one start); stop rule
%   opt.relTolJ. Returns the best of the grid point and the evaluations:
%   phi, J, chi, the solution, the evaluations and the time.
if nargin < 5, maxEval = 8; end
if useFree, J = sw.Jfree; else, J = sw.J; end
[~, k] = min(J);
dp = 2*pi/numel(sw.phis);
optR = opt;
if ~useFree && sw.solved(k) && ~isempty(sw.starts{k})
    st = sw.starts{k}; [~, a] = min([st.J]); optR.patterns = st(a).pattern;
end
Rwarm = [];
tG = tic;
gr = (sqrt(5) - 1)/2;
a = sw.phis(k) - dp; b = sw.phis(k) + dp;
c = b - gr*(b - a); d = a + gr*(b - a);
ev = struct('phi', {}, 'J', {}, 's', {});
fc = f(c); fd = f(d); n = 2;
while n < maxEval
    if fc < fd
        b = d; d = c; fd = fc; c = b - gr*(b - a); fc = f(c);
    else
        a = c; c = d; fc = fd; d = a + gr*(b - a); fd = f(d);
    end
    n = n + 1;
end
[Jb, ib] = min([ev.J]);
if useFree, sGrid = sw.bestFree; else, sGrid = sw.best; end
if Jb < J(k)
    g.phi = ev(ib).phi; g.J = Jb; g.s = ev(ib).s;
else
    g.phi = sw.phis(k); g.J = J(k); g.s = sGrid;
end
g.chi = NaN; if ~isempty(g.s), g.chi = g.s.chi; end
g.Jgrid = J(k); g.phiGrid = sw.phis(k);
g.evalPhi = [ev.phi]; g.evalJ = [ev.J]; g.nEval = n; g.time = toc(tG);

    function Jx = f(x)
        sx = p7SocpSolve(prob, x, opt.chiFix);
        if ~useFree && sx.flag > 0
            o1 = optR;
            if ~isempty(Rwarm), o1.R0 = Rwarm; end
            sc = p7Scp(prob, x, sx, o1);
            if sc.nc > 0
                if isempty(sc.best), sx.J = Inf; sx.chi = NaN;
                else, sx = sc.best; Rwarm = sx.R; end
            end
        end
        sx = rmfield(sx, intersect(fieldnames(sx), {'x'}));
        ev(end + 1) = struct('phi', x, 'J', sx.J, 's', sx);
        Jx = sx.J;
    end
end
