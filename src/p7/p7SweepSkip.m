function sw = p7SweepSkip(prob, phis, opt)
%P7SWEEPSKIP Cost-vs-phase landscape of Problem 7 with the lower-bound
%   skip rule. The collision-free SOCP (chi free, or opt.chiFix) is solved
%   at every phase; its cost Jfree(phi) is a lower bound of the collision
%   cost. Phases with no sampled separation below dmin + margin are exact
%   (J = Jfree). The others get the collision SCP (p7Scp) in ascending
%   order of Jfree until Jfree reaches the best cost found; the rest are
%   skipped and keep J = Jfree (a lower bound, flagged skipped). The
%   minimum over the grid is therefore the same as with the SCP at every
%   phase. With opt.skipBand = b, a phase is skipped only if Jfree exceeds
%   (1 + b) times the best cost: the landscape is then exact wherever it
%   lies within the factor 1 + b of its minimum.
%   Returns per phase: J, chi (collision; skipped: the collision-free
%   values), Jfree, chiFree, cross (a pair crosses in the free solution),
%   ncFree (crossing pairs), solved, skipped, nc, times, starts; and the
%   solutions at the best phase (best) and at the best free phase
%   (bestFree).
nP = numel(phis); nS = prob.nS; nK = prob.nK;
pairs = nchoosek(1:nS, 2);
lim = opt.dmin + opt.margin;
sw.phis = phis(:)';
sw.Jfree = inf(1, nP); sw.chiFree = nan(1, nP); sw.tFree = zeros(1, nP);
sw.cross = false(1, nP); sw.ncFree = zeros(1, nP);
S0 = cell(1, nP);
for k = 1:nP
    s0 = p7SocpSolve(prob, phis(k), opt.chiFix);
    sw.tFree(k) = s0.time;
    if s0.flag <= 0, continue, end
    sw.Jfree(k) = s0.J; sw.chiFree(k) = s0.chi;
    m = zeros(1, size(pairs, 1));
    for q = 1:size(pairs, 1)
        m(q) = min(vecnorm(reshape(s0.R(:, pairs(q,1)) - s0.R(:, pairs(q,2)), 3, nK)));
    end
    sw.ncFree(k) = sum(m < lim - 1e-9); sw.cross(k) = sw.ncFree(k) > 0;
    S0{k} = strip(s0);
end
sw.J = sw.Jfree; sw.chi = sw.chiFree;
sw.solved = false(1, nP); sw.skipped = false(1, nP);
sw.nc = zeros(1, nP); sw.tScp = zeros(1, nP); sw.starts = cell(1, nP);
sol = S0;
band = 0; if isfield(opt, 'skipBand'), band = opt.skipBand; end
if opt.collision
    best = min([Inf, sw.Jfree(~sw.cross)]);
    [~, ord] = sort(sw.Jfree);
    for k = ord
        if ~sw.cross(k) || isinf(sw.Jfree(k)), continue, end
        if sw.Jfree(k) >= (1 + band)*best, sw.skipped(k) = true; continue, end
        sc = p7Scp(prob, phis(k), S0{k}, opt);
        sw.solved(k) = true; sw.nc(k) = sc.nc; sw.tScp(k) = sc.time;
        sw.starts{k} = rmfield(sc.starts, {'Jhist', 'tHist'});
        sw.J(k) = sc.J;
        if isempty(sc.best), sw.chi(k) = NaN; sol{k} = [];
        else, sw.chi(k) = sc.best.chi; sol{k} = strip(sc.best); end
        best = min(best, sc.J);
    end
end
[~, kb] = min(sw.J); [~, kf] = min(sw.Jfree);
sw.kBest = kb; sw.best = sol{kb}; sw.kBestFree = kf; sw.bestFree = S0{kf};
sw.time = sum(sw.tFree) + sum(sw.tScp);
end

function s = strip(s)
s = rmfield(s, intersect(fieldnames(s), {'x'}));
end
