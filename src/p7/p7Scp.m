function sc = p7Scp(prob, phiTau, s0, opt)
%P7SCP Collision avoidance for Problem 7 by sequential convex programming
%   (Sec. 6.5). s0: the collision-free solution at phiTau. Crossing pairs:
%   sampled separation below dmin + margin in s0 (n_c of them). Starts: the
%   2^n_c sign patterns of passing sides, capped at opt.maxStarts (order:
%   all +, all -, alternating, its negation), or opt.patterns if given,
%   or one start from the positions opt.R0 (3nK x nS, warm start);
%   each start displaces the two spacecraft of a crossing pair by
%   +-(dmin/2) sin(pi t/tf) normal to their relative displacement (z_*
%   projected, y_* if parallel). Iterate: e_ij' (r_i - r_j) >= dmin + margin
%   at every pair and check time whose separation has been below
%   dmin + opt.near in any iterate of the start (sticky active set),
%   linearized about the previous iterate, until
%     (a) the relative cost change < 1e-6 and the largest position change
%         < 1 mm (Sec. 6.5), or
%     (b) the relative cost change < opt.relTolJ in two successive
%         iterations (the accuracy floor of the subproblem solver),
%   after at most opt.maxIter iterations, and in both cases only if the
%   iterate keeps dmin + margin (to 1 mm) for all pairs at all check times;
%   a start that ends infeasible fails (flag -10). Returns the best start
%   and every start, with its cost history.
%   opt fields: dmin, margin, near, maxIter, maxStarts, chiFix, relTolJ,
%   [patterns], [R0], [verbose].
if ~isfield(opt, 'relTolJ'), opt.relTolJ = 1e-5; end
verbose = isfield(opt, 'verbose') && opt.verbose;
nS = prob.nS; nK = prob.nK;
pairs = nchoosek(1:nS, 2); nP = size(pairs, 1);
lim = opt.dmin + opt.margin;
sep0 = pairSeparations(s0.R, pairs, nK);
crossing = find(min(sep0, [], 2) < lim - 1e-9)';
sc.nc = numel(crossing); sc.crossingPairs = pairs(crossing, :); sc.nP = nP;
warm = isfield(opt, 'R0') && ~isempty(opt.R0);
if warm
    pat = zeros(1, sc.nc);              % one start from opt.R0 (warm start)
elseif isfield(opt, 'patterns') && ~isempty(opt.patterns) && size(opt.patterns, 2) == sc.nc
    pat = opt.patterns;
else
    pat = signPatterns(sc.nc, opt.maxStarts);
end
sc.truncated = 2^sc.nc > size(pat, 1);
sc.starts = struct('pattern', {}, 'J', {}, 'chi', {}, 'iter', {}, 'time', {}, 'flag', {}, ...
    'minSep', {}, 'Jhist', {}, 'tHist', {}, 'nFallback', {}, 'stop', {});
best = []; sc.bestStart = 0;
tAll = tic;
if sc.nc == 0
    sc.J = s0.J; sc.best = s0; sc.time = 0; return
end
nu = sin(pi*prob.tChk/prob.tf);           % 1 x nK
Rz = rot3(phiTau);
for a = 1:size(pat, 1)
    tS = tic;
    R = s0.R;
    if warm, R = opt.R0; end
    for c = 1:sc.nc*(~warm)
        i = pairs(crossing(c), 1); j = pairs(crossing(c), 2);
        u = Rz*(prob.rfp(:,i) - prob.rfp(:,j)) - (prob.y0(1:3,i) - prob.y0(1:3,j));
        u = u/max(norm(u), eps);
        n = [0; 0; 1] - u(3)*u;
        if norm(n) < 0.1, n = [0; 1; 0] - u(2)*u; end
        n = n/norm(n);
        dsp = pat(a, c)*opt.dmin/2*(n*nu);   % 3 x nK
        R(:,i) = R(:,i) + dsp(:); R(:,j) = R(:,j) - dsp(:);
    end
    Jprev = Inf; s = []; flag = 1; small = 0; stop = 'maxIter'; feas = false;
    Jh = nan(1, opt.maxIter); th = nan(1, opt.maxIter); nFb = 0;
    M = false(size(pairs, 1), nK);          % sticky active set (pair x check time)
    for it = 1:opt.maxIter
        % a row, once active, stays for the rest of the start: with a
        % window rebuilt every iterate, check times leave the set and the
        % next iterate cuts through them (oscillation, never feasible)
        M = M | pairSeparations(R, pairs, nK) < opt.dmin + opt.near;
        [Ain, bin] = collisionRows(prob, R, pairs, lim, M);
        s = p7SocpSolve(prob, phiTau, opt.chiFix, Ain, bin);
        flag = s.flag; nFb = nFb + s.fallback;
        th(it) = s.time;
        if flag <= 0
            if verbose
                fprintf('    it %2d rows %4d FAIL flag %d ipm %d %.2fs\n', it, numel(bin), s.flag, s.iter, s.time);
            end
            stop = 'fail';
            break
        end
        Jh(it) = s.J;
        dR = max(abs(s.R(:) - R(:)));
        rel = abs(s.J - Jprev)/abs(s.J);
        if verbose
            fprintf('    it %2d rows %4d J %.6f rel %.1e dR %.2e flag %d fb %d ipm %d %.2fs\n', ...
                it, numel(bin), s.J, rel, dR, s.flag, s.fallback, s.iter, s.time);
        end
        R = s.R;
        % converged only if feasible at every check time for every pair
        feas = min(pairSeparations(R, pairs, nK), [], 'all') >= lim - 1e-3;
        if rel < opt.relTolJ, small = small + 1; else, small = 0; end
        if feas && rel < 1e-6 && dR < 1e-3, stop = 'doc'; break, end
        if feas && small >= 2, stop = 'floor'; break, end
        Jprev = s.J;
    end
    if flag > 0 && ~feas
        flag = -10; stop = 'infeasible';   % last iterate violates dmin + margin
    end
    ms = NaN; Ja = Inf;
    if ~isempty(s) && ~isempty(s.R), ms = min(pairSeparations(s.R, pairs, nK), [], 'all'); end
    if flag > 0, Ja = s.J; end
    sc.starts(a) = struct('pattern', pat(a, :), 'J', Ja, 'chi', s.chi, 'iter', it, ...
        'time', toc(tS), 'flag', flag, 'minSep', ms, 'Jhist', Jh(1:it), 'tHist', th(1:it), ...
        'nFallback', nFb, 'stop', stop);
    if flag > 0 && (isempty(best) || s.J < best.J), best = s; sc.bestStart = a; end
end
sc.time = toc(tAll);
if isempty(best)
    sc.J = Inf; sc.best = [];
else
    sc.J = best.J; sc.best = best;
end
end

function sep = pairSeparations(R, pairs, nK)
sep = zeros(size(pairs, 1), nK);
for q = 1:size(pairs, 1)
    d = reshape(R(:, pairs(q,1)) - R(:, pairs(q,2)), 3, nK);
    sep(q, :) = vecnorm(d);
end
end

function [Ain, bin] = collisionRows(prob, R, pairs, lim, M)
% affine inner approximation e'(r_i - r_j) >= lim at the active check times
% M (pair x check time), linearized about the current positions R
nK = prob.nK; nv = prob.nv;
rowsI = {}; rowsB = {};
for q = 1:size(pairs, 1)
    i = pairs(q,1); j = pairs(q,2);
    d = reshape(R(:,i) - R(:,j), 3, nK);
    sd = vecnorm(d);
    act = find(M(q, :) & sd > 0);
    if isempty(act), continue, end
    e = d(:, act)./sd(act);                  % 3 x nA
    nA = numel(act);
    E = sparse(repelem((1:nA)', 3), reshape(3*(act - 1) + (1:3)', [], 1), e(:), nA, 3*nK);
    EP = E*prob.Ppos;                          % nA x 3N
    [r, c, v] = find(EP);
    fi = prob.fIdx{i}; fj = prob.fIdx{j};
    A = sparse([r; r], [fi(c)'; fj(c)'], [-v; v], nA, nv);
    oi = prob.off(:,i); oj = prob.off(:,j);
    b = -lim + E*(oi - oj);
    rowsI{end+1} = A; rowsB{end+1} = b; %#ok<AGROW>
end
Ain = vertcat(rowsI{:}); bin = vertcat(rowsB{:});
end

function pat = signPatterns(nc, cap)
% all 2^nc sign patterns, capped: all +, all -, alternating, its negation, ...
if nc == 0, pat = zeros(1, 0); return, end
all = 1 - 2*(dec2bin(0:2^nc - 1, nc) == '1');   % rows of +-1
alt = (-1).^(0:nc - 1);
pref = [ones(1, nc); -ones(1, nc); alt; -alt];
[~, ia] = unique(pref, 'rows', 'stable'); pref = pref(sort(ia), :);
rest = setdiff(all, pref, 'rows', 'stable');
pat = [pref; rest];
pat = pat(1:min(size(pat, 1), cap), :);
end
