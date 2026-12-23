function ph = p7Phase(prob, phi, opt)
%P7PHASE One phase of the cost-vs-phase sweep (Sec. 6.5): the
%   collision-free SOCP with chi free (or opt.chiFix), then, if opt.collision
%   and a sampled separation is below dmin + margin, the collision SCP
%   (p7Scp). Returns J (with collisions), Jfree, chi, the active flag, n_c,
%   the truncation flag, times and the per-start SCP results.
s0 = p7SocpSolve(prob, phi, opt.chiFix);
ph = struct('phi', phi, 'Jfree', s0.J, 'tFree', s0.time, 'flag', s0.flag, 'J', s0.J, ...
    'chi', s0.chi, 'active', false, 'nc', 0, 'truncated', false, 'tScp', 0, 'starts', [], ...
    'bestStart', 0, 'nFallback', 0, 'crossing', zeros(0, 2));
if opt.collision && s0.flag > 0
    sc = p7Scp(prob, phi, s0, opt);
    if sc.nc > 0
        ph.active = true; ph.nc = sc.nc; ph.truncated = sc.truncated;
        ph.J = sc.J; ph.tScp = sc.time; ph.starts = sc.starts;
        ph.bestStart = sc.bestStart; ph.nFallback = sum([sc.starts.nFallback]);
        ph.crossing = sc.crossingPairs;
        if ~isempty(sc.best), ph.chi = sc.best.chi; else, ph.chi = NaN; end
    end
end
end
