function v = p7Verify(prob, rc, s, p, dmin, margin)
%P7VERIFY Verification of a Problem 7 solution s (p7SocpSolve / p7Scp)
%   independent of the SCP's row window:
%   (1) separations of all ten pairs at all check times of the linear
%       model (>= dmin + margin, to 1 mm);
%   (2) nonlinear forward propagation (point-mass dynamics (101), CR3BP
%       reference co-integrated, per control interval, dense output) and
%       the exact minimum distance of every pair: sampled 12 times per
%       interval, every local minimum below dmin + 5 m located with
%       fminbnd on the dense output (>= dmin);
%   (3) the arrival gates of Sec. 5.2 (1e-2 m, 1e-5 m/s).
%   The propagation uses the forces after a minimum-norm correction onto
%   the terminal rows of the linear model (coneprog meets them only to its
%   tolerance, up to ~0.1 m with collision rows); the cost change of the
%   correction is reported (dJ). The check-time separations (1) are those
%   of the solution as solved.
nS = prob.nS; nK = prob.nK; N = prob.N; tf = prob.tf;
pairs = nchoosek(1:nS, 2); nP = size(pairs, 1);
tV = tic;
v.sampledMin = zeros(1, nP);
for q = 1:nP
    v.sampledMin(q) = min(vecnorm(reshape(s.R(:, pairs(q,1)) - s.R(:, pairs(q,2)), 3, nK)));
end
pP = pointingParams(rc.p);
tNode = (0:N)*tf/N;
opts = odeset('RelTol', 1e-12, 'AbsTol', [1e-9*ones(3,1); 1e-12*ones(3,1); 1e-14*ones(6,1)]);
sols = cell(nS, N);
w = [0; 0; prob.rate]; Rz = rot3(s.phiTau);
v.er = zeros(1, nS); v.ev = zeros(1, nS);
v.dJ = 0;
for i = 1:nS
    rt = Rz*prob.rfp(:,i);
    tgt = [rt + s.chi*prob.delta5; cross(w, rt)];
    F = s.F{i};
    F = F + reshape(prob.Gpinv*(tgt - prob.yFree(:,i) - prob.G*F(:)), 3, []);
    v.dJ = v.dJ + tf/N*sum(vecnorm(F) - vecnorm(s.F{i}));
    z = [prob.y0(:,i); p.haloIC];
    for n = 1:N
        sols{i, n} = ode89(@(t, zz) rhs(t, zz, F(:,n), pP, p), tNode([n n+1]), z, opts);
        z = sols{i, n}.y(:, end);
    end
    v.er(i) = norm(z(1:3) - (rt + s.chi*prob.delta5));
    v.ev(i) = norm(z(4:6) - cross(w, rt));
end
v.exactMin = inf(1, nP); v.tMin = nan(1, nP);
ns = 12;
for q = 1:nP
    i = pairs(q,1); j = pairs(q,2);
    for n = 1:N
        tt = linspace(tNode(n), tNode(n+1), ns);
        d = dist(tt, sols{i,n}, sols{j,n});
        [dm, im] = min(d);
        if dm < v.exactMin(q), v.exactMin(q) = dm; v.tMin(q) = tt(im); end
        loc = find([true, d(2:end-1) <= d(1:end-2) & d(2:end-1) <= d(3:end), true] & d < dmin + 5);
        for l = loc
            lo = tt(max(l - 1, 1)); hi = tt(min(l + 1, ns));
            [tm, dmm] = fminbnd(@(t) dist(t, sols{i,n}, sols{j,n}), lo, hi, optimset('TolX', 1e-3));
            if dmm < v.exactMin(q), v.exactMin(q) = dmm; v.tMin(q) = tm; end
        end
    end
end
v.pairs = pairs;
v.passSampled = all(v.sampledMin >= dmin + margin - 1e-3);
v.passExact = all(v.exactMin >= dmin);
v.passGates = all(v.er < p.gate.r) && all(v.ev < p.gate.v);
v.pass = v.passSampled && v.passExact && v.passGates;
v.time = toc(tV);
end

function d = dist(t, si, sj)
d = vecnorm(deval(si, t, 1:3) - deval(sj, t, 1:3));
end

function dz = rhs(t, z, f, pP, p)
dz = [pointMassDynamics(t, z(1:6), f, z(7:9)*p.dse, pP); p.Om*cr3bpNormalized(z(7:12), p.eta)];
end
