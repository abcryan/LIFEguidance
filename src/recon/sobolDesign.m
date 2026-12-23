function D = sobolDesign(n, seed, thetaMax, bRange)
%SOBOLDESIGN Test points of the look-up tables (Sec. 6.3, eq. (128)):
%   the first n points of a scrambled Sobol sequence (Matousek affine Owen,
%   fixed seed) in [0,1]^4, mapped to Theta uniform in [0, thetaMax],
%   psi0 uniform in [0, 2 pi), log rho uniform in [log(b1/b2), log(b2/b1)]
%   and B0 log-uniform in the range that keeps B0 and B1 = rho B0 in
%   bRange = [b1 b2]. Returns struct array D with Theta, psi0, rho, B0, B1.
s = sobolset(4);
rs = RandStream('mt19937ar', 'Seed', seed); prev = RandStream.setGlobalStream(rs);
s = scramble(s, 'MatousekAffineOwen'); RandStream.setGlobalStream(prev);
U = net(s, n);
lr = log(bRange(2)/bRange(1));
D = struct('Theta', {}, 'psi0', {}, 'rho', {}, 'B0', {}, 'B1', {});
for k = 1:n
    rho = exp(-lr + 2*lr*U(k,3));
    lo = max(bRange(1), bRange(1)/rho); hi = min(bRange(2), bRange(2)/rho);
    B0 = exp(log(lo) + U(k,4)*log(hi/lo));
    D(k) = struct('Theta', thetaMax*U(k,1), 'psi0', 2*pi*U(k,2), 'rho', rho, 'B0', B0, 'B1', rho*B0);
end
end
