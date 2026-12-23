function fixSpikes()
%FIXSPIKES Re-solve failed phases in the node landscapes (2026-12-19).
%   A phase whose solve fails is filled with the row maximum (addNode,
%   rhoRefine). At node (7.73, 93.75) deg, rho = 2^-0.25 this happened at
%   the landscape minimum (Delta phi = -10 deg) and gave table losses of up
%   to 9 % in the adjacent cells. This scans all node rows for spikes
%   (J > 1.3 x the mean of the two neighbouring phases, or a repeated row
%   maximum), re-solves those phases (p7Phase, chi free, collision SCP) and
%   writes them back. If the solve fails again exactly at the grid phase
%   (numerical failure), it is retried at phase offsets of +-0.1, +-0.25,
%   +-0.5 deg (J changes by ~1e-4 relative there); only if all fail is the
%   phase interpolated from its two neighbours. Reported per phase.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
fT = fullfile(root, 'results', 'lut', 'adaptive', 'tree.mat');
L = load(fT, 'T'); T = L.T;
p = lifeParameters(); ref = propagateReference(p, p.tf); st = p7Settings(p);
copyfile(fT, strrep(fT, 'tree.mat', 'tree_preSpikes.mat'));
nFix = 0; nInterp = 0;
for i = 1:numel(T.nodes)
    n = T.nodes(i);
    rhoAll = T.rho; A = n.J; C = n.chi;
    if ~isempty(n.Jx), rhoAll = [rhoAll, n.rhoX]; A = [A; n.Jx]; C = [C; n.chix]; end %#ok<AGROW>
    for r = 1:size(A, 1)
        J = A(r, :); m = 0.5*(circshift(J, 1) + circshift(J, -1));
        k = find(J > 1.3*m | (J == max(J) & sum(J == max(J)) > 1));
        if isempty(k), continue, end
        rho = rhoAll(r); B0 = lutB0Node(rho);
        rc = canonicalPlacement(n.Theta, n.psi0, B0, rho*B0, p, ref);
        lm = p7LinearCached(n.Theta, rc, ref, st);
        prob = p7SocpSetup(lm, rc, st.Fmax, lm.base);
        for kk = k
            good = false;
            for off = deg2rad([0 0.1 -0.1 0.25 -0.25 0.5 -0.5])
                ph = p7Phase(prob, rc.toPhiTau(T.dphi(kk) + off, p.tf), st.opt);
                good = ph.flag > 0 && isfinite(ph.J) && isfinite(ph.chi);
                if good, break, end
            end
            if good
                fprintf('node %d (%.2f, %.2f) rho %.3f phase %4.0f (offset %.2f deg): J %.1f -> %.1f, chi %.3f\n', i, ...
                    rad2deg(n.Theta), rad2deg(n.psi0), rho, rad2deg(T.dphi(kk)), rad2deg(off), J(kk), ph.J, ph.chi);
                A(r, kk) = ph.J; C(r, kk) = ph.chi; nFix = nFix + 1;
            else
                nb = mod([kk - 2, kk], numel(J)) + 1;
                A(r, kk) = mean(J(nb)); C(r, kk) = mean(C(r, nb));
                fprintf('node %d rho %.3f phase %4.0f: solve failed again (flag %d), interpolated\n', i, rho, ...
                    rad2deg(T.dphi(kk)), ph.flag);
                nInterp = nInterp + 1;
            end
        end
    end
    T.nodes(i).J = A(1:numel(T.rho), :); T.nodes(i).chi = C(1:numel(T.rho), :);
    if ~isempty(n.Jx), T.nodes(i).Jx = A(numel(T.rho) + 1:end, :); T.nodes(i).chix = C(numel(T.rho) + 1:end, :); end
end
fprintf('[fixSpikes] %d phases re-solved, %d interpolated\n', nFix, nInterp);
save(fT, 'T', '-v7.3');
end
