function T = lutBuild(grid, Jcol, chiCol, Jfree, chiFree)
%LUTBUILD Look-up tables from the landscapes at the tensor nodes: arrays
%   nTheta x nPsi x nRho x nPhi of the collision cost (skipped phases hold
%   their collision-free lower bound), chi at each phase, and the same for
%   the collision-free problem. chi is undefined where |delta_5| vanishes
%   (Theta = 0, rho = 1): the caller fills such nodes. Interpolants
%   are multilinear in (Theta, psi0, log rho, Delta phi), with psi0 and
%   Delta phi wrap-padded (periodic).
T.Theta = grid.Theta; T.psi0 = grid.psi0; T.logRho = log(grid.rho); T.dphi = grid.dphi;
ax = {grid.Theta, [grid.psi0, 2*pi], log(grid.rho), [grid.dphi, grid.dphi(1) + 2*pi]};
T.col = struct('J', interp(Jcol), 'chi', interp(chiCol));
T.free = struct('J', interp(Jfree), 'chi', interp(chiFree));

    function G = interp(A)
        A = cat(2, A, A(:, 1, :, :));    % psi0 = 2 pi
        A = cat(4, A, A(:, :, :, 1));    % Delta phi = phi_1 + 2 pi
        G = griddedInterpolant(ax, A, 'linear', 'nearest');
    end
end
