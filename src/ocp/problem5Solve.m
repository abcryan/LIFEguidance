function r = problem5Solve(fo, p, w0, dmins, sides, pairs)
%PROBLEM5SOLVE One Problem 5 solve, or a chain of them, on the Problem 5
%   NLP fo (buildFleetOcp with collision rows), in the client or on a pool
%   worker (problem5Worker, with the worker's own compiled NLP):
%   - w0: primal start (the Problem 4 layout);
%   - dmins: one collision distance, or a continuation chain, each solve
%     started from the previous one (from w0 again after a failed step);
%   - sides, pairs (optional): before the first solve, displace the two
%     collectors of each pairs(m,:) in opposite directions along
%     sides(m)*z_* by (dmin/2) sin(pi nu) (displaceStart).
%   r(k) per distance: dmin, the single-spacecraft solutions and the joint
%   info (with x and lamG), the collision sensitivity and the sampled
%   separations (collisionSensitivity, collocationSeparations).
if nargin >= 6 && ~isempty(pairs)
    w0 = displaceStart(fo, w0, pairs, sides, dmins(1), p);
end
mg = p.collision.margin;
w = w0;
for k = numel(dmins):-1:1, r(k).dmin = dmins(k); end     % preallocate
for k = 1:numel(dmins)
    fk = setCollision(fo, dmins(k), mg);
    [sols, in] = solveFleetOcp(fk, fo.solver, w, [], p);
    r(k).sols = sols; r(k).info = in;
    r(k).sens = collisionSensitivity(in, fo, dmins(k), mg, p);
    r(k).cs = collocationSeparations(sols, fo, in, dmins(k), mg);
    if in.success, w = in.x; end
end
end

function w = displaceStart(fo, w, pairs, sides, dmin, p)
% Collectors of each crossing pair displaced in opposite directions along
% +-z_* by (dmin/2) sin(pi nu), with the matching velocity, at the nodes
% and collocation points (scaled states).
tau = p.tf*w(1);
S = fo.S;
v1 = fo.view(1);
nuN = v1.sNode(:)'; nuC = v1.sColl(:)';
for m = 1:size(pairs, 1)
    for e = 1:2
        i = pairs(m, e); sgn = sides(m)*(3 - 2*e);    % + for the first, - for the second
        v = fo.view(i);
        X = reshape(w(v.ix.X), fo.nx, []); XC = reshape(w(v.ix.XC), fo.nx, []);
        X(10, :) = X(10, :) + sgn*dmin/2*sin(pi*nuN)/S(10);
        X(13, :) = X(13, :) + sgn*dmin/2*pi/tau*cos(pi*nuN)/S(13);
        XC(10, :) = XC(10, :) + sgn*dmin/2*sin(pi*nuC)/S(10);
        XC(13, :) = XC(13, :) + sgn*dmin/2*pi/tau*cos(pi*nuC)/S(13);
        w(v.ix.X) = X(:); w(v.ix.XC) = XC(:);
    end
end
end

function sn = collisionSensitivity(in, fo, dk, mg, p)
% dJ/ddmin = sum_k dJ/dlbg_k * dlbg_k/ddmin with dJ/dlbg = -lam_g (CasADi
% sign convention: lam_g <= 0 on an active lower bound) and
% lbg = ((dmin + margin)/scale)^2; J scaled by Jscale in the NLP.
lam = in.lamG(fo.iCol);
dlbg = 2*(dk + mg)/fo.colScale^2;
sn.dJddmin = p.ocp.Jscale*sum(-lam)*dlbg;
act = abs(lam) > collisionActiveThreshold(lam);
sn.activePairs = unique(fo.colPair(act))';
sn.lamMax = max(abs(lam));
end
