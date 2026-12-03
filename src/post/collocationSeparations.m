function cs = collocationSeparations(sols, fo, in, dk, mg)
%COLLOCATIONSEPARATIONS Problems 5 and 6: separations of every constrained
%   pair (fo.pairs) at the collocation points [m] of the solution sols; the
%   active rows (multiplier above collisionActiveThreshold) and the largest
%   distance of an active row from the imposed bound dk + mg
%   (complementarity, step (ii) of Sec. 5.2).
nP = size(fo.pairs, 1); nC = fo.N*fo.d;
D = zeros(nP, nC);
for k = 1:nP
    D(k, :) = vecnorm(sols{fo.pairs(k,1)}.XC(8:10, :) - sols{fo.pairs(k,2)}.XC(8:10, :));
end
cs.minPerPair = min(D, [], 2)';
cs.D = D;
cs.t = sols{1}.tColl;
lam = reshape(in.lamG(fo.iCol), nC, nP)';
cs.bound = dk + mg;
cs.active = abs(lam) > collisionActiveThreshold(lam);
cs.lam = lam;
cs.slackAtActive = max([0; abs(D(cs.active) - cs.bound)]);   % [m]
end
