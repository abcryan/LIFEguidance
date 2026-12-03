function thr = collisionActiveThreshold(lam)
%COLLISIONACTIVETHRESHOLD Multiplier above which a collision row counts as
%   active. CHOICE: a collision row is active if its multiplier exceeds 1e-4 of the
% largest. Measured (N = 10 check): the rows at the bound carry 3e-2-1e-1,
% all others <= 3e-6 at >= 3 mm from it (IPOPT's barrier residue, lambda
% times slack ~ const), four orders of magnitude apart. At N = 400 the
% multipliers fall off smoothly at the ends of an active arc instead.
% Absolute floor 1e-6: when no row is active (e.g. dmin below the Problem 4
% separation), every multiplier is barrier residue and none counts.
thr = max(1e-4*max(abs(lam(:))), 1e-6);
end
