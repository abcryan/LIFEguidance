function d5 = centreLine(p)
%CENTRELINE Direction delta_5 of the admissible formation-centre offsets of
%   Problem 6, eq. (69), in the pointing frame O* [m]: from the nominal
%   target formation (delta = 0) to the placement at which the combiner's
%   target point coincides with its initial position, delta_5 =
%   r*_*5(0) - r_fp5 (benchmark: [102.606, 0, -1241.908] m).
x0 = initialRelativeState(spacecraftParams(p, 5));
P = pyramidPoints(p.target);
d5 = x0(8:10) - P(:, p.fleet.point(5));
end
