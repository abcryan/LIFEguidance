function setFormationPose(h, R, c)
%SETFORMATIONPOSE Draw the formation pyramid rotated by R (formation axes
%   to scene axes), with its origin at c (default: the scene origin;
%   Problem 6: the shifted formation centre).
if nargin < 3, c = zeros(3, 1); end
P = R*h.V + c;
nc = size(P, 2) - 1;
apex = P(:, end);
B = P(:, [1:nc, 1]);
E = reshape([P(:, 1:nc); repmat(apex, 1, nc); nan(3, nc)], 3, []);
set(h.base, 'XData', B(1,:), 'YData', B(2,:), 'ZData', B(3,:));
set(h.edges, 'XData', E(1,:), 'YData', E(2,:), 'ZData', E(3,:));
set(h.axis, 'XData', [c(1) apex(1)], 'YData', [c(2) apex(2)], 'ZData', [c(3) apex(3)]);
set(h.dots, 'XData', P(1,:), 'YData', P(2,:), 'ZData', P(3,:));
end
