function c = lossCertificate(dp, dc, Jg, g, J0, J7)
%LOSSCERTIFICATE First-order loss estimate and Newton step for Problem 6F
%   at fixed shared variables x0 = (phiTau [deg], chi) (Sec. 6.2).
%   dp, dc: grid offsets in phase [deg] and chi; Jg(i,j): Problem 7 cost at
%   x0 + (dp(i), dc(j)); g: gradient of J6F at x0, [N s/deg; N s];
%   J0 = J6F(x0); J7: Problem 7 cost at its optimum (scale of H6).
%   The Problem 7 curvature H7 comes from a full quadratic fit on the grid;
%   H6 ~ (J0/J7) H7. An indefinite fit uses |eigenvalues| (the step stays a
%   descent direction; no relative floor, since the two coordinates have
%   different units). Returns c.lhat = 1/2 g' H6^-1 g / J0 (relative),
%   c.dx = -H6^-1 g, c.H7, c.pd (H7 positive definite), c.fitRes
%   (relative residual of the quadratic fit).
[A, B] = ndgrid(dp(:), dc(:));
X = [ones(numel(A), 1), A(:), B(:), 0.5*A(:).^2, A(:).*B(:), 0.5*B(:).^2];
q = X\Jg(:);
c.H7 = [q(4) q(5); q(5) q(6)];
c.fitRes = norm(X*q - Jg(:))/max(norm(Jg(:) - mean(Jg(:))), eps);
[V, E] = eig(c.H7); e = diag(E);
c.pd = all(e > 0);
e = max(abs(e), 1e-9*max(abs(e)));
H6 = (J0/J7)*(V*diag(e)*V');
g = g(:);
c.dx = -(H6\g);
c.lhat = 0.5*(g'*(H6\g))/J0;
end
