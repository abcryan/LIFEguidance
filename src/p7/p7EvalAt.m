function J = p7EvalAt(prob, phi, chi, opt)
%P7EVALAT Problem 7 cost with the arrival phase phi and the offset chi
%   prescribed: the collision-free SOCP, then the collision SCP if a pair
%   crosses (opt.chiFix = chi). Used for the interpolation and drop-input
%   losses (Sec. 6.2, eq. (116)).
s = p7SocpSolve(prob, phi, chi);
J = s.J;
if s.flag > 0
    o = opt; o.chiFix = chi;
    sc = p7Scp(prob, phi, s, o);
    if sc.nc > 0, J = sc.J; end
end
end
