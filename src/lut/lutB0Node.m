function B0 = lutB0Node(rho)
%LUTB0NODE Initial baseline B0 [m] of a look-up-table node at baseline
%   ratio rho: 50 m, raised to 25/rho or lowered to 100/rho so that B0 and
%   B1 = rho*B0 stay in [25, 100] m. Same rule for the coarse and the
%   adaptive table.
B0 = min(max(50, 25./rho), 100./rho);
end
