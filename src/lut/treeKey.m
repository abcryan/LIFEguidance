function [idx, key] = treeKey(T, Theta, psi0)
%TREEKEY Index of the table node at (Theta, psi0 mod pi) in T.nodes (0 if
%   absent) and its key string (angles rounded to 1e-9 rad).
ps = mod(psi0, pi); if abs(ps - pi) < 1e-9, ps = 0; end
key = sprintf('%.9f_%.9f', round(Theta*1e9)/1e9, round(ps*1e9)/1e9);
idx = 0;
if isKey(T.map, key), idx = T.map(key); end
end
