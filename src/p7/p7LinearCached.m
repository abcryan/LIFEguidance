function lm = p7LinearCached(Theta, rc, ref, st)
%P7LINEARCACHED Linear model of a canonical placement (eq. (127)), which
%   depends on the slew angle only (both lines of sight follow from Theta;
%   psi0 and the baselines enter through the initial states): cached per
%   worker by Theta (at most 64 entries), with the reconfiguration-
%   independent SOCP part (lm.base, used by p7Optimum).
persistent cache
if isempty(cache), cache = containers.Map('KeyType', 'char', 'ValueType', 'any'); end
key = sprintf('%.9f_%d_%d', Theta, st.N, st.Mc);
if isKey(cache, key), lm = cache(key); return, end
if cache.Count >= 64, cache = containers.Map('KeyType', 'char', 'ValueType', 'any'); end
lm = linearModel(rc.p, ref, st.N, st.Mc);
lm.base = p7SocpSetup(lm, rc, st.Fmax);      % reconfiguration-independent part
lm.base = rmfield(lm.base, setdiff(fieldnames(lm.base), baseFields()));
cache(key) = lm;
end

function f = baseFields()
f = {'nS', 'N', 'nv', 'iChi', 'fIdx', 'gIdx', 'fobj', 'lb', 'ub', 'Aeq', 'G', 'Gpinv', 'fobjS', ...
    'socs', 'opts', 'optsIn', 'optsFallback', 'setupTime'};
end
