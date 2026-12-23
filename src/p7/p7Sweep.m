function sw = p7Sweep(prob, phis, opt)
%P7SWEEP Cost of Problem 7 against the arrival phase at tau = tf (Sec. 6.5,
%   phase landscape): p7Phase at every phase in phis (independent phases).
tAll = tic;
ph = arrayfun(@(phi) p7Phase(prob, phi, opt), phis(:)');
sw = p7SweepCollect(ph);
sw.wall = toc(tAll);
end
