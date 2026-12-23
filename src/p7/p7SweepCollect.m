function sw = p7SweepCollect(ph)
%P7SWEEPCOLLECT Gathers the per-phase records of p7Phase (struct array, in
%   grid order) into the sweep record: row vectors phis, J, Jfree, chi,
%   active, nc, truncated, tFree, tScp, flag, bestStart, nFallback, and
%   cells starts, crossing; time = sum of the solve times.
sw.phis = [ph.phi];
sw.J = [ph.J]; sw.Jfree = [ph.Jfree]; sw.chi = [ph.chi];
sw.active = [ph.active]; sw.nc = [ph.nc]; sw.truncated = [ph.truncated];
sw.tFree = [ph.tFree]; sw.tScp = [ph.tScp]; sw.flag = [ph.flag];
sw.bestStart = [ph.bestStart]; sw.nFallback = [ph.nFallback];
sw.starts = {ph.starts}; sw.crossing = {ph.crossing};
sw.time = sum(sw.tFree) + sum(sw.tScp);
end
