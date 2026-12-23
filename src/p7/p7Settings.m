function st = p7Settings(p)
%P7SETTINGS Settings of the Problem 7 tables (as used by the production
%   run, results/lut/production): N = 50, Mc = 5 check points per
%   interval, F_max = 17.12 N (eq. (103), vertex enumeration), eps = 1 %,
%   36 grid phases (10 deg), golden refinement with at most 8 evaluations,
%   collision SCP with 2 passing-side starts, sticky +2 m row window,
%   relative stop 1e-4 (twice) plus feasibility, 1 % skip band.
st.N = 50; st.Mc = 5; st.Fmax = 17.12; st.eps = 0.01; st.maxEval = 8;
st.opt = struct('dmin', p.collision.dmin, 'margin', p.collision.margin, 'near', 2, 'maxIter', 30, ...
    'maxStarts', 2, 'chiFix', NaN, 'collision', true, 'relTolJ', 1e-4, 'skipBand', 0.01);
st.grid.dphi = -pi + (0:35)*2*pi/36;
end
