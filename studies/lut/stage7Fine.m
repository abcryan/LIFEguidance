function stage7Fine(names, waitUntilDone)
%STAGE7FINE Problem 7 cost at N = 400 at the Problem 7 phase (chi free,
%   collision SCP if needed) for Stage 7 cases whose stage7 run deferred it
%   (skip_p7fine.flag; R.J7_400 = NaN). Used for the price of attitude,
%   Pi_att = J6* - J7*(N = 400). Runs alongside the serial Problem 6 chain
%   (cone programs only, 2 threads). With waitUntilDone, it keeps polling
%   until every name has a result. Writes results/lut/stage7/<name>_fine.mat.
if nargin < 2, waitUntilDone = false; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); setupCasadi();
maxNumCompThreads(2);
out = fullfile(root, 'results', 'lut', 'stage7');
p = lifeParameters(); ref = propagateReference(p, p.tf); st = p7Settings(p);
C = stage7Cases(p, ref);
if nargin < 1 || isempty(names), names = {C.name}; end
todo = names;
while ~isempty(todo)
    for k = find(ismember({C.name}, todo))
        nm = C(k).name; f0 = fullfile(out, [nm '.mat']); f = fullfile(out, [nm '_fine.mat']);
        if isfile(f), todo = setdiff(todo, {nm}); continue, end
        if ~isfile(f0), continue, end
        S = load(f0, 'R');
        if ~isfield(S, 'R'), continue, end
        if isfinite(S.R.J7_400), todo = setdiff(todo, {nm}); continue, end
        rc = C(k).rc;
        if isfield(S.R, 'sunMarginDeg') && S.R.sunMarginDeg ~= p.sun.marginDeg
            pc = p; pc.sun.marginDeg = S.R.sunMarginDeg; Cm = stage7Cases(pc, ref); rc = Cm(k).rc;
        end
        t0 = tic;
        lm = linearModel(rc.p, ref, 400, 1);
        prob = p7SocpSetup(lm, rc, st.Fmax);
        s = p7SocpSolve(prob, deg2rad(S.R.phiTau7Deg), NaN);
        J = s.J; chi = s.chi; nc = 0;
        if s.flag > 0
            sc = p7Scp(prob, deg2rad(S.R.phiTau7Deg), s, st.opt);
            if sc.nc > 0, J = sc.J; chi = sc.best.chi; nc = sc.nc; end
        end
        save(f, 'J', 'chi', 'nc');
        fprintf('[stage7F] %s: J7(N = 400) %.4f N s, chi %.4f (%d collision rows, %.1f min)\n', nm, J, chi, nc, toc(t0)/60);
        todo = setdiff(todo, {nm});
    end
    if ~waitUntilDone, break, end
    if ~isempty(todo), pause(120); end
end
end
