function p = shiftEpoch(p, dt)
%SHIFTEPOCH Parameters for a reconfiguration starting dt [s] later on the
%   halo (Sec. 6.4, Stage 0 epoch check): the halo initial state is
%   propagated by dt and the SER rotation angle at t = 0 advances by
%   Om*dt (p.epoch, used by frames, absoluteDynamics and
%   canonicalPlacement). The inertial lines of sight are unchanged.
if dt ~= 0
    opts = odeset('RelTol', 1e-13, 'AbsTol', 1e-15);
    sol = ode89(@(~, z) cr3bpNormalized(z, p.eta), [0, p.Om*dt], p.haloIC, opts);
    p.haloIC = sol.y(:, end);
end
if ~isfield(p, 'epoch'), p.epoch = 0; end
p.epoch = p.epoch + dt;
end
