classdef LutTest < matlab.unittest.TestCase
    %LUTTEST Reduced parameters of Problem 7 and the adaptive look-up
    %   table (Sec. 6.3): phase conversion, canonical placement, epoch
    %   default, and the tree query (corner reproduction, psi0 period).

    properties
        p
        ref
    end

    methods (TestClassSetup)
        function setup(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            addpath(root); addpath(genpath(fullfile(root, 'src')));
            setupCasadi();
            tc.p = lifeParameters();
            tc.ref = propagateReference(tc.p, tc.p.tf);
        end
    end

    methods (Test)
        function phaseRoundTrip(tc)
            % eq. (123): toDphi(toPhiTau(d)) = d (wrapped)
            rc = canonicalPlacement(deg2rad(70), deg2rad(40), 30, 60, tc.p, tc.ref);
            d = deg2rad(-179:17:179);
            tc.verifyEqual(rc.toDphi(rc.toPhiTau(d, tc.p.tf), tc.p.tf), d, 'AbsTol', 1e-12);
        end

        function canonicalPlacementReproducesInputs(tc)
            % eq. (127): the placement has the requested Theta, psi0, rho
            for c = [10 30 0.5; 95 125 2; 160 300 4]'
                rc = canonicalPlacement(deg2rad(c(1)), deg2rad(c(2)), 25, 25*c(3), tc.p, tc.ref);
                tc.verifyEqual(rad2deg(rc.Theta), c(1), 'AbsTol', 1e-9);
                tc.verifyEqual(mod(rad2deg(rc.psi0) - c(2) + 180, 360) - 180, 0, 'AbsTol', 1e-9);
                tc.verifyEqual(rc.rho, c(3), 'AbsTol', 1e-12);
            end
        end

        function epochDefaultUnchanged(tc)
            % shiftEpoch(p, 0) leaves the frames unchanged
            pe = shiftEpoch(tc.p, 0);
            tc.verifyEqual(frames(1234, pe).Rcb, frames(1234, tc.p).Rcb, 'AbsTol', 1e-15);
        end

        function treeReproducesCorners(tc)
            % at a node the query returns that node's landscape minimum
            T = syntheticTree();
            n = T.nodes(4);
            for i = 1:numel(T.rho)
                q = treeQuery(T, n.Theta, n.psi0, T.rho(i));
                r = treeMin(T.dphi, n.J(i, :), n.chi(i, :));
                tc.verifyEqual(q.dphi, r.dphi, 'AbsTol', 1e-12);
                tc.verifyEqual(q.chi, r.chi, 'AbsTol', 1e-12);
            end
        end

        function treePsiPeriod(tc)
            % psi0 and psi0 + pi give the same answer
            T = syntheticTree();
            for x = [0.3 1.1 2.9]
                q1 = treeQuery(T, 0.4, x, 1.3); q2 = treeQuery(T, 0.4, x + pi, 1.3);
                tc.verifyEqual(q1.dphi, q2.dphi, 'AbsTol', 1e-12);
            end
        end

        function treeOffsetInMetres(tc)
            % a constant offset in metres (chi |delta_5|/B0 = c at every node)
            % is reproduced exactly between rho nodes: chi = c/d5q
            T = syntheticTree(); c = 0.07;
            for k = 1:numel(T.nodes), T.nodes(k).chi = repmat(c./(1 + T.rho)', 1, 36); end
            for rho = [0.3 0.8 1.7 3.1]
                q = treeQuery(T, 0.3, 1.0, rho, 'full', 1 + rho);
                tc.verifyEqual(q.chi, c/(1 + rho), 'AbsTol', 1e-12);
            end
            % the input-dropping tables average chi itself, independent of d5q
            for k = 1:numel(T.nodes), T.nodes(k).chi = c*ones(numel(T.rho), 36); end
            for md = {'noRho', 'noPsi', 'thetaOnly'}
                q = treeQuery(T, 0.3, 1.0, 1.7, md{1}, 2.7);
                tc.verifyEqual(q.chi, c, 'AbsTol', 1e-12, md{1});
            end
        end

        function treeExtraRhoRows(tc)
            % extra rho rows are used when all four corners have them: at
            % rho = 2^0.25 the query returns the extra row's minimum
            T = syntheticTree(); rx = 2.^[-0.25 0.25];
            for k = 1:numel(T.nodes)
                T.nodes(k).rhoX = rx; T.nodes(k).Jx = [2 - cos(T.dphi - 1.0); 2 - cos(T.dphi - 1.2)];
                T.nodes(k).chix = 0.2*ones(2, 36); T.nodes(k).d5x = lutB0Node(rx).*(1 + rx);
            end
            n = T.nodes(4);
            q = treeQuery(T, n.Theta, n.psi0, rx(2), 'full', 1 + rx(2));
            tc.verifyEqual(q.dphi, 1.2, 'AbsTol', 2e-3);
            tc.verifyEqual(q.chi, 0.2, 'AbsTol', 1e-12);
            T.nodes(1).Jx = [];                      % one corner without rows: the 9-row table
            q9 = treeQuery(T, 0.25, 0.5, rx(2), 'full', 1 + rx(2));
            tc.verifyGreaterThan(abs(q9.dphi - 1.2), 0.5);  % synthetic 9-row minimum is near 0.3
        end

        function treeMinParabola(tc)
            % the parabola recovers the minimum of a cosine landscape
            d = -pi + (0:35)*2*pi/36;
            q = treeMin(d, 2 - cos(d - 0.123), 0.05*ones(1, 36));
            tc.verifyEqual(q.dphi, 0.123, 'AbsTol', 2e-3);
            tc.verifyEqual(q.chi, 0.05, 'AbsTol', 1e-12);
        end

        function certificateExactOnQuadratic(tc)
            % lossCertificate: on an exact quadratic J7 with J6 = s*J7, the
            % estimate equals the true loss of not re-optimizing and the
            % Newton step lands on the optimum
            H = [0.08 0.9; 0.9 4000]; xs = [-6; 0.03]; J7 = 600; s = 1.15;
            f = @(x) J7 + 0.5*(x - xs)'*H*(x - xs);
            dp = [-4 -2 0 2 4]; dc = [-0.02 -0.01 0 0.01 0.02];
            Jg = zeros(5); for i = 1:5, for j = 1:5, Jg(i, j) = f([dp(i); dc(j)]); end, end
            g = s*H*([0; 0] - xs); J0 = s*f([0; 0]);
            c = lossCertificate(dp, dc, Jg, g, J0, J7);
            tc.verifyTrue(c.pd);
            tc.verifyLessThan(c.fitRes, 1e-10);
            tc.verifyEqual(c.dx, xs, 'RelTol', 0.2);   % H6 = (J0/J7) H7 = s*H up to J0/(s*J7) = 1.005
            tc.verifyEqual(c.lhat, 0.5*(g'*((s*H)\g))/J0, 'RelTol', 0.2);
        end

        function treeRiskIndicators(tc)
            % treeRisk: unique minimum (gap Inf); the corner phases of the
            % synthetic cell differ by 0.4*0.5 rad + the psi0 term, so a
            % 5 deg threshold flags and the default 30 deg does not; small
            % Theta is always flagged
            T = syntheticTree(); rho = T.rho(3);
            r = treeRisk(T, 0.3, 0.4, rho, []);
            tc.verifyEqual(r.gap12, Inf);
            tc.verifyGreaterThan(r.phaseSpread, 5); tc.verifyLessThan(r.phaseSpread, 30);
            tc.verifyFalse(r.flag);
            thr = r.thr; thr.phase = 5;
            tc.verifyTrue(treeRisk(T, 0.3, 0.4, rho, [], thr).flag);
            tc.verifyTrue(treeRisk(T, deg2rad(2), 0.4, rho, []).flag);
        end

        function certificateIndefiniteFitDescends(tc)
            % an indefinite fit still gives a descent step (g' dx < 0)
            dp = [-4 -2 0 2 4]; dc = [-0.02 -0.01 0 0.01 0.02];
            [A, B] = ndgrid(dp, dc); Jg = 500 - 0.05*A.^2 + 2000*B.^2;
            c = lossCertificate(dp, dc, Jg, [0.5; -10], 560, 500);
            tc.verifyFalse(c.pd);
            tc.verifyLessThan([0.5 -10]*c.dx, 0);
            tc.verifyGreaterThan(c.lhat, 0);
        end
    end
end

function T = syntheticTree()
% 2 x 2 cells over Theta [0, 1], psi0 [0, pi]; landscapes 2 - cos(dphi - a)
T.rho = 2.^(-2:2); T.dphi = -pi + (0:35)*2*pi/36; T.thetaRange = [0 1];
T.map = containers.Map('KeyType', 'char', 'ValueType', 'double');
T.nodes = struct('Theta', {}, 'psi0', {}, 'J', {}, 'chi', {}, 'dphiOpt', {}, 'chiOpt', {}, 'd5', {});
th = [0 0.5 1]; ps = [0 pi/2];
for a = th
    for b = ps
        J = zeros(5, 36); C = J;
        for i = 1:5
            J(i, :) = 2 - cos(T.dphi - (0.4*a + 0.2*sin(2*b) + 0.05*i));
            C(i, :) = 0.05 + 0.01*a + 0.001*i;
        end
        T.nodes(end + 1) = struct('Theta', a, 'psi0', b, 'J', J, 'chi', C, 'dphiOpt', zeros(1, 5), 'chiOpt', zeros(1, 5), ...
            'd5', lutB0Node(T.rho).*(1 + T.rho));   % |delta_5|/B0 = 1 + rho
        [~, key] = treeKey(T, a, b); T.map(key) = numel(T.nodes);
    end
end
T.L = [0 0.5 0 pi/2; 0.5 1 0 pi/2; 0 0.5 pi/2 pi; 0.5 1 pi/2 pi];
end
