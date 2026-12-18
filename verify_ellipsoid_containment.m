% verify_ellipsoid_containment - Runs the proposed ellipsoidal heuristic
%    (cmz2mz_ellipsoidHeu) and the lifting approach (liftConMatZonotope),
%    and verifies whether simulated trajectories of the true system are
%    contained in the computed reachable sets at every step.
%
%------------- BEGIN CODE --------------
clear all
maxNumCompThreads(1);
rand('seed', 2);

%% Configuration
totalsteps    = 3;       % number of reachability steps to propagate & verify
redFact_ellip = 500;     % Girard reduction order cap (ellipsoidal heuristic)
redFact_lift  = 100;     % Girard reduction order cap (lifting approach)
numTestTraj   = 200;     % number of random trajectories to test
fracExtreme   = 0.5;     % fraction of trajectories sampled from extreme points
containTol    = 1e-8;    % containment tolerance for CORA's contains()
plotResults   = true;    % set false to skip 2D visualization

%% System dynamics
dim_x = 5;
A = [-1 -4 0 0 0; 4 -1 0 0 0; 0 0 -3 1 0; 0 0 -1 -3 0; 0 0 0 0 -2];
B_ss = ones(5, 1);
C = [1, 0, 0, 0, 0];
D = 0;

sys_c = ss(A, B_ss, C, D);
samplingtime = 0.05;
sys_d = c2d(sys_c, samplingtime);

%% Initial set, input, and noise
initpoints   = 10;
steps        = 3;
totalsamples = initpoints * steps;

X0 = zonotope(ones(dim_x, 1), 0.1 * diag(ones(dim_x, 1)));
U  = zonotope(10, 0.25);
W  = zonotope(zeros(dim_x, 1), 0.005 * diag([1; 1.1; 1.3; 1; 1.5]));

% Noise matrix zonotope generators GW
GW = cell(1, size(W.G, 2) * totalsamples);
index = 1;
for i = 1:size(W.G, 2)
    vec = W.G(:, i);
    GW{index} = [vec, zeros(dim_x, totalsamples - 1)];
    for j = 1:totalsamples - 1
        GW{j + index} = [GW{index + j - 1}(:, 2:end), GW{index + j - 1}(:, 1)];
    end
    index = j + index + 1;
end

%% Collect noisy data trajectories
u = zeros(1, totalsamples);
for i = 1:totalsamples
    u(i) = randPoint(U);
end

x = zeros(initpoints * dim_x, steps + 1);
utraj = zeros(initpoints * dim_x, steps);
index = 1;
for j = 1:dim_x:initpoints * dim_x
    x(j:j + dim_x - 1, 1) = randPoint(X0);
    for i = 1:steps
        utraj(j, i) = u(index);
        x(j:j + dim_x - 1, i + 1) = sys_d.A * x(j:j + dim_x - 1, i) + sys_d.B * u(index) + randPoint(W);
        index = index + 1;
    end
end

x_meas_vec_0 = zeros(dim_x, totalsamples);
x_meas_vec_1 = zeros(dim_x, totalsamples);
u_mean_vec_0 = zeros(1, totalsamples);
index_0 = 1;
index_1 = 1;
for j = 1:dim_x:initpoints * dim_x
    for i = 2:steps + 1
        x_meas_vec_1(:, index_1) = x(j:j + dim_x - 1, i);
        index_1 = index_1 + 1;
    end
    for i = 1:steps
        u_mean_vec_0(:, index_0) = utraj(j, i);
        x_meas_vec_0(:, index_0) = x(j:j + dim_x - 1, i);
        index_0 = index_0 + 1;
    end
end

U_full = u_mean_vec_0(:, 1:totalsamples);
X_0T   = x_meas_vec_0(:, 1:totalsamples);
X_1T   = x_meas_vec_1(:, 1:totalsamples);

%% Build CMZ model set N_sigma and ellipsoidal heuristic approximation P_sigma
basis = null([X_0T; U_full]);
Acon = cell(1, length(GW));
for i = 1:length(GW)
    Acon{i} = GW{i} * basis;
end
Bcon = X_1T * basis;

Wconmat = conMatZonotope(zeros(dim_x, totalsamples), cat(3, GW{:}), Acon, Bcon);
X1W_cen = X_1T - Wconmat.C;
X1W_cmz = conMatZonotope(X1W_cen, -Wconmat.G, Wconmat.A, Wconmat.B);
AB_cmz  = X1W_cmz * pinv([X_0T; U_full]);

%% Build model sets: Ellipsoidal Heuristic (P_sigma) and Lifting
tBuild = tic;
AB_new = cmz2mz_ellipsoidHeu(AB_cmz);
fprintf('Built P_sigma (cmz2mz_ellipsoidHeu) in %.3f s | gens: %d\n', toc(tBuild), numgens(AB_new));

tBuild = tic;
AB_lift = liftConMatZonotope(AB_cmz.C, AB_cmz.G, AB_cmz.A, AB_cmz.B);
fprintf('Built Lifting (liftConMatZonotope)  in %.3f s | gens: %d\n', toc(tBuild), numgens(AB_lift));

methodNames = {'Ellipsoidal heuristic', 'Lifting'};
AB_models   = {AB_new, AB_lift};
red_orders  = [redFact_ellip, redFact_lift];
plotColors  = {'b', 'm'};
numMethods  = length(methodNames);

%% Propagate reachable sets for both approaches
X_reach = cell(totalsteps + 1, numMethods);
for m = 1:numMethods
    X_reach{1, m} = X0;
    fprintf('\nPropagating %s (redFact = %d):\n', methodNames{m}, red_orders(m));
    for k = 1:totalsteps
        tStep = tic;
        S = AB_models{m} * cartProd(X_reach{k, m}, U) + W;
        S = reduce(S, 'girard', red_orders(m));
        X_reach{k + 1, m} = S;
        nG = size(S.G, 2);
        nC = 0;
        if isprop(S, 'A'), nC = size(S.A, 1); end
        fprintf('  Step %d / %d | gens: %5d | cons: %5d | order: %6.2f | %.4f s\n', ...
            k, totalsteps, nG, nC, nG / dim_x, toc(tStep));
    end
end

%% Simulate test trajectories of the true system
nExt = round(numTestTraj * fracExtreme);
nStd = numTestTraj - nExt;

X_sim = zeros(dim_x, numTestTraj, totalsteps + 1);
X_sim(:, 1:nStd, 1)     = randPoint(X0, nStd, 'standard');
X_sim(:, nStd+1:end, 1) = randPoint(X0, nExt, 'extreme');

for k = 1:totalsteps
    u_k = [randPoint(U, nStd, 'standard'), randPoint(U, nExt, 'extreme')];
    w_k = [randPoint(W, nStd, 'standard'), randPoint(W, nExt, 'extreme')];
    X_sim(:, :, k + 1) = sys_d.A * X_sim(:, :, k) + sys_d.B * u_k + w_k;
end

%% Check containment of all simulated trajectories at every step
containedMask = false(totalsteps, numTestTraj, numMethods);
for m = 1:numMethods
    fprintf('\nContainment check - %s (%d trajectories: %d standard, %d extreme):\n', ...
        methodNames{m}, numTestTraj, nStd, nExt);
    allContained = true;
    for k = 1:totalsteps
        pts = X_sim(:, :, k + 1);
        inSet = contains(X_reach{k + 1, m}, pts, 'exact', containTol);
        containedMask(k, :, m) = inSet(:).';
        nIn = sum(inSet);
        if nIn < numTestTraj
            allContained = false;
        end
        fprintf('  Step %d / %d | contained: %4d / %4d (%6.2f%%)\n', ...
            k, totalsteps, nIn, numTestTraj, 100 * nIn / numTestTraj);
    end
    if allContained
        fprintf('RESULT (%s): ALL simulated trajectories are contained.\n', methodNames{m});
    else
        fprintf('RESULT (%s): WARNING - some simulated trajectories were NOT contained!\n', methodNames{m});
    end
end

%% Optional 2D visualization (x_1 vs x_2)
if plotResults
    dims = [1 2];
    figure('Renderer', 'painters', 'Position', [100 100 700 700]);
    hold on; box on;
    hX0 = plot(X0, dims, 'k-', 'LineWidth', 2);
    hMethods = gobjects(1, numMethods);
    for m = 1:numMethods
        for k = 1:totalsteps
            hMethods(m) = plot(X_reach{k + 1, m}, dims, plotColors{m}, 'Filled', false, 'LineWidth', 1.2);
        end
    end
    for k = 1:totalsteps
        pts = X_sim(dims, :, k + 1);
        inAll = all(containedMask(k, :, :), 3);
        hIn = plot(pts(1, inAll), pts(2, inAll), 'g.', 'MarkerSize', 8);
        if any(~inAll)
            plot(pts(1, ~inAll), pts(2, ~inAll), 'rx', 'MarkerSize', 8, 'LineWidth', 1.5);
        end
    end
    xlabel('x_1'); ylabel('x_2');
    legend([hX0, hMethods, hIn], [{'Initial set $\mathcal{X}_0$'}, methodNames, {'Simulated trajectories'}], ...
        'Interpreter', 'latex', 'Location', 'best');
end

%------------- END OF CODE --------------
