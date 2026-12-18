% verify_ellipsoid_side_info_containment - Runs only the proposed
%    ellipsoidal heuristic (cmz2mz_ellipsoidHeu) with side information
%    (AB_cmz_side) and verifies whether simulated trajectories of the true
%    system are contained in the computed reachable sets at every step.
%
%------------- BEGIN CODE --------------
clear all
maxNumCompThreads(1);
rand('seed', 2);

%% Configuration
totalsteps   = 3;       % number of reachability steps to propagate & verify
redFact      = 500;     % Girard reduction order cap
rfac         = 0.005;   % off-diagonal decoupling bound in R
numTestTraj  = 200;     % number of random trajectories to test
fracExtreme  = 0.5;     % fraction of trajectories sampled from extreme points
containTol   = 1e-8;    % containment tolerance for CORA's contains()
plotResults  = true;    % set false to skip 2D visualization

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

%% Build CMZ model set N_sigma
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

%% Incorporate side information -> N_s (AB_cmz_side)
Y = zeros(5, 6);
Q = eye(5);
R = [ 1     1       rfac    rfac    rfac    1 ; ...
      1     1       rfac    rfac    rfac    1 ; ...
      rfac  rfac    1       1       rfac    1 ; ...
      rfac  rfac    1       1       rfac    1 ; ...
      rfac  rfac    rfac    rfac    1       1 ];

RList = cell(1, 30);
index = 1;
for i = 1:5
    for j = 1:6
        RList{index} = zeros(5, 6);
        RList{index}(i, j) = R(i, j);
        index = index + 1;
    end
end

num_AB_gens = numgens(AB_cmz);
AB_cmz_new_A = cell(1, num_AB_gens + length(RList));
for i = 1:num_AB_gens
    Aside_i = Q * AB_cmz.G(:, :, i);
    [row_side, col_side] = size(Aside_i);
    [row_A, col_A] = size(AB_cmz.A{i});
    AB_cmz_new_A{i} = [AB_cmz.A{i}; Aside_i, zeros(row_side, col_A - col_side)];
end

AB_cmz_gen_new = cat(3, AB_cmz.G, zeros(size(AB_cmz.C, 1), size(AB_cmz.C, 2), length(RList)));
for i = 1:length(RList)
    AB_cmz_new_A{num_AB_gens + i} = [zeros(row_A, col_A); -RList{i}, zeros(row_side, col_A - col_side)];
end

Bside = Y - Q * AB_cmz.C;
AB_cmz_new_B = [AB_cmz.B; Bside, zeros(row_side, col_A - col_side)];
AB_cmz_side  = conMatZonotope(AB_cmz.C, AB_cmz_gen_new, AB_cmz_new_A, AB_cmz_new_B);

%% Build ellipsoidal heuristic approximation P_s
tBuild = tic;
AB_new = cmz2mz_ellipsoidHeu(AB_cmz_side);
fprintf('Built P_s (cmz2mz_ellipsoidHeu with side info) in %.3f s | gens: %d\n', ...
    toc(tBuild), numgens(AB_new));

%% Propagate reachable sets using P_s
X_reach = cell(totalsteps + 1, 1);
X_reach{1} = X0;
for k = 1:totalsteps
    tStep = tic;
    X_reach{k + 1} = AB_new * cartProd(X_reach{k}, U) + W;
    X_reach{k + 1} = reduce(X_reach{k + 1}, 'girard', redFact);
    fprintf('  Step %d / %d | gens: %5d | order: %6.2f | %.4f s\n', ...
        k, totalsteps, size(X_reach{k + 1}.G, 2), size(X_reach{k + 1}.G, 2) / dim_x, toc(tStep));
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
fprintf('\nContainment check - Side info P_s (%d trajectories: %d standard, %d extreme):\n', ...
    numTestTraj, nStd, nExt);

allContained = true;
containedMask = false(totalsteps, numTestTraj);
for k = 1:totalsteps
    pts = X_sim(:, :, k + 1);
    inSet = contains(X_reach{k + 1}, pts, 'exact', containTol);
    containedMask(k, :) = inSet(:).';
    nIn = sum(inSet);
    if nIn < numTestTraj
        allContained = false;
    end
    fprintf('  Step %d / %d | contained: %4d / %4d (%6.2f%%)\n', ...
        k, totalsteps, nIn, numTestTraj, 100 * nIn / numTestTraj);
end

if allContained
    fprintf('RESULT: ALL simulated trajectories are contained in the reachable sets.\n');
else
    fprintf('RESULT: WARNING - some simulated trajectories were NOT contained!\n');
end

%% Optional 2D visualization (x_1 vs x_2)
if plotResults
    dims = [1 2];
    figure('Renderer', 'painters', 'Position', [100 100 700 700]);
    hold on; box on;
    hX0 = plot(X0, dims, 'k-', 'LineWidth', 2);
    for k = 1:totalsteps
        hReach = plot(X_reach{k + 1}, dims, 'b', 'Filled', false, 'LineWidth', 1.2);
        pts = X_sim(dims, :, k + 1);
        in = containedMask(k, :);
        hIn = plot(pts(1, in), pts(2, in), 'g.', 'MarkerSize', 8);
        if any(~in)
            plot(pts(1, ~in), pts(2, ~in), 'rx', 'MarkerSize', 8, 'LineWidth', 1.5);
        end
    end
    xlabel('x_1'); ylabel('x_2');
    legend([hX0, hReach, hIn], {'Initial set $\mathcal{X}_0$', ...
        'Reachable set ($\mathcal{P}_s$)', 'Simulated trajectories'}, ...
        'Interpreter', 'latex', 'Location', 'best');
end

%------------- END OF CODE --------------
