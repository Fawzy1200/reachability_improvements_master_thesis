% verify_coeff_approx_containment - Loads saved coefficient-space
%    approximation matrix zonotopes from diag_var_30_start_rescale_final.mat,
%    verifies that the saved workspace matches the coeff_approx_compare.m
%    experimental setting, propagates reachable sets for all five methods,
%    and checks whether simulated trajectories of the true system are
%    contained in the reachable sets at every step.
%
%------------- BEGIN CODE --------------
clear all
maxNumCompThreads(1);
rand('seed', 2);

%% Configuration
matFile      = fullfile('..', 'diag_var_30_start_rescale_final.mat');
numTestTraj  = 200;     % number of random trajectories to test
fracExtreme  = 0.5;     % fraction of trajectories sampled from extreme points
containTol   = 1e-8;    % containment tolerance for CORA's contains()
plotResults  = true;    % set false to skip 2D visualization

%% Load saved workspace
if ~isfile(matFile)
    matFile = 'd:\Study\Control systems\Dr. Amr Alanwar stuff\diag_var_30_start_rescale_final.mat';
end
S = load(matFile);

sys_d           = S.sys_d;
X0              = S.X0;
U               = S.U;
W               = S.W;
methods         = S.methods;
AB_coeff_approx = S.AB_coeff_approx;
totalsteps      = S.totalsteps;
redFact         = S.redFact;
dim_x           = dim(X0);
numMethods      = length(methods);

%% Verify saved workspace matches coeff_approx_compare.m setting
A_ref = [-1 -4 0 0 0; 4 -1 0 0 0; 0 0 -3 1 0; 0 0 -1 -3 0; 0 0 0 0 -2];
B_ref = ones(5, 1);
sys_ref = c2d(ss(A_ref, B_ref, [1 0 0 0 0], 0), 0.05);
X0_ref  = zonotope(ones(5, 1), 0.1 * diag(ones(5, 1)));
U_ref   = zonotope(10, 0.25);
W_ref   = zonotope(zeros(5, 1), 0.005 * diag([1; 1.1; 1.3; 1; 1.5]));

tolRef = 1e-12;
okA  = max(abs(sys_d.A(:) - sys_ref.A(:))) < tolRef;
okB  = max(abs(sys_d.B(:) - sys_ref.B(:))) < tolRef;
okX0 = max(abs(X0.c - X0_ref.c)) < tolRef && max(abs(X0.G(:) - X0_ref.G(:))) < tolRef;
okU  = abs(U.c - U_ref.c) < tolRef && abs(U.G - U_ref.G) < tolRef;
okW  = max(abs(W.c - W_ref.c)) < tolRef && max(abs(W.G(:) - W_ref.G(:))) < tolRef;
okT  = isfield(S, 'totalsamples') && S.totalsamples == 30;

fprintf('Workspace setting check (%s):\n', matFile);
fprintf('  sys_d.A match : %d | sys_d.B match : %d\n', okA, okB);
fprintf('  X0 match      : %d | U match       : %d | W match : %d\n', okX0, okU, okW);
fprintf('  totalsamples  : %d (match: %d) | totalsteps: %d | redFact: %d\n', ...
    S.totalsamples, okT, totalsteps, redFact);
if okA && okB && okX0 && okU && okW && okT
    fprintf('  => Saved workspace matches coeff_approx_compare.m setting EXACTLY.\n');
else
    fprintf('  => WARNING: Saved workspace differs from coeff_approx_compare.m setting!\n');
end

%% Propagate reachable sets from saved AB_coeff_approx{1..numMethods}
X_reach = cell(totalsteps + 1, numMethods);
for m = 1:numMethods
    X_reach{1, m} = X0;
    fprintf('\nPropagating %s (model gens: %d, redFact = %d):\n', ...
        methods{m}, numgens(AB_coeff_approx{m}), redFact);
    for k = 1:totalsteps
        tStep = tic;
        R = AB_coeff_approx{m} * cartProd(X_reach{k, m}, U) + W;
        R = reduce(R, 'girard', redFact);
        X_reach{k + 1, m} = R;
        nG = size(R.G, 2);
        fprintf('  Step %d / %d | gens: %5d | order: %6.2f | %.4f s\n', ...
            k, totalsteps, nG, nG / dim_x, toc(tStep));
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
allPassOverall = true;
for m = 1:numMethods
    fprintf('\nContainment check - %s (%d trajectories: %d standard, %d extreme):\n', ...
        methods{m}, numTestTraj, nStd, nExt);
    allContained = true;
    for k = 1:totalsteps
        pts = X_sim(:, :, k + 1);
        inSet = contains(X_reach{k + 1, m}, pts, 'exact', containTol);
        containedMask(k, :, m) = inSet(:).';
        nIn = sum(inSet);
        if nIn < numTestTraj
            allContained = false;
            allPassOverall = false;
        end
        fprintf('  Step %d / %d | contained: %4d / %4d (%6.2f%%)\n', ...
            k, totalsteps, nIn, numTestTraj, 100 * nIn / numTestTraj);
    end
    if allContained
        fprintf('RESULT (%s): ALL simulated trajectories are contained.\n', methods{m});
    else
        fprintf('RESULT (%s): WARNING - some simulated trajectories were NOT contained!\n', methods{m});
    end
end

if allPassOverall
    fprintf('\nOVERALL RESULT: ALL 5 methods passed 100%% trajectory containment.\n');
else
    fprintf('\nOVERALL RESULT: WARNING - one or more methods had uncontained trajectories!\n');
end

%% Optional 2D visualization (x_1 vs x_2)
if plotResults
    dims = [1 2];
    colors = {'r', 'b', 'g', 'm', 'c'};
    figure('Renderer', 'painters', 'Position', [100 100 750 750]);
    hold on; box on;
    hX0 = plot(X0, dims, 'k-', 'LineWidth', 2);
    hMethods = gobjects(1, numMethods);
    for m = 1:numMethods
        c = colors{mod(m - 1, length(colors)) + 1};
        for k = 1:totalsteps
            hMethods(m) = plot(X_reach{k + 1, m}, dims, c, 'Filled', false, 'LineWidth', 1.2);
        end
    end
    for k = 1:totalsteps
        pts = X_sim(dims, :, k + 1);
        inAll = all(containedMask(k, :, :), 3);
        hIn = plot(pts(1, inAll), pts(2, inAll), 'k.', 'MarkerSize', 6);
        if any(~inAll)
            plot(pts(1, ~inAll), pts(2, ~inAll), 'rx', 'MarkerSize', 8, 'LineWidth', 1.5);
        end
    end
    xlabel('x_1'); ylabel('x_2');
    legend([hX0, hMethods, hIn], [{'Initial set $\mathcal{X}_0$'}, methods, {'Simulated trajectories'}], ...
        'Interpreter', 'latex', 'Location', 'best');
end

%------------- END OF CODE --------------
