% Multi-start run of the "Interval hull opt." approach from coeff_approx_compare.m
% Same problem (data generation, projected polytope A_proj*xi <= b_proj),
% but the Riemannian optimization over rotations is started from several initial guesses.
% Requires: CORA, Gurobi, Manopt.

%------------- BEGIN CODE --------------
clear all
rand('seed',2);
maxNumCompThreads(1);

%% ---- Number of initial guesses ----
num_random_starts = 20;   % random rotations (in addition to the deterministic ones)

%% ---- system dynamics (identical to coeff_approx_compare.m) ----
dim_x = 5;
A = [-1 -4 0 0 0; 4 -1 0 0 0; 0 0 -3 1 0; 0 0 -1 -3 0; 0 0 0 0 -2];
B_ss = ones(5,1);
C = [1,0,0,0,0];
D = 0;
sys_c = ss(A,B_ss,C,D);
samplingtime = 0.05;
sys_d = c2d(sys_c,samplingtime);

initpoints = 10;
steps = 3;
totalsamples = initpoints*steps;

X0 = zonotope(ones(dim_x,1),0.1*diag(ones(dim_x,1)));
U = zonotope(10,0.25);
W = zonotope(zeros(dim_x,1),0.005*diag([1; 1.1; 1.3; 1; 1.5]));

GW = {};
index = 1;
for i = 1:size(W.G,2)
    vec = W.G(:, i);
    GW{index} = [vec, zeros(dim_x,totalsamples-1)];
    for j = 1:totalsamples-1
        GW{j+index} = [GW{index+j-1}(:,2:end) GW{index+j-1}(:,1)];
    end
    index = j+index+1;
end

for i = 1:totalsamples
    u(i) = randPoint(U);
end

index = 1;
for j = 1:dim_x:initpoints*dim_x
    x(j:j+dim_x-1,1) = randPoint(X0);
    for i = 1:steps
        utraj(j,i) = u(index);
        x(j:j+dim_x-1,i+1) = sys_d.A*x(j:j+dim_x-1,i) + sys_d.B*u(index) + randPoint(W);
        index = index+1;
    end
end

index_0 = 1;
index_1 = 1;
for j = 1:dim_x:initpoints*dim_x
    for i = 2:steps+1
        x_meas_vec_1(:,index_1) = x(j:j+dim_x-1,i);
        index_1 = index_1 +1;
    end
    for i = 1:steps
        u_mean_vec_0(:,index_0) = utraj(j,i);
        x_meas_vec_0(:,index_0) = x(j:j+dim_x-1,i);
        index_0 = index_0 +1;
    end
end

U_full = u_mean_vec_0(:,1:totalsamples);
X_0T = x_meas_vec_0(:,1:totalsamples);
X_1T = x_meas_vec_1(:,1:totalsamples);

basis = null([X_0T;U_full]);
for i = 1:length(GW)
    Acon{i} = GW{i}*basis;
end
Bcon = (X_1T-zeros(dim_x,totalsamples))*basis;
Wconmat = conMatZonotope(zeros(dim_x,totalsamples),GW,Acon,Bcon);

X1W_cen = X_1T - Wconmat.center;
X1W_cmz = conMatZonotope(X1W_cen,-Wconmat.generator,Wconmat.A,Wconmat.B);
AB_cmz = X1W_cmz * pinv([X_0T;U_full]);

A_hat = zeros(numel(AB_cmz.A{1}), length(AB_cmz.A));
for i = 1:length(AB_cmz.A)
    A_hat(:, i) = AB_cmz.A{1, i}(:);
end
b_hat = AB_cmz.B(:);

%% ---- Projected polytope ----
basis = null(A_hat);
gamma = size(basis, 2);
gen_no = size(A_hat, 2);
particular = pinv(A_hat) * b_hat;
A_box = [eye(gen_no);-eye(gen_no)];
b_box = ones(2*gen_no,1);
A_proj = A_box*basis;
b_proj = b_box - A_box*particular;

%% ---- Gurobi model for the optimization ----
model = struct();
model.A = sparse(A_proj);
model.rhs = b_proj;
model.sense = '<';
model.modelsense = 'min';
model.lb = -inf(size(A_proj, 2), 1);

params = struct();
params.OutputFlag = 0;
params.Method = 1;
params.FeasibilityTol = 1e-4;
params.Threads = 1;

problem.M = rotationsfactory(gamma);
problem.cost = @(R, store) bounding_box_cost(R, store, model, params);
problem.egrad = @(R, store) bounding_box_egrad(R, store, model, params);
manopt_options.verbosity = 0;
manopt_options.maxiter = 100;
manopt_options.tolcost = 1e-4;

%% ---- Initial guesses ----
init_names = {};
init_R = {};

% 1) Identity (axis-aligned box)
init_names{end+1} = 'Identity';
init_R{end+1} = eye(gamma);

% 2) Heuristic rotation (eigenvectors of inner ellipsoid), as in 'Interval hull heu.'
Q = polytope(A_proj, b_proj).ellipsoid('inner').Q;
[P, Lambda] = eig(Q);
[~, sortIdx] = sort(diag(Lambda), 'descend');
P = P(:, sortIdx);
if det(P) < 0
    P(:, 1) = -P(:, 1);
end
init_names{end+1} = 'Heuristic';
init_R{end+1} = P;

% 3) Random rotations
Mfac = rotationsfactory(gamma);
for k = 1:num_random_starts
    init_names{end+1} = sprintf('Random %d', k);
    init_R{end+1} = Mfac.rand();
end

%% ---- Run optimization from each guess ----
num_starts = numel(init_R);
final_logvol = zeros(num_starts, 1);
init_logvol = zeros(num_starts, 1);
run_time = zeros(num_starts, 1);
iters = zeros(num_starts, 1);
R_final = cell(num_starts, 1);

for s = 1:num_starts
    fprintf('Start %d/%d: %s\n', s, num_starts, init_names{s});
    init_logvol(s) = problem.cost(init_R{s}, struct());
    tic();
    [R_opt, cost_opt, info] = rlbfgs(problem, init_R{s}, manopt_options);
    run_time(s) = toc();
    R_final{s} = R_opt;
    final_logvol(s) = cost_opt;   % = log volume of the rotated bounding box
    iters(s) = numel(info);
    fprintf('  log-vol: %.4f -> %.4f (%d iters, %.2f s)\n', init_logvol(s), cost_opt, iters(s), run_time(s));
end

%% ---- Summary ----
[best_cost, best_idx] = min(final_logvol);
fprintf('\n%-14s %12s %12s %8s %10s\n', 'Start', 'init logvol', 'final logvol', 'iters', 'time[s]');
for s = 1:num_starts
    fprintf('%-14s %12.4f %12.4f %8d %10.2f\n', init_names{s}, init_logvol(s), final_logvol(s), iters(s), run_time(s));
end
fprintf('\nBest: %s (log-vol %.4f, v^(1/n) %.6g)\n', init_names{best_idx}, best_cost, exp(best_cost / gamma));
fprintf('Spread of final log-vol: min %.4f, max %.4f, std %.4g\n', min(final_logvol), max(final_logvol), std(final_logvol));

% Final zonotope from the best rotation.
R_best = R_final{best_idx};
A_rot = A_proj * R_best;
model_box = model;
model_box.A = sparse(A_rot);
min_bb = zeros(gamma, 1);
max_bb = zeros(gamma, 1);
mask = zeros(1, gamma);
for i = 1:gamma
    mask(1, i) = 1;
    model_box.obj = mask;
    result = gurobi(model_box, params);
    min_bb(i) = result.objval;
    mask(1, i) = -1;
    model_box.obj = mask;
    result = gurobi(model_box, params);
    max_bb(i) = -result.objval;
    mask(1, i) = 0;
end
Zxi_best = R_best * zonotope(interval(min_bb, max_bb));
Zbeta_best = zonotope(particular + basis * Zxi_best.c, basis * Zxi_best.G);

figure; hold on; box on;
bar(final_logvol);
set(gca, 'XTick', 1:num_starts, 'XTickLabel', init_names, 'XTickLabelRotation', 45);
ylabel('final log-volume');
title('Interval hull opt.: effect of initial guess');

%% ---- Local functions ----
function [cost, store] = bounding_box_cost(R, store, model, params)
    d = size(R, 2);
    if ~isfield(store, 'L_i')
        store.L_i = zeros(d, 1);
        store.x_upper = zeros(size(model.A, 2), d);
        store.x_lower = zeros(size(model.A, 2), d);
        for i = 1:d
            r_i = R(:, i);
            model.obj = -r_i;
            res_up = gurobi(model, params);
            store.x_upper(:, i) = res_up.x;
            model.obj = r_i;
            res_low = gurobi(model, params);
            store.x_lower(:, i) = res_low.x;
            store.L_i(i) = -res_up.objval - res_low.objval;
        end
    end
    cost = sum(log(store.L_i));
end

function [egrad, store] = bounding_box_egrad(R, store, model, params)
    d = size(R, 2);
    egrad = zeros(d, d);
    if ~isfield(store, 'L_i')
        [~, store] = bounding_box_cost(R, store, model, params);
    end
    for i = 1:d
        egrad(:, i) = (1 / store.L_i(i)) * (store.x_upper(:, i) - store.x_lower(:, i));
    end
end
%------------- END OF CODE --------------
