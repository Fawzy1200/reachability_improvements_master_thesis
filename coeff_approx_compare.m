% References:
%    [1] Amr Alanwar, Anne Koch, Frank Allgöwer,Karl Henrik Johansson
%   "Data-Driven Reachability Analysis from Noisy Data"
%    [2] TODO
% Author:       Abdullah Fawzy
% Written:      14-October-2025
% Last update:  14-October-2025 
% Last revision:---

%------------- BEGIN CODE --------------
clear all
% close all
clock

rand('seed',2);
maxNumCompThreads(1);
%% system dynamics

dim_x = 5;
A = [-1 -4 0 0 0; 4 -1 0 0 0; 0 0 -3 1 0; 0 0 -1 -3 0; 0 0 0 0 -2];
B_ss = ones(5,1);
C = [1,0,0,0,0];
D = 0;
% define continuous time system
sys_c = ss(A,B_ss,C,D);
% convert to discrete system
samplingtime = 0.05;
sys_d = c2d(sys_c,samplingtime);

% number of trajectories
initpoints = 10;
% number of step per trajectory
steps = 3;

% total number of data points
totalsamples = initpoints*steps;
%% initial set and input

X0 = zonotope(ones(dim_x,1),0.1*diag(ones(dim_x,1)));
U = zonotope(10,0.25);

%noise zontope W.
W = zonotope(zeros(dim_x,1),0.005*diag([1; 1.1; 1.3; 1; 1.5]));
% W = zonotope(zeros(dim_x,1),0.005*ones(dim_x,1));
GW={};
index=1;
for i=1:size(W.G,2) % iterate over generators of W.
    vec=W.G(:, i); % Add one since W.Z has the first column for the center.
    GW{index} = [ vec,zeros(dim_x,totalsamples-1)];
    for j=1:totalsamples-1
        GW{j+index}= [GW{index+j-1}(:,2:end) GW{index+j-1}(:,1)]; % Cyclic shift the columns.
    end
    index = j+index+1;
end


% randomly choose constant inputs for each step / sampling time
for i=1:totalsamples
    u(i) = randPoint(U);
end

%  simulate the discrete system starting from rand point inside X0
index=1;
for j=1:dim_x:initpoints*dim_x
    x(j:j+dim_x-1,1) = randPoint(X0);
    for i=1:steps
        utraj(j,i) = u(index);
        x(j:j+dim_x-1,i+1) = sys_d.A*x(j:j+dim_x-1,i) + sys_d.B*u(index) + randPoint(W);      
        index=index+1;
    end
end



index_0 =1;
index_1 =1;
for j=1:dim_x:initpoints*dim_x
    for i=2:steps+1
        x_meas_vec_1(:,index_1) = x(j:j+dim_x-1,i);
        index_1 = index_1 +1;
    end
    for i=1:steps
        u_mean_vec_0(:,index_0) = utraj(j,i);
        x_meas_vec_0(:,index_0) = x(j:j+dim_x-1,i);
        index_0 = index_0 +1;
    end
end

%U_-
U_full = u_mean_vec_0(:,1:totalsamples); %same as u 
%X_-
X_0T = x_meas_vec_0(:,1:totalsamples);
%X_+
X_1T = x_meas_vec_1(:,1:totalsamples);


%compute A_Nw and B_Nw
basis=null([X_0T;U_full]);
for i=1:length(GW)
    Acon{i}=GW{i}*basis;
end
%Remember that C_M_w is zeros.
Bcon = (X_1T-zeros(dim_x,totalsamples))*basis;
%N_w
Wconmat = conMatZonotope(zeros(dim_x,totalsamples),GW,Acon,Bcon);

% plot simulated trajectory
figure;
subplot(1,2,1); hold on; box on; plot(x(1,:),x(2,:),'b'); xlabel('x_1'); ylabel('x_2');
subplot(1,2,2); hold on; box on; plot(x(3,:),x(4,:),'b'); xlabel('x_3'); ylabel('x_4');
close;


X1W_cen =  X_1T - Wconmat.center;
X1W_cmz = conMatZonotope(X1W_cen,-Wconmat.generator,Wconmat.A,Wconmat.B);
X1W = matZonotope(X1W_cen,Wconmat.generator);

%compute N_sigma
AB_cmz = X1W_cmz * pinv([X_0T;U_full]);
%compute M_sigma
AB = X1W * pinv([X_0T;U_full]);

% AB_kron = kronConMatZonotope(AB_cmz.center, AB_cmz.generator, AB_cmz.A, AB_cmz.B);
% AB_lifting = liftConMatZonotope(AB_cmz.center, AB_cmz.generator, AB_cmz.A, AB_cmz.B);

A_hat = zeros(numel(AB_cmz.A{1}), length(AB_cmz.A));
for i = 1:length(AB_cmz.A)
    A_hat(:, i) = AB_cmz.A{1, i}(:);
end
b_hat = AB_cmz.B(:);

disp('Over-approximating the coefficient space...');
% Create bounding polytope.
basis = null(A_hat);
gamma = size(basis, 2); % nullity.
gen_no = size(A_hat, 2);
particular = pinv(A_hat) * b_hat;
A_box = [eye(gen_no);-eye(gen_no)];
b_box = ones(2*gen_no,1);
A_proj = A_box*basis;
b_proj = b_box - A_box*particular;
coeff_zono = cell(0);
coeff_zono_proj = cell(0);
methods = cell(0);

% disp('Calculating the V-rep of the coefficient space polytope...');
% V = polytope(A_proj, b_proj).vertices_('cdd');
% size(V)
% 
% disp('Approximation using Vertices...');
% methods{end+1} = 'Vertices';
% Zxi = zonotope.enclosePoints(V, 'stursberg').compact();
% coeff_zono_proj{end+1} = Zxi;
% Zbeta_center = particular + basis * Zxi.c;
% Zbeta_gens   = basis * Zxi.G;
% coeff_zono{end+1} = zonotope(Zbeta_center, Zbeta_gens).compact();
% fprintf('Coefficient zonotope has: %d generators.\n', size(coeff_zono{end}.G, 2));

disp('Approximation using an Interval Hull...');
methods{end+1} = 'Interval Hull';
tic();
options = optimoptions('linprog', 'Display', 'none', 'Algorithm','dual-simplex');  % turn off output
% calculate a bounding box for the constrained zonotope and convert it to a zonotope
min_bb = zeros(gamma, 1);
max_bb = zeros(gamma, 1);
mask = zeros(1, gamma);

model_base = struct();
model_base.A = sparse(A_proj);             % CRITICAL: Must be sparse
model_base.rhs = b_proj;                   % The b vector
model_base.sense = '<';                    % Represents Ax <= b
model_base.modelsense = 'min';             % We are always minimizing
model_base.lb = -inf(size(A_proj, 2), 1);  % CRITICAL: Allows negative coordinates

params_base = struct();
params_base.OutputFlag = 0;                % Turn off console spam (Display: none)
params_base.Method = 1;                    % 1 = Dual Simplex (fastest for this)
params_base.Threads = 1;

for i = 1:gamma
    mask(1, i) = 1;
    model_base.obj = mask;
    result = gurobi(model_base, params_base);
    min_bb(i, 1) = result.objval;
    mask(1, i) = -1;
    model_base.obj = mask;
    result = gurobi(model_base, params_base);
    max_bb(i, 1) = -result.objval;
    mask(1, i) = 0;
end

Zxi = zonotope(interval(min_bb, max_bb));
coeff_zono_proj{end+1} = Zxi;
Zbeta_center = particular + basis * Zxi.c;
Zbeta_gens   = basis * Zxi.G;
coeff_zono{end+1} = zonotope(Zbeta_center, Zbeta_gens);
fprintf('Coefficient zonotope has: %d generators.\n', size(coeff_zono{end}.G, 2));
fprintf('Elapsed time: %d\n', toc());  % This is in milliseconds.
ln_vol = gamma * log(2) + sum(log(svd(Zxi.G)));
fprintf('Volume: %.6e (v^(1/n): %.6g, log10(v): %.2f)\n\n', exp(ln_vol), exp(ln_vol / gamma), ln_vol / log(10));

disp('Approximation using Interval hull with heuristic rotation...');
methods{end+1} = 'Interval hull heu.';
tic();

Q = polytope(A_proj, b_proj).ellipsoid('inner').Q;

[P, Lambda] = eig(Q);
eigenvalues = diag(Lambda);
[~, sortIdx] = sort(eigenvalues, 'descend');
P = P(:, sortIdx); % Reorder the columns of P

if det(P) < 0
    P(:, 1) = -P(:, 1);
end

R_heu = P;

A_rot = A_proj * R_heu;
b_rot = b_proj;

% calculate a bounding box for the constrained zonotope and convert it to a zonotope
min_bb_rot = zeros(gamma, 1);
max_bb_rot = zeros(gamma, 1);
mask = zeros(1, gamma);

model_base.A = sparse(A_rot);
model_base.rhs = b_rot;

for i = 1:gamma
    mask(1, i) = 1;
    model_base.obj = mask;
    result = gurobi(model_base, params_base);
    min_bb_rot(i, 1) = result.objval;
    mask(1, i) = -1;
    model_base.obj = mask;
    result = gurobi(model_base, params_base);
    max_bb_rot(i, 1) = -result.objval;
    mask(1, i) = 0;
end

Zxi = R_heu * zonotope(interval(min_bb_rot, max_bb_rot));
coeff_zono_proj{end+1} = Zxi;
Zbeta_center = particular + basis * Zxi.c;
Zbeta_gens   = basis * Zxi.G;
coeff_zono{end+1} = zonotope(Zbeta_center, Zbeta_gens);
fprintf('Coefficient zonotope has: %d generators.\n', size(coeff_zono{end}.G, 2));
fprintf('Elapsed time: %d\n', toc());
ln_vol = gamma * log(2) + sum(log(svd(Zxi.G)));
fprintf('Volume: %.6e (v^(1/n): %.6g, log10(v): %.2f)\n\n', exp(ln_vol), exp(ln_vol / gamma), ln_vol / log(10));

disp('Approximation using Interval hull with optimized rotation...');
methods{end+1} = 'Interval hull opt.';
tic();

% Setting up Gurobi
model = struct();
model.A = sparse(A_proj);             % CRITICAL: Must be sparse
model.rhs = b_proj;                   % The b vector
model.sense = '<';                    % Represents Ax <= b
model.modelsense = 'min';             % We are always minimizing
model.lb = -inf(size(A_proj, 2), 1);  % CRITICAL: Allows negative coordinates

params = struct();
params.OutputFlag = 0;                % Turn off console spam (Display: none)
params.Method = 1;                    % 1 = Dual Simplex (fastest for this)
params.FeasibilityTol = 1e-4;         % Precision tolerance
params.Threads = 1;

problem.M = rotationsfactory(gamma);
problem.cost = @(R, store) bounding_box_cost(R, store, model, params);
problem.egrad = @(R, store) bounding_box_egrad(R, store, model, params);
manopt_options.verbosity = 2;
% manopt_options.memory = 5;
manopt_options.maxiter = 100;
manopt_options.tolcost = 1e-4;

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

% checkgradient(problem);
% Use Conjugate Gradient, as trust-regions require the Hessian (second derivative)
[R_opt, cost_opt, info] = rlbfgs(problem, [], manopt_options);

A_rot = A_proj * R_opt;
b_rot = b_proj;

% calculate a bounding box for the constrained zonotope and convert it to a zonotope
min_bb_opt = zeros(gamma, 1);
max_bb_opt = zeros(gamma, 1);
mask = zeros(1, gamma);

model_base.A = sparse(A_rot);
model_base.rhs = b_rot;

for i = 1:gamma
    mask(1, i) = 1;
    model_base.obj = mask;
    result = gurobi(model_base, params_base);
    min_bb_opt(i, 1) = result.objval;
    mask(1, i) = -1;
    model_base.obj = mask;
    result = gurobi(model_base, params_base);
    max_bb_opt(i, 1) = -result.objval;
    mask(1, i) = 0;
end

Zxi = R_opt * zonotope(interval(min_bb_opt, max_bb_opt));
coeff_zono_proj{end+1} = Zxi;
Zbeta_center = particular + basis * Zxi.c;
Zbeta_gens   = basis * Zxi.G;
coeff_zono{end+1} = zonotope(Zbeta_center, Zbeta_gens);
fprintf('Coefficient zonotope has: %d generators.\n', size(coeff_zono{end}.G, 2));
fprintf('Elapsed time: %d\n', toc());
ln_vol = gamma * log(2) + sum(log(svd(Zxi.G)));
fprintf('Volume: %.6e (v^(1/n): %.6g, log10(v): %.2f)\n\n', exp(ln_vol), exp(ln_vol / gamma), ln_vol / log(10));

disp('Approximation using constraint reduction methods...');
disp('Conversion from H-rep to conZonotope...');
tic();
% Constructing the equivalent constrained zonotope as in Scott et al. theorem 1.
sigma = zeros(size(b_proj, 1), 1);
for i = 1:size(sigma, 1)
    [temp, ~] = linprog(A_proj(i, :), A_proj, b_proj, [], [], [], [], options);  % TODO: switch to Gurobi.
    sigma(i, 1) = A_proj(i, :) * temp - 0.001;
    % Must subtract a small number to handle the case when the lower bound is equal to the upper.
end

zono_box = zonotope(interval(min_bb, max_bb));
c_ = zono_box.center;
G_ = zono_box.generators;
A_ = [A_proj * G_ diag((sigma - b_proj)/2)];
b_ = (b_proj+sigma)/2 - A_proj * c_;
eq_con_zono = conZonotope(c_, [G_ zeros(size(G_, 1), size(A_, 2) - size(G_, 2))], A_, b_);
fprintf('Elapsed time: %d\n\n', toc());

disp('Approximation using Scott...');
methods{end+1} = 'Scott';
tic();
over_zono = scott_conRed(eq_con_zono, 0, false);
Zxi = zonotope(over_zono.c, over_zono.G);
coeff_zono_proj{end+1} = Zxi;
Zbeta_center = particular + basis * Zxi.c;
Zbeta_gens   = basis * Zxi.G;
coeff_zono{end+1} = zonotope(Zbeta_center, Zbeta_gens);
fprintf('Coefficient zonotope has: %d generators.\n', size(coeff_zono{end}.G, 2));
fprintf('Elapsed time: %d\n', toc());
ln_vol = gamma * log(2) + sum(log(svd(Zxi.G)));
fprintf('Volume: %.6e (v^(1/n): %.6g, log10(v): %.2f)\n\n', exp(ln_vol), exp(ln_vol / gamma), ln_vol / log(10));

disp('Approximation using Rego et. al...');
methods{end+1} = 'Rego et. al.';
tic();
over_zono = rego_conRed(eq_con_zono, 0, false);
Zxi = zonotope(over_zono.c, over_zono.G);
coeff_zono_proj{end+1} = Zxi;
Zbeta_center = particular + basis * Zxi.c;
Zbeta_gens   = basis * Zxi.G;
coeff_zono{end+1} = zonotope(Zbeta_center, Zbeta_gens);
fprintf('Coefficient zonotope has: %d generators.\n', size(coeff_zono{end}.G, 2));
fprintf('Elapsed time: %d\n', toc());
ln_vol = gamma * log(2) + sum(log(svd(Zxi.G)));
fprintf('Volume: %.6e (v^(1/n): %.6g, log10(v): %.2f)\n\n', exp(ln_vol), exp(ln_vol / gamma), ln_vol / log(10));

% disp('Approximation using Dropping...');
% methods{end+1} = 'Dropping';
% tic();
% Zxi = eq_con_zono;
% Zxi.rescale('iter');
% coeff_zono_proj{end+1} = zonotope(Zxi.c, Zxi.G).compact();
% Zbeta_center = particular + basis * Zxi.c;
% Zbeta_gens   = basis * Zxi.G;
% coeff_zono{end+1} = zonotope(Zbeta_center, Zbeta_gens).compact();
% fprintf('Coefficient zonotope has: %d generators.\n', size(coeff_zono{end}.G, 2));
% fprintf('Elapsed time: %d\n\n', toc());

% disp('Approximation using CORA...');
% methods{end+1} = 'CORA';
% tic();
% Zxi = polytope(A_proj, b_proj).zonotope();
% coeff_zono_proj{end+1} = Zxi;
% Zbeta_center = particular + basis * Zxi.c;
% Zbeta_gens   = basis * Zxi.G;
% coeff_zono{end+1} = zonotope(Zbeta_center, Zbeta_gens).compact();
% fprintf('Coefficient zonotope has: %d generators.\n', size(coeff_zono{end}.G, 2));
% fprintf('Elapsed time: %d\n\n', toc());

% disp('Approximation using an Ellipsoid then a Zonotope...');
% methods{end+1} = 'Ellipsoid then a Zonotope';
% tic();
% Zxi = polytope(A_proj, b_proj).ellipsoid('outer:min-vol').zonotope('outer:box', gamma);
% coeff_zono_proj{end+1} = Zxi;
% Zbeta_center = particular + basis * Zxi.c;
% Zbeta_gens   = basis * Zxi.G;
% coeff_zono{end+1} = zonotope(Zbeta_center, Zbeta_gens).compact();
% fprintf('Coefficient zonotope has: %d generators.\n', size(coeff_zono{end}.G, 2));
% fprintf('Elapsed time: %d\n\n', toc());

%% Calculating the set of models
disp('Processing the approximation set of models...');
num_approx = length(methods);
AB_coeff_approx = cell(num_approx);
for k = 1:num_approx
    AB_test_cen = AB_cmz.center;
    for i = 1:numgens(AB_cmz)
        AB_test_cen = AB_test_cen + AB_cmz.G(:, :, i) * coeff_zono{k}.c(i, 1);
    end
    
    AB_test_gen = cell(1, size(coeff_zono{k}.G, 2));
    for i = 1:length(AB_test_gen)
        AB_test_gen{1, i} = zeros(size(AB_cmz.center));
        for j = 1:numgens(AB_cmz)
            AB_test_gen{1, i} = AB_test_gen{1, i} + coeff_zono{k}.G(j, i) * AB_cmz.G(:, :, j);
        end
    end
    AB_coeff_approx{k} = matZonotope(AB_test_cen, AB_test_gen);
end

%double check that the true system dyn are inside AB
intAB11 = intervalMatrix(AB);
intAB1 = intAB11.int;
intAB1.sup >= [sys_d.A,sys_d.B]
intAB1.inf <= [sys_d.A,sys_d.B]

%% compute next step sets from model / data
% set number of steps in analysis
% This is the reachable set for each approach.
totalsteps = 3;

X_model = cell(totalsteps+1, 1);
X_data = cell(totalsteps+1, 1);
X_data_coeff_approx = cell(totalsteps+1, num_approx);

% init sets for loop
X_model{1} = X0; 
X_data{1} = X0;
for j = 1:num_approx
    X_data_coeff_approx{1, j} = X0;
end

delFlag = 0;
redFact = 200;

execTimeModel = 0; % Execution times for each approach.
execTimeData = 0; 
execTimeTest = zeros(1, num_approx); % Array to track all three

for i=1:totalsteps
    i
    % 1) model-based computation 
    tic()
    X_model{i+1, 1} = sys_d.A * X_model{i} + sys_d.B * U + W;
    execTimeModel = execTimeModel + toc()/60;
    X_model{i+1, 1} = reduce(X_model{i+1, 1}, 'girard', redFact);
    
    % 2) data driven matrix zonotope
    tic()
    X_data{i+1, 1} = AB * cartProd(X_data{i}, U) + W;
    execTimeData = execTimeData + toc()/60;
    X_data{i+1, 1} = reduce(X_data{i+1, 1}, 'girard', redFact);
    
    % 3) Data Driven approach using test approach (3 models)
    for j = 1:num_approx
        tic()
        X_data_coeff_approx{i+1, j} = AB_coeff_approx{j} * cartProd(X_data_coeff_approx{i, j}, U) + W;
        execTimeTest(j) = execTimeTest(j) + toc()/60;
        X_data_coeff_approx{i+1, j} = reduce(X_data_coeff_approx{i+1, j}, 'girard', redFact);
    end
end

execTimeModel = execTimeModel / totalsteps
execTimeData = execTimeData / totalsteps
execTimeTest = execTimeTest / totalsteps

%% visualization
projectedDims = {[1 2],[3 4],[4 5]};
axx{1} = [0.75, 1.5, 0.5, 4]; 
axx{2} = [0.75, 3, 0.8, 2.2];
axx{3} = [0.75, 2.3, 0.75, 2.8];
index = 1;
numberofplots = totalsteps + 1;

for plotRun=1:length(projectedDims)
    plotRun
    figure('Renderer', 'painters', 'Position', [10 10 700 900])
    
    index = index + 1;
    % plot initial set
    handleX0 = plot(X0, projectedDims{plotRun}, 'k-', 'LineWidth', 2);
    hold on;
    
    % plot reachable sets from model
    for iSet=2:numberofplots
        handleModel = plot(X_model{iSet}, projectedDims{plotRun}, 'k', 'Filled', true, 'FaceColor', [.8 .8 .8], 'EdgeColor', 'k');
    end
    
    % plot reachable sets from data
    for iSet=2:numberofplots
      handleDatazono = plot(X_data{iSet}, projectedDims{plotRun}, 'k', 'Filled', false);
    end
    
    % plot for the three test approaches
    handleDataCoeffApprox = gobjects(1, num_approx);
    approxColors = lines(num_approx); % Distinct colors for the 3 sets
    
    for j = 1:num_approx
        for iSet=2:numberofplots
            handleDataCoeffApprox(j) = plot(X_data_coeff_approx{iSet, j}, projectedDims{plotRun}, ...
                'Color', approxColors(j,:), 'Filled', false);
        end
    end
    
    % label plot
    xlabel(['x_{', num2str(projectedDims{plotRun}(1)), '}']);
    ylabel(['x_{', num2str(projectedDims{plotRun}(2)), '}']);
    
    legendHandles = [handleX0, handleModel, handleDatazono, handleDataCoeffApprox];    
    legendLabels = {'Initial set $\mathcal{X}_0$', 'Set from model $\mathcal{R}_k$', 'Set from data $\hat{\mathcal{R}}_k$'};
    
    % Append labels for the three models dynamically
    for j = 1:num_approx
        legendLabels{end+1} = sprintf('Set from data (%s)', methods{j});
    end
    
    lgd = legend(legendHandles, legendLabels, 'Interpreter', 'latex', 'Location', 'best');
    
    ax = gca;
    ax.FontSize = 20;
    lgd.FontSize = 12;
    outerpos = ax.OuterPosition;
    ti = ax.TightInset;
    left = outerpos(1) + ti(1);
    bottom = outerpos(2) + ti(2);
    ax_width = outerpos(3) - ti(1) - ti(3) - 0.01;
    ax_height = outerpos(4) - ti(2) - ti(4);
    ax.Position = [left bottom ax_width ax_height];
end

coefficient_space_plot

%------------- END OF CODE --------------