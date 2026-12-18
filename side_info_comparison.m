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
Wconmat = conMatZonotope(zeros(dim_x,totalsamples),cat(3, GW{:}),Acon,Bcon);

% plot simulated trajectory
figure;
subplot(1,2,1); hold on; box on; plot(x(1,:),x(2,:),'b'); xlabel('x_1'); ylabel('x_2');
subplot(1,2,2); hold on; box on; plot(x(3,:),x(4,:),'b'); xlabel('x_3'); ylabel('x_4');
close;


X1W_cen =  X_1T - Wconmat.center;
X1W_cmz = conMatZonotope(X1W_cen,-Wconmat.G,Wconmat.A,Wconmat.B);
X1W = matZonotope(X1W_cen,Wconmat.G);

%compute N_sigma
AB_cmz = X1W_cmz * pinv([X_0T;U_full]);
%compute M_sigma
AB = X1W * pinv([X_0T;U_full]);

%double check that the true system dyn are inside AB
intAB11 = intervalMatrix(AB);
intAB1 = intAB11.int;
intAB1.sup >= [sys_d.A,sys_d.B]
intAB1.inf <= [sys_d.A,sys_d.B]

%specify side informaiton about the A B
Y = zeros(5,6);
Q = eye(5);
rfac = 0.005;
R = [ 1     1       rfac    rfac    rfac    1 ;...
      1     1       rfac    rfac    rfac    1 ;...
      rfac  rfac    1       1       rfac    1 ;...
      rfac  rfac    1       1       rfac    1 ;...
      rfac  rfac    rfac    rfac    1       1 ];


%list of R (
index=1;
for i=1:5
 for j=1:6
    RList{index} =zeros(5,6);
    RList{index}(i,j) = R(i,j);
    index = index+1;
 end
end


% compute N_s =  <CNΣ, G_Ns, A_Ns, BNs>
num_AB_gens = numgens(AB_cmz);
for i = 1:num_AB_gens
    Aside{i} = Q * AB_cmz.G(:, :, i);
    [row_side, col_side] = size(Aside{i});
    [row_A, col_A] = size(AB_cmz.A{i});
    AB_cmz_new_A{i} = [AB_cmz.A{i}; Aside{i}, zeros(row_side, col_A - col_side)];
end

% add one more beta for A and generators
AB_cmz_gen_new = cat(3, AB_cmz.G, zeros(size(AB_cmz.C, 1), size(AB_cmz.C, 2), length(RList)));
for i = 1:length(RList)
    AB_cmz_new_A{num_AB_gens + i} = [zeros(row_A, col_A); -RList{i}, zeros(row_side, col_A - col_side)];
end

Bside = Y - Q * AB_cmz.C;
AB_cmz_new_B = [AB_cmz.B; Bside, zeros(row_side, col_A - col_side)];

% N_s
AB_cmz_side = conMatZonotope(AB_cmz.C, AB_cmz_gen_new, AB_cmz_new_A, AB_cmz_new_B);

%% Configure data-driven approaches to compare
% Add or comment out any block below to include/exclude an approach cleanly.
redFact = 50;
nx = size(A, 1);
nu = size(B_ss, 2);
system_info = struct('nx', nx, 'nu', nu);

methods    = cell(0);
model_sets = cell(0);
init_sets  = cell(0);
step_fns   = cell(0);
red_orders = [];
plot_opts  = cell(0);

% 1) Data-driven Matrix Zonotope (MZ)
methods{end+1}    = 'Set using MZ';
model_sets{end+1} = AB;
init_sets{end+1}  = X0;
step_fns{end+1}   = @(X) AB * cartProd(X, U) + W;
red_orders(end+1) = redFact;
plot_opts{end+1}  = {'k', 'Filled', false};

% 2) Data-driven Constrained Matrix Zonotope (CMZ, exact noise description)
methods{end+1}    = 'Set using CMZ';
model_sets{end+1} = AB_cmz_side;
init_sets{end+1}  = conZonotope(X0);
U_cmz             = conZonotope(U);
step_fns{end+1}   = @(X) AB_cmz_side * cartProd(X, U_cmz) + W;
red_orders(end+1) = redFact;
plot_opts{end+1}  = {'r', 'Filled', false};

% 3) Data-driven Coefficient-Space Approximation (Ellipsoid Heuristic)
AB_new            = cmz2mz_ellipsoidHeu(AB_cmz_side);
methods{end+1}    = 'Set using MZ (Coeff. approx.)';
model_sets{end+1} = AB_new;
init_sets{end+1}  = X0;
step_fns{end+1}   = @(X) AB_new * cartProd(X, U) + W;
red_orders(end+1) = redFact;
plot_opts{end+1}  = {'b', 'Filled', false};

% 4) Exact Multiplication (CPZ)
AB_zono_cmz       = compact_(conZonotope(AB_cmz_side), 'zeros', eps);
E3_cmz            = eye(size(AB_zono_cmz.G, 2));
EC3_cmz           = eye(size(E3_cmz, 1));
id_AB             = 1e6 + (1:size(E3_cmz, 1))';  % Disjoint IDs so model factors never collide with state/input factors
polyAB_cmz        = conPolyZono(AB_zono_cmz.c, AB_zono_cmz.G, E3_cmz, AB_zono_cmz.A, AB_zono_cmz.b, EC3_cmz, [], id_AB);
polyU             = conPolyZono(U);
polyW             = conPolyZono(W);
methods{end+1}    = 'Set using Exact Multiplication';
model_sets{end+1} = polyAB_cmz;
init_sets{end+1}  = conPolyZono(X0);
step_fns{end+1}   = @(X) ExactMulti(polyAB_cmz, cartProd(X, polyU), system_info) + polyW;
red_orders(end+1) = redFact;
plot_opts{end+1}  = {'g', 'Filled', false, 'Splits', 32, 'Tol', 1e-3, 'Verbose', true};

%% Reachability analysis
totalsteps  = 3;
num_methods = length(methods);

fprintf('\nModel set sizes (before propagation):\n');
for j = 1:num_methods
    M = model_sets{j};
    if isa(M, 'conPolyZono') || isa(M, 'conZonotope') || isa(M, 'zonotope')
        nG = size(M.G, 2);
        if isprop(M, 'GI'), nG = nG + size(M.GI, 2); end
        nC = 0;
        if isprop(M, 'A'), nC = size(M.A, 1); end
    else
        nG = numgens(M);
        nC = 0;
        if isprop(M, 'B') && ~isempty(M.B), nC = numel(M.B); end
    end
    fprintf('  %-32s | gens: %6d | cons: %6d\n', methods{j}, nG, nC);
end

X_model = cell(totalsteps + 1, 1); % \mathcal{R} (model-based baseline)
X_model{1} = X0;

% Data-driven reachable sets: column j corresponds to methods{j}
X_data_methods = cell(totalsteps + 1, num_methods);
for j = 1:num_methods
    X_data_methods{1, j} = init_sets{j};
end

timeModel   = zeros(totalsteps, 1);
timeMethods = zeros(totalsteps, num_methods);
numGens     = zeros(totalsteps, num_methods);
numCons     = zeros(totalsteps, num_methods);
setOrders   = zeros(totalsteps, num_methods);

for i = 1:totalsteps
    fprintf('\nStep %d / %d\n', i, totalsteps);

    % Model-based computation
    tStart = tic;
    X_model{i + 1, 1} = sys_d.A * X_model{i} + sys_d.B * U + W;
    X_model{i + 1, 1} = reduce(X_model{i + 1, 1}, 'girard', redFact);
    timeModel(i) = toc(tStart);

    % Data-driven approaches
    for j = 1:num_methods
        tStart = tic;
        X_data_methods{i + 1, j} = step_fns{j}(X_data_methods{i, j});
        X_data_methods{i + 1, j} = reduceToOrder(X_data_methods{i + 1, j}, 'girard', red_orders(j));
        timeMethods(i, j) = toc(tStart);
    end

    % Print generator, constraint, and order counts at the end of each iteration
    for j = 1:num_methods
        S = X_data_methods{i + 1, j};
        if isa(S, 'conPolyZono')
            nG  = size(S.G, 2) + size(S.GI, 2);
            nC  = size(S.A, 1);
            nZ  = size(S.A, 2);
            ord = (nG + nZ) / dim(S);
            fprintf('  %-32s | gens: %6d | cons: %6d | order: %7.2f | z: %6d\n', methods{j}, nG, nC, ord, nZ);
        elseif isa(S, 'conZonotope')
            nG  = size(S.G, 2);
            nC  = size(S.A, 1);
            ord = nG / dim(S);
            fprintf('  %-32s | gens: %6d | cons: %6d | order: %7.2f\n', methods{j}, nG, nC, ord);
        else
            nG  = size(S.G, 2);
            if isprop(S, 'GI'), nG = nG + size(S.GI, 2); end
            nC  = 0;
            ord = nG / dim(S);
            fprintf('  %-32s | gens: %6d | cons: %6d | order: %7.2f\n', methods{j}, nG, nC, ord);
        end
        numGens(i, j)   = nG;
        numCons(i, j)   = nC;
        setOrders(i, j) = ord;
    end
end

fprintf('\nExecution time per step (seconds):\n');
timeCols = num2cell(timeMethods, 1);
disp(table((1:totalsteps)', timeCols{:}, 'VariableNames', [{'Step'}, methods]));

%% Repeated timing of the fast approaches
% Single runs of the fast approaches take only milliseconds, so their timings
% are dominated by noise (JIT, caches, OS scheduling). Here the full
% propagation of each fast approach is repeated nRepeat times after nWarmup
% discarded runs. Statistics are reported per step and for the total time.
nRepeat     = 50;
nWarmup     = 3;
fastMethods = {'Set using MZ', 'Set using MZ (Coeff. approx.)'};

fastIdx = find(ismember(methods, fastMethods));
benchTimes = cell(1, numel(fastIdx));   % each entry: nRepeat x totalsteps

for k = 1:numel(fastIdx)
    j = fastIdx(k);
    T = zeros(nRepeat, totalsteps);
    for rep = 1:nWarmup + nRepeat
        X = init_sets{j};
        for i = 1:totalsteps
            tStart = tic;
            X = step_fns{j}(X);
            X = reduceToOrder(X, 'girard', red_orders(j));
            t = toc(tStart);
            if rep > nWarmup
                T(rep - nWarmup, i) = t;
            end
        end
    end
    benchTimes{k} = T;
end

fprintf('\nRepeated timing (%d runs, %d warm-up runs discarded), times in ms:\n', nRepeat, nWarmup);
for k = 1:numel(fastIdx)
    T = benchTimes{k} * 1e3;
    T = [T, sum(T, 2)]; %#ok<AGROW> last column: total over all steps
    rowNames = [arrayfun(@(i) sprintf('Step %d', i), 1:totalsteps, 'UniformOutput', false), {'Total'}];
    q = prctile(T, [25 75], 1);
    statTable = table(mean(T, 1)', median(T, 1)', std(T, 0, 1)', min(T, [], 1)', max(T, [], 1)', ...
        (q(2, :) - q(1, :))', (100 * std(T, 0, 1) ./ mean(T, 1))', ...
        'VariableNames', {'Mean', 'Median', 'Std', 'Min', 'Max', 'IQR', 'CV_percent'}, ...
        'RowNames', rowNames);
    fprintf('\n%s\n', methods{fastIdx(k)});
    disp(statTable);
end

%------------- END OF CODE --------------