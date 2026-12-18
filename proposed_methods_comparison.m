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

%% Configure data-driven methods to compare
redFact = 100;

methods    = cell(0);
AB_models  = cell(0);
init_sets  = cell(0);
input_sets = cell(0);
red_orders = [];
plot_opts  = cell(0);

% 1) Data-driven Matrix Zonotope (MZ)
methods{end+1}    = 'Set from data (MZ)';
AB_models{end+1}  = AB;
init_sets{end+1}  = X0;
input_sets{end+1} = U;
red_orders(end+1) = redFact;
plot_opts{end+1}  = {'k', 'Filled', false};

% % 2) Data-driven Constrained Matrix Zonotope (CMZ, exact noise description)
% methods{end+1}    = 'Set from data (CMZ)';
% AB_models{end+1}  = AB_cmz;
% init_sets{end+1}  = conZonotope(X0);
% input_sets{end+1} = conZonotope(U);
% red_orders(end+1) = redFact;
% plot_opts{end+1}  = {'r', 'Template', 128, 'Filled', false};

% 3) Coefficient Approximation (Ellipsoid Heuristic)
methods{end+1}    = 'Set from data (Coeff. Approx.)';
AB_models{end+1}  = cmz2mz_ellipsoidHeu(AB_cmz);
init_sets{end+1}  = X0;
input_sets{end+1} = U;
red_orders(end+1) = redFact;
plot_opts{end+1}  = {'b', 'Filled', false};

% 4) Kronecker Constrained Matrix Zonotope
methods{end+1}    = 'Set from data (Kronecker)';
AB_models{end+1}  = kronConMatZonotope(AB_cmz.C, AB_cmz.G, AB_cmz.A, AB_cmz.B);
init_sets{end+1}  = X0;
input_sets{end+1} = U;
red_orders(end+1) = 10;
plot_opts{end+1}  = {'g', 'Filled', false};

% % 5) Lifting Constrained Matrix Zonotope
% methods{end+1}    = 'Set from data (Lifting)';
% AB_models{end+1}  = liftConMatZonotope(AB_cmz.C, AB_cmz.G, AB_cmz.A, AB_cmz.B);
% init_sets{end+1}  = X0;
% input_sets{end+1} = U;
% red_orders(end+1) = redFact;
% plot_opts{end+1}  = {'m', 'Filled', false};

%% compute next step sets from model / data
% set number of steps in analysis
totalsteps = 3;
num_methods = length(methods);

% \mathcal{R} (model-based baseline)
X_model = cell(totalsteps+1, 1);
X_model{1} = X0;

% Data-driven reachable sets: column j corresponds to methods{j}
X_data_methods = cell(totalsteps+1, num_methods);
for j = 1:num_methods
    X_data_methods{1, j} = init_sets{j};
end

execTimeModel   = 0;
execTimeMethods = zeros(1, num_methods);

for i = 1:totalsteps
    i
    % Model-based computation
    tic();
    X_model{i+1, 1} = sys_d.A * X_model{i} + sys_d.B * U + W;
    execTimeModel = execTimeModel + toc()/60;
    ord_pre = size(X_model{i+1, 1}.G, 2) / dim(X_model{i+1, 1});
    X_model{i+1, 1} = reduce(X_model{i+1, 1}, 'girard', redFact);
    fprintf('  Step %d, %-20s order: %.2f -> %.2f\n', i, 'Model', ord_pre, size(X_model{i+1, 1}.G, 2) / dim(X_model{i+1, 1}));

    % Data-driven approaches
    for j = 1:num_methods
        tic();
        X_data_methods{i+1, j} = AB_models{j} * cartProd(X_data_methods{i, j}, input_sets{j}) + W;
        execTimeMethods(j) = execTimeMethods(j) + toc()/60;
        ord_pre = size(X_data_methods{i+1, j}.G, 2) / dim(X_data_methods{i+1, j});
        X_data_methods{i+1, j} = reduce(X_data_methods{i+1, j}, 'girard', red_orders(j));
        fprintf('  Step %d, %-20s order: %.2f -> %.2f\n', i, methods{j}, ord_pre, size(X_data_methods{i+1, j}.G, 2) / dim(X_data_methods{i+1, j}));
    end
end

execTimeModel   = execTimeModel / totalsteps;
execTimeMethods = execTimeMethods / totalsteps;

fprintf('\nAverage execution time per step (minutes):\n');
fprintf('  Set from model: %g\n', execTimeModel);
for j = 1:num_methods
    fprintf('  %s: %g\n', methods{j}, execTimeMethods(j));
end

%% visualization
projectedDims = {[1 2]};%,[3 4],[4 5]};
axx{1} = [0.75,1.5,0.5,4]; axx{2} = [0.75,3,0.8,2.2];axx{3} = [0.75,2.3,0.75,2.8];
index = 1;
numberofplots = totalsteps + 1;

for plotRun = 1:length(projectedDims)
    plotRun
    figure('Renderer', 'painters', 'Position', [10 10 700 900])

    index = index + 1;
    % plot initial set
    handleX0 = plot(X0, projectedDims{plotRun}, 'k-', 'LineWidth', 2);
    hold on;

    % plot reachable sets from model
    for iSet = 2:numberofplots
        handleModel = plot(X_model{iSet}, projectedDims{plotRun}, 'k', 'Filled', true, 'FaceColor', [.8 .8 .8], 'EdgeColor', 'k');
    end

    % plot reachable sets for each enabled data-driven method
    handleMethods = gobjects(1, num_methods);
    for j = 1:num_methods
        for iSet = 2:numberofplots
            handleMethods(j) = plot(X_data_methods{iSet, j}, projectedDims{plotRun}, plot_opts{j}{:});
        end
    end

    % label plot
    xlabel(['x_{', num2str(projectedDims{plotRun}(1)), '}']);
    ylabel(['x_{', num2str(projectedDims{plotRun}(2)), '}']);

    % skip warning for extra legend entries
    warOrig = warning; warning('off', 'all');

    legendHandles = [handleX0, handleModel, handleMethods];
    legendLabels  = [{'Initial set', 'Set from model'}, methods];
    lgd = legend(legendHandles, legendLabels, 'Interpreter', 'latex', 'Location', 'best');

    warning(warOrig);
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


%------------- END OF CODE --------------