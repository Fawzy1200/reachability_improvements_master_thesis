function [R_opt, Zxi, logvol, info] = optimizeBoxRotation(P, numIter, R0)
% optimizeBoxRotation - Finds a rotation R that minimizes the volume of the
%    bounding box of R'*P (i.e. of the polytope in rotated coordinates) using
%    Riemannian L-BFGS on the rotation manifold SO(d), and returns the
%    resulting enclosing zonotope  Zxi = R * box.
%
%    Cost:  sum_i log(L_i),  L_i = width of P along the i-th column of R.
%
% Syntax:
%    R_opt = optimizeBoxRotation(P, numIter)
%    R_opt = optimizeBoxRotation(P, numIter, R0)
%    [R_opt, Zxi, logvol, info] = optimizeBoxRotation(P, numIter, R0)
%
% Inputs:
%    P       - bounded, full-dimensional polytope given as a CORA polytope
%              object, or a struct with fields A and b (P = {x : A x <= b})
%    numIter - maximum number of rlbfgs iterations
%    R0      - (optional) initial rotation (d x d, det = +1). If empty or
%              omitted, a random rotation is drawn.
%
% Outputs:
%    R_opt   - optimized rotation matrix
%    Zxi     - zonotope = R_opt * (axis-aligned bounding box in rotated
%              coordinates); it encloses P
%    logvol  - final cost, log-volume of the rotated bounding box
%              (without the 2^d factor)
%    info    - manopt info struct array of the run
%
% Requirements:
%    CORA, Manopt (rotationsfactory, rlbfgs), Gurobi
%
% See also: coeff_approx_multistart, cmz2mz_ellipsoidHeu

%------------- BEGIN CODE --------------

if nargin < 3
    R0 = [];
end

% Extract the H-representation
if isa(P, 'polytope')
    A_proj = P.A;
    b_proj = P.b;
elseif isstruct(P) && isfield(P, 'A') && isfield(P, 'b')
    A_proj = P.A;
    b_proj = P.b(:);
else
    error('optimizeBoxRotation:InvalidInput', ...
        'P must be a CORA polytope or a struct with fields A and b.');
end
d = size(A_proj, 2);

% Initial guess
Mfac = rotationsfactory(d);
if isempty(R0)
    R0 = Mfac.rand();
elseif ~isequal(size(R0), [d, d])
    error('optimizeBoxRotation:DimensionMismatch', ...
        'R0 must be %d x %d.', d, d);
elseif det(R0) < 0
    warning('optimizeBoxRotation:Reflection', ...
        'R0 has determinant -1; flipping its first column to obtain a rotation.');
    R0(:, 1) = -R0(:, 1);
end

% Gurobi model: A x <= b, free variables
model = struct();
model.A = sparse(A_proj);
model.rhs = b_proj;
model.sense = '<';
model.modelsense = 'min';
model.lb = -inf(d, 1);

params = struct();
params.OutputFlag = 0;
params.Method = 1;             % Dual simplex
params.FeasibilityTol = 1e-4;
params.Threads = 1;

% Manopt problem
problem.M = Mfac;
problem.cost  = @(R, store) bounding_box_cost(R, store, model, params);
problem.egrad = @(R, store) bounding_box_egrad(R, store, model, params);

manopt_options.verbosity = 0;
manopt_options.maxiter = numIter;
manopt_options.tolcost = 1e-4;

[R_opt, logvol, info] = rlbfgs(problem, R0, manopt_options);

% Bounding box in the rotated coordinates (x = R * y  =>  A R y <= b)
if nargout > 1
    model_box = model;
    model_box.A = sparse(A_proj * R_opt);
    min_bb = zeros(d, 1);
    max_bb = zeros(d, 1);
    mask = zeros(1, d);
    for i = 1:d
        mask(1, i) = 1;
        model_box.obj = mask;
        res = gurobi(model_box, params);
        aux_checkStatus(res);
        min_bb(i) = res.objval;

        mask(1, i) = -1;
        model_box.obj = mask;
        res = gurobi(model_box, params);
        aux_checkStatus(res);
        max_bb(i) = -res.objval;

        mask(1, i) = 0;
    end
    Zxi = R_opt * zonotope(interval(min_bb, max_bb));
end

end


% Auxiliary functions -----------------------------------------------------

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
            aux_checkStatus(res_up);
            store.x_upper(:, i) = res_up.x;

            model.obj = r_i;
            res_low = gurobi(model, params);
            aux_checkStatus(res_low);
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

function aux_checkStatus(res)
    if ~strcmp(res.status, 'OPTIMAL')
        error('optimizeBoxRotation:LPFailed', ...
            ['Gurobi returned status ''%s''. The polytope must be bounded, ' ...
             'full-dimensional and non-empty.'], res.status);
    end
end

%------------- END OF CODE --------------
