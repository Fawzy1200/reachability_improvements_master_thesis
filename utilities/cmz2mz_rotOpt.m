function [mz, coeff_zono, Zxi, R_opt] = cmz2mz_rotOpt(cmz, numIter, R0, doRescale)
% cmz2mz_rotOpt - Over-approximates a constrained matrix zonotope with a
%    matrix zonotope. The coefficient polytope (after optional rescaling and
%    projection onto the null space of the constraints) is enclosed by an
%    interval hull in a rotated frame; the rotation is optimized with
%    optimizeBoxRotation to minimize the volume of the box.
%
% Syntax:
%    mz = cmz2mz_rotOpt(cmz, numIter)
%    mz = cmz2mz_rotOpt(cmz, numIter, R0)
%    [mz, coeff_zono, Zxi, R_opt] = cmz2mz_rotOpt(cmz, numIter, R0, doRescale)
%
% Inputs:
%    cmz       - conMatZonotope object
%    numIter   - maximum number of rotation optimization iterations
%    R0        - (optional) initial rotation (gamma x gamma, gamma = nullity
%                of the constraints). Empty / omitted -> random rotation.
%    doRescale - (optional) rescale the coefficient domain first (default: true)
%
% Outputs:
%    mz         - over-approximating matZonotope object
%    coeff_zono - over-approximating zonotope in the (rescaled) coefficient
%                 space R^h
%    Zxi        - over-approximating zonotope in the projected subspace
%                 R^gamma
%    R_opt      - optimized rotation
%
% Requirements:
%    CORA, Manopt, Gurobi
%
% See also: cmz2mz_ellipsoidHeu, optimizeBoxRotation, rescaleConMatZonotope

%------------- BEGIN CODE --------------

if ~isa(cmz, 'conMatZonotope')
    error('cmz2mz_rotOpt:InvalidInput', 'Input must be a conMatZonotope object.');
end
if nargin < 2 || isempty(numIter)
    numIter = 100;
end
if nargin < 3
    R0 = [];
end
if nargin < 4 || isempty(doRescale)
    doRescale = true;
end

[rows, cols] = size(cmz.C);
coef_no = numgens(cmz);
R_opt = [];

if isempty(cmz.A)
    mz = matZonotope(cmz.C, cmz.G);
    coeff_zono = zonotope(zeros(coef_no, 1), eye(coef_no));
    Zxi = coeff_zono;
    return;
end

if length(cmz.A) ~= coef_no
    error('cmz2mz_rotOpt:DimensionMismatch', ...
        'Number of constraint matrices in cmz.A (%d) does not match numgens(cmz) (%d).', ...
        length(cmz.A), coef_no);
end

%% Rescaling (optional); the rescaled cmz represents the same set
if doRescale
    cmz = rescaleConMatZonotope(cmz);
end

%% Vectorize equality constraints
A_hat = zeros(numel(cmz.A{1}), coef_no);
for i = 1:coef_no
    A_hat(:, i) = cmz.A{i}(:);
end
b_hat = cmz.B(:);

G_mat = reshape(cmz.G, rows * cols, coef_no);

%% Projection onto the null space of the constraints
basis = null(A_hat);
gamma = size(basis, 2);
particular = pinv(A_hat) * b_hat;

if gamma == 0
    mz = matZonotope(cmz.C + reshape(G_mat * particular, rows, cols), []);
    coeff_zono = zonotope(particular);
    Zxi = zonotope(zeros(0, 1));
    return;
end

A_proj = [basis; -basis];
b_proj = [ones(coef_no, 1) - particular; ones(coef_no, 1) + particular];

%% Rotation optimization and interval hull
if gamma == 1
    % Rotations of R^1 are trivial: the interval hull is exact
    R_opt = 1;
    model.A = sparse(A_proj); model.rhs = b_proj; model.sense = '<';
    model.lb = -inf; model.modelsense = 'min';
    params.OutputFlag = 0;
    model.obj = 1;  r1 = gurobi(model, params);
    model.obj = -1; r2 = gurobi(model, params);
    Zxi = zonotope(interval(r1.objval, -r2.objval));
else
    [R_opt, Zxi] = optimizeBoxRotation(polytope(A_proj, b_proj), numIter, R0);
end

coeff_zono = zonotope(particular + basis * Zxi.c, basis * Zxi.G);

%% Substitute coefficient zonotope back
mz_center = cmz.C + reshape(G_mat * coeff_zono.c, rows, cols);
mz_gens   = reshape(G_mat * coeff_zono.G, rows, cols, size(coeff_zono.G, 2));
mz = matZonotope(mz_center, mz_gens);

end

%------------- END OF CODE --------------
