function [mz, coeff_zono, Zxi, R_heu] = cmz2mz_ellipsoidHeu(cmz, doRescale)
% cmz2mz_ellipsoidHeu - Over-approximates a constrained matrix zonotope
%    with a matrix zonotope by rescaling its coefficient domain and
%    enclosing the projected coefficient polytope with an interval hull
%    rotated along the axes of its maximum-volume inscribed ellipsoid.
%
% Syntax:
%    mz = cmz2mz_ellipsoidHeu(cmz)
%    [mz, coeff_zono, Zxi] = cmz2mz_ellipsoidHeu(cmz)
%    [mz, coeff_zono, Zxi, R_heu] = cmz2mz_ellipsoidHeu(cmz, doRescale)
%    R_heu is the heuristic rotation (eigenvectors of the inner ellipsoid);
%    it can be used as the initial guess of optimizeBoxRotation / cmz2mz_rotOpt.
%
% Inputs:
%    cmz       - conMatZonotope object
%    doRescale - (optional) apply the LP-based rescaling of the coefficient
%                domain before the approximation (default: true)
%
% Outputs:
%    mz         - over-approximating matZonotope object
%    coeff_zono - (optional) over-approximating zonotope in rescaled
%                 coefficient space (R^h)
%    Zxi        - (optional) over-approximating zonotope in projected
%                 subspace (R^gamma)
%
% Requirements:
%    CORA, Gurobi, and MOSEK (or another SDP solver supported by
%    polytope/ellipsoid('inner'))

if ~isa(cmz, 'conMatZonotope')
    error('cmz2mz_ellipsoidHeu:InvalidInput', ...
        'Input must be a conMatZonotope object.');
end

if nargin < 2 || isempty(doRescale)
    doRescale = true;
end

R_heu = [];  % heuristic rotation (empty if no projection is needed)

[rows, cols] = size(cmz.C);
coef_no = numgens(cmz);

if isempty(cmz.A)
    mz = matZonotope(cmz.C, cmz.G);
    coeff_zono = zonotope(zeros(coef_no, 1), eye(coef_no));
    Zxi = coeff_zono;
    return;
end

if length(cmz.A) ~= coef_no
    error('cmz2mz_ellipsoidHeu:DimensionMismatch', ...
        'Number of constraint matrices in cmz.A (%d) does not match numgens(cmz) (%d).', ...
        length(cmz.A), coef_no);
end

%% Vectorize equality constraints.
A_hat = zeros(numel(cmz.A{1}), coef_no);
for i = 1:coef_no
    A_hat(:, i) = cmz.A{i}(:);
end
b_hat = cmz.B(:);

%% Rescaling
if doRescale
    model_res = struct();
    model_res.A = sparse(A_hat);
    model_res.rhs = b_hat;
    model_res.sense = '=';
    model_res.lb = -ones(coef_no, 1);
    model_res.ub = ones(coef_no, 1);

    params_res = struct();
    params_res.OutputFlag = 0;
    params_res.Threads = 1;

    mask = zeros(1, coef_no);
    min_coef = zeros(coef_no, 1);
    max_coef = zeros(coef_no, 1);

    for i = 1:coef_no
        mask(1, i) = 1;
        model_res.obj = mask;
        res_min = gurobi(model_res, params_res);
        min_coef(i, 1) = res_min.objval;

        mask(1, i) = -1;
        model_res.obj = mask;
        res_max = gurobi(model_res, params_res);
        max_coef(i, 1) = -res_max.objval;

        mask(1, i) = 0;
    end

    mid_coef = (max_coef + min_coef) / 2;
    rad_coef = (max_coef - min_coef) / 2;
else
    % No rescaling: keep the original factor domain [-1, 1]
    mid_coef = zeros(coef_no, 1);
    rad_coef = ones(coef_no, 1);
end

G_orig_mat = reshape(cmz.G, rows * cols, coef_no);
rescale_center = cmz.C + reshape(G_orig_mat * mid_coef, rows, cols);
G_rescale_mat = G_orig_mat .* rad_coef';

A_hat_rescale = A_hat * diag(rad_coef);
b_hat_rescale = b_hat - A_hat * mid_coef;

%% Projection
basis = null(A_hat_rescale);
gamma = size(basis, 2);
particular = pinv(A_hat_rescale) * b_hat_rescale;

if gamma == 0
    mz_center = rescale_center + reshape(G_rescale_mat * particular, rows, cols);
    mz = matZonotope(mz_center, []);
    coeff_zono = zonotope(particular);
    Zxi = zonotope(zeros(0, 1));
    return;
end

A_box = [eye(coef_no); -eye(coef_no)];
b_box = ones(2 * coef_no, 1);
A_proj = A_box * basis;
b_proj = b_box - A_box * particular;

%% Rotation heuristic
Q = polytope(A_proj, b_proj).ellipsoid('inner').Q;
Q = 0.5 * (Q + Q');  % Enforce exact symmetry for real orthogonal eigenvectors

[P, Lambda] = eig(Q);
[~, sortIdx] = sort(diag(Lambda), 'descend');
P = P(:, sortIdx);

if det(P) < 0
    P(:, 1) = -P(:, 1);
end
R_heu = P;

A_rot = A_proj * R_heu;
b_rot = b_proj;

model_rot = struct();
model_rot.A = sparse(A_rot);
model_rot.rhs = b_rot;
model_rot.sense = '<';
model_rot.modelsense = 'min';
model_rot.lb = -inf(gamma, 1);

params_rot = struct();
params_rot.OutputFlag = 0;
params_rot.Method = 1;  % Dual Simplex
params_rot.Threads = 1;

min_bb_rot = zeros(gamma, 1);
max_bb_rot = zeros(gamma, 1);
mask_rot = zeros(1, gamma);

for i = 1:gamma
    mask_rot(1, i) = 1;
    model_rot.obj = mask_rot;
    res_min = gurobi(model_rot, params_rot);
    min_bb_rot(i, 1) = res_min.objval;

    mask_rot(1, i) = -1;
    model_rot.obj = mask_rot;
    res_max = gurobi(model_rot, params_rot);
    max_bb_rot(i, 1) = -res_max.objval;

    mask_rot(1, i) = 0;
end

Zxi = R_heu * zonotope(interval(min_bb_rot, max_bb_rot));
Zbeta_center = particular + basis * Zxi.c;
Zbeta_gens   = basis * Zxi.G;
coeff_zono   = zonotope(Zbeta_center, Zbeta_gens);

%% Substitute coefficient zonotope back
mz_center = rescale_center + reshape(G_rescale_mat * coeff_zono.c, rows, cols);
mz_gens   = reshape(G_rescale_mat * coeff_zono.G, rows, cols, size(coeff_zono.G, 2));
mz = matZonotope(mz_center, mz_gens);

end
