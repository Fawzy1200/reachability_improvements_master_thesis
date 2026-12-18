function Z = ExactMulti(Z1, Z2, system_info, varargin)
% ExactMulti - Exact multiplication of a vectorized constrained (polynomial)
%    matrix zonotope Z1 (stored as a conPolyZono) with a constrained
%    polynomial zonotope Z2.
%
% Syntax:
%    Z = ExactMulti(Z1, Z2, system_info)
%
% Inputs:
%    Z1          - conPolyZono representing vectorized CMZ/CPMZ of size nx x (nx+nu)
%    Z2          - conPolyZono representing state-input set of dimension (nx+nu)
%    system_info - struct with field nx (state dimension)
%
% Outputs:
%    Z           - resulting conPolyZono of dimension nx

%------------- BEGIN CODE --------------
nx = system_info.nx;

if ~isempty(Z1.c)
    total_cols = size(Z1.c, 1) / nx;
elseif ~isempty(Z1.G)
    total_cols = size(Z1.G, 1) / nx;
else
    error('ExactMulti:BadInput', 'Both Z1.c and Z1.G are empty.');
end
if abs(total_cols - round(total_cols)) > 1e-12
    error('ExactMulti:DimMismatch', 'size(Z1.c or Z1.G, 1) must be divisible by nx.');
end
total_cols = round(total_cols);
nu = total_cols - nx;

% Unvectorize center matrix C1
Z1C = [];
if ~isempty(Z1.c)
    Z1C = reshape(Z1.c, nx, nx + nu);
end

% Unvectorize generator matrices G1{i}
Z1G = {};
if ~isempty(Z1.G)
    for i = 1:size(Z1.G, 2)
        Z1G{i} = reshape(Z1.G(:, i), nx, nx + nu);
    end
end
gamma = numel(Z1G);

% Constraint columns and offset of Z1
Z1A = {};
if ~isempty(Z1.A)
    for i = 1:size(Z1.A, 2)
        Z1A{i} = reshape(Z1.A(:, i), [], 1);
    end
end
Z1B = [];
if ~isempty(Z1.b)
    Z1B = reshape(Z1.b, [], 1);
end

% Resulting center C1 * c2
if ~isempty(Z1C) && ~isempty(Z2.c)
    newcen = Z1C * Z2.c;
else
    newcen = zeros(nx, 1);
end

% Convert any independent generators of Z2 (e.g., created by reduce()) into
% fresh dependent generators so they are not dropped during multiplication
nGI2 = size(Z2.GI, 2);
if nGI2 > 0
    G2      = [Z2.G, Z2.GI];
    max_id  = max([0; Z1.id(:); Z2.id(:)]);
    id_GI2  = (max_id + 1 : max_id + nGI2).';
    id2_vec = [Z2.id(:); id_GI2];
    E2      = blkdiag(padRowsToId(Z2.E, Z2.id(:)), eye(nGI2));
    EC2     = [padRowsToId(Z2.EC, Z2.id(:)); zeros(nGI2, size(Z2.EC, 2))];
else
    G2      = Z2.G;
    id2_vec = Z2.id(:);
    E2      = padRowsToId(Z2.E, id2_vec);
    EC2     = padRowsToId(Z2.EC, id2_vec);
end

% Merge factor IDs and align exponent matrices (handles empty E/EC safely)
id1 = Z1.id(:).';
id2 = id2_vec.';
idOut = [id1, setdiff(id2, id1, 'stable')];

E1  = padRowsToId(Z1.E,  id1);
EC1 = padRowsToId(Z1.EC, id1);

E1Com  = remapRowsToId(E1,  id1, idOut);
E2Com  = remapRowsToId(E2,  id2, idOut);
EC1Com = remapRowsToId(EC1, id1, idOut);
EC2Com = remapRowsToId(EC2, id2, idOut);

tol = 1e-12;
newGen = {};
newE = [];

% G1 * c2
if ~isempty(Z2.c) && ~isempty(Z1G)
    for i = 1:gamma
        g = Z1G{i} * Z2.c;
        if any(abs(g) > tol)
            newGen{end + 1} = g;
            if ~isempty(E1Com)
                newE = [newE, E1Com(:, i)];
            end
        end
    end
end

% C1 * G2
if ~isempty(Z1C) && ~isempty(G2)
    for k = 1:size(G2, 2)
        g = Z1C * G2(:, k);
        if any(abs(g) > tol)
            newGen{end + 1} = g;
            if ~isempty(E2Com)
                newE = [newE, E2Com(:, k)];
            end
        end
    end
end

% G1 * G2
if ~isempty(Z1G) && ~isempty(G2)
    for i = 1:gamma
        for k = 1:size(G2, 2)
            g = Z1G{i} * G2(:, k);
            if any(abs(g) > tol)
                newGen{end + 1} = g;
                if ~isempty(E1Com) || ~isempty(E2Com)
                    e1 = zeros(size(E1Com, 1), 1);
                    e2 = e1;
                    if ~isempty(E1Com), e1 = E1Com(:, i); end
                    if ~isempty(E2Com), e2 = E2Com(:, k); end
                    newE = [newE, e1 + e2];
                end
            end
        end
    end
end

MatnewGen = [];
if ~isempty(newGen)
    MatnewGen = cat(2, newGen{:});
end

% Block-diagonal constraint matrix newA
newA = [];
if ~isempty(Z1A) || ~isempty(Z2.A)
    leftA = [];
    if ~isempty(Z1A), leftA = cat(2, Z1A{:}); end
    rightA = Z2.A;
    r1 = size(leftA, 1);  mP = size(rightA, 1);
    g1 = size(leftA, 2);  qP = size(rightA, 2);

    top = leftA;  if r1 > 0 && qP > 0, top = [leftA, zeros(r1, qP)]; end
    bot = rightA; if mP > 0 && g1 > 0, bot = [zeros(mP, g1), rightA]; end
    newA = [top; bot];
end

% Stacked constraint offset newb = [Z1.b; Z2.b]
newb = [];
if ~isempty(Z1B), newb = Z1B; end
if ~isempty(Z2.b), newb = [newb; Z2.b]; end

% Concatenated constraint exponent matrix newEC
newEC = [];
if ~isempty(EC1Com) || ~isempty(EC2Com)
    if isempty(EC1Com), EC1Com = zeros(size(EC2Com, 1), 0); end
    if isempty(EC2Com), EC2Com = zeros(size(EC1Com, 1), 0); end
    newEC = [EC1Com, EC2Com];
end

% Pass idOut(:) as a column vector for CORA 2024+ compatibility
Z = conPolyZono(newcen, MatnewGen, newE, newA, newb, newEC, [], idOut(:));

end


function X = padRowsToId(X, id)
    r = numel(id);
    if isempty(X)
        X = zeros(r, 0);
        return;
    end
    if size(X, 1) < r
        X = [X; zeros(r - size(X, 1), size(X, 2))];
    elseif size(X, 1) > r
        X = X(1:r, :);
    end
end

function Xout = remapRowsToId(X, id_from, id_to)
    rTo = numel(id_to);
    if isempty(X)
        Xout = zeros(rTo, 0);
        return;
    end
    Xout = zeros(rTo, size(X, 2));
    [tf, loc] = ismember(id_to, id_from);
    Xout(tf, :) = X(loc(tf), :);
end
%------------- END OF CODE --------------
