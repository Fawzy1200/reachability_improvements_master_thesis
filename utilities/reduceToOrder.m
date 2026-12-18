function S = reduceToOrder(S, method, order)
% reduceToOrder - reduces a zonotope, conZonotope, polyZonotope, or
%    conPolyZono to a consistent representation-size order cap without
%    modifying CORA's built-in reduce methods.
%
% Syntax:
%    S = reduceToOrder(S, method, order)
%
% Inputs:
%    S      - contSet object (zonotope, conZonotope, polyZonotope, conPolyZono)
%    method - reduction method string (e.g., 'girard', 'pca')
%    order  - target representation-size order cap:
%               * zonotope / polyZonotope : nG / n <= order
%               * conZonotope             : nG / n <= order  (raw generator cap)
%               * conPolyZono             : (h + q + z) / n <= order
%
% Outputs:
%    S      - reduced set object
%
% Constraint reduction:
%    Generator reduction alone cannot meet the cap when there are too many
%    constraints (conZonotope: nC > (order - 1) * n; conPolyZono:
%    z > (order - 1) * n). In that case constraints are reduced first:
%    linearly dependent rows of [A b] are removed (lossless), then
%    constraints are eliminated by solving them for one factor (outer
%    approximation, see aux_reduceConstraintsCZ / aux_reduceConstraintsCPZ).
%
% See also: zonotope/reduce, conZonotope/reduce, conPolyZono/reduce

%------------- BEGIN CODE --------------

if isa(S, 'conZonotope')
    S = aux_reduceCZ(S, method, order);
elseif isa(S, 'conPolyZono')
    S = aux_reduceCPZ(S, method, order);
else
    S = reduce(S, method, order);
end

end


% Auxiliary functions -----------------------------------------------------

function cZ = aux_reduceCZ(cZ, method, order)
% Reduce conZonotope by raw generator order nG / n <= order (delegating to
% CORA's conZonotope/reduce with the equivalent DoF order (order*n - nC)/n).

    cZ = compact_(cZ, 'zeros', eps);
    n  = dim(cZ);
    nG = size(cZ.G, 2);
    nC = size(cZ.A, 1);

    if nG <= order * n
        return;
    end

    if nC == 0
        cZ = reduce(cZ, method, order);
        return;
    end

    % Generator reduction cannot go below n + nC generators (DoF order 1).
    % If the target is below that, first eliminate constraints until
    % nC <= (order - 1) * n. Each elimination also removes one generator.
    nCmax = max(0, floor((order - 1) * n));
    if nC > nCmax
        cZ = aux_reduceConstraintsCZ(cZ, nCmax);
        nG = size(cZ.G, 2);
        nC = size(cZ.A, 1);
        if nG <= order * n
            return;
        end
        if nC == 0
            cZ = reduce(cZ, method, order);
            return;
        end
    end

    order_dof = (order * n - nC) / n;
    if order_dof < 1
        warning('reduceToOrder:TooManyConstraints', ...
            ['conZonotope still has %d constraints for target %d generators (dim %d) ' ...
             'after constraint reduction; clamping DoF order to 1.'], ...
             nC, floor(order * n), n);
        order_dof = 1;
    end

    cZ = reduce(cZ, method, order_dof);
end


function cZ = aux_reduceConstraintsCZ(cZ, nCmax)
% Reduce a conZonotope to at most nCmax constraints (outer approximation).
%   1) Lossless: keep only linearly independent rows of [A b].
%   2) Lossy: eliminate constraint i together with factor j by solving
%      row i for xi_j (Scott et al. 2016, Eq. (27)/(29)). This drops the
%      bound |xi_j| <= 1, which is exact whenever row i already implies it.
%      The pivot (i, j) is chosen greedily by the cost r_ij * ||G(:, j)||,
%      where r_ij is how far the range of xi_j implied by row i (other
%      factors in [-1, 1]) reaches beyond [-1, 1]. This is a cheap,
%      vectorized surrogate for the Hausdorff estimate of
%      conZonotope/reduceConstraints, which is too slow for ~1e3 factors.

    c = cZ.c; G = cZ.G;
    [A, b] = aux_independentRows(cZ.A, cZ.b);
    A = sparse(A);   % constraint matrices of propagated sets are mostly zeros

    while size(A, 1) > nCmax
        [i, j] = aux_selectPivotCZ(A, b, G);
        if isempty(i)
            % No usable pivot (numerically zero rows): drop the surplus rows
            A = A(1:nCmax, :); b = b(1:nCmax);
            break;
        end

        a  = A(i, j);
        Ai = A(i, :) / a;
        bi = b(i) / a;
        c  = c + G(:, j) * bi;
        G  = G - G(:, j) * full(Ai);
        b  = b - full(A(:, j)) * bi;
        A  = A - A(:, j) * Ai;

        G(:, j) = []; A(:, j) = [];
        A(i, :) = []; b(i)    = [];
    end

    if isempty(A)
        cZ = conZonotope(c, G);
    else
        cZ = conZonotope(c, G, full(A), b);
    end
    cZ = compact_(cZ, 'zeros', eps);
end


function [i, j] = aux_selectPivotCZ(A, b, G)
% Pick the (constraint, factor) pair whose elimination adds the least
% over-approximation according to the single-row range surrogate.
% Only nonzero entries of A are candidate pivots.

    i = []; j = [];
    [ri, ci, v] = find(A);
    if isempty(v), return; end

    rowSum = full(sum(abs(A), 2));
    av     = abs(v);
    valid  = av > 1e-10 * rowSum(ri);

    rad = (rowSum(ri) - av) ./ av;          % radius of implied xi_j range
    mid = abs(b(ri)) ./ av;                 % |center| of implied xi_j range
    r   = max(0, mid + rad - 1);            % reach beyond [-1, 1]

    gNorm = sqrt(sum(G.^2, 1));
    w     = gNorm(ci);
    cost  = r .* (w(:) + 1e-6 * max([gNorm, 1]));
    cost(~valid) = Inf;

    [minCost, idx] = min(cost);
    if ~isfinite(minCost), return; end
    i = ri(idx); j = ci(idx);
end


function cPZ = aux_reduceCPZ(cPZ, method, order)
% Reduce conPolyZono so (h + q + z) / n <= order tightly, avoiding the
% conservative factor-of-2 under-shoot in CORA's conPolyZono/reduce.

    cPZ = compact_(cPZ, 'all', eps);

    % Strip any trivially-zero constraint rows (0 = 0) that CORA's
    % conPolyZono/compact_ does not remove
    if ~isempty(cPZ.A)
        zeroRows = ~any([cPZ.A, cPZ.b], 2);
        if any(zeroRows)
            cPZ.A(zeroRows, :) = [];
            cPZ.b(zeroRows)    = [];
        end
    end

    n = dim(cPZ);
    h = size(cPZ.G, 2);
    m = size(cPZ.A, 1);
    q = size(cPZ.GI, 2);
    z = size(cPZ.A, 2);

    if order * n >= h + q + z
        return;
    end

    % The lifted reduction below needs z <= (order - 1) * n (lifted order
    % >= 1). If the constraint part is too large, reduce constraints first.
    zMax = max(0, floor((order - 1) * n));
    if z > zMax && m > 0
        cPZ = aux_reduceConstraintsCPZ(cPZ, zMax);
        h = size(cPZ.G, 2);
        m = size(cPZ.A, 1);
        q = size(cPZ.GI, 2);
        z = size(cPZ.A, 2);
        if order * n >= h + q + z
            return;
        end
    end

    % Lift to equivalent (n + m)-dimensional polynomial zonotope
    c = [cPZ.c; -cPZ.b];
    G = blkdiag(cPZ.G, cPZ.A);
    E = [cPZ.E, cPZ.EC];

    GI = cPZ.GI;
    if ~isempty(GI)
        GI = [GI; zeros(m, size(GI, 2))];
    end

    pZ_orig = polyZonotope(c, G, GI, E, cPZ.id);
    pZ_orig = compact_(pZ_orig, 'all', eps);

    % Target L lifted columns so (L - m) + z <= order * n
    L = order * n + m - z;
    if L < n + m
        warning('reduceToOrder:CPZConstraintBudget', ...
            ['conPolyZono still has %d constraints and %d constraint columns for ' ...
             'target budget %d (dim %d) after constraint reduction; clamping ' ...
             'lifted order to 1.'], m, z, floor(order * n), n);
        L = n + m;
    end

    % Attempt once; if actual z_after causes slight overshoot, retry once on pZ_orig
    for attempt = 1:2
        order_lifted = max(1, L / (n + m));
        pZ_red = reduce(pZ_orig, method, order_lifted);
        cPZ_cand = aux_downliftCPZ(pZ_red, n, m, method);

        totalAfter = size(cPZ_cand.G, 2) + size(cPZ_cand.GI, 2) + size(cPZ_cand.A, 2);
        excess = totalAfter - order * n;
        if excess <= 0 || L <= n + m || attempt == 2
            cPZ = cPZ_cand;
            return;
        end
        L = max(n + m, L - excess);
    end
end


function cPZ = aux_reduceConstraintsCPZ(cPZ, zMax)
% Reduce a conPolyZono until it has at most zMax constraint columns
% (outer approximation).
%   1) Lossless: keep only linearly independent rows of [A b] (a row that
%      is a linear combination of other rows in monomial space is implied).
%   2) Lossy: pick constraint i and a factor xi_p that appears in row i as
%      a linear monomial and with degree <= 1 everywhere else. Solve row i
%      for xi_p and substitute the resulting polynomial into every
%      generator and constraint column containing xi_p (the same idea as
%      conPolyZono/reduceConstraints). The set stays a CPZ; only the bound
%      |xi_p| <= 1 is lost, which is exact if row i already implies it.
%      The pivot is chosen by the same single-row range surrogate as for
%      conZonotopes, weighted by the generator norm attached to xi_p.
%   3) Fallback when no such pivot exists: drop the row that frees the
%      most constraint columns (dropping a constraint is always sound).

    c  = cPZ.c;  G  = cPZ.G;  E  = cPZ.E;
    EC = cPZ.EC; GI = cPZ.GI; id = cPZ.id;
    [A, b] = aux_independentRows(cPZ.A, cPZ.b);
    [A, EC, b] = aux_cleanConstraints(A, EC, b);

    while size(A, 2) > zMax && ~isempty(A)
        [i, k] = aux_selectPivotCPZ(A, b, EC, G, E);

        if isempty(i)
            nz = A ~= 0;
            freed = nz * (sum(nz, 1) == 1)';
            [~, i] = max(freed);
            A(i, :) = []; b(i) = [];
        else
            p = find(EC(:, k));
            a = A(i, k);
            coefRow = -A(i, :) / a;
            coefRow(k) = 0;
            others = find(coefRow ~= 0);
            coef = [coefRow(others), b(i) / a];
            exps = [EC(:, others), zeros(size(EC, 1), 1)];

            A(i, :) = []; b(i) = [];
            [G, E]  = aux_substituteFactor(G, E, p, coef, exps);
            [A, EC] = aux_substituteFactor(A, EC, p, coef, exps);

            [E, G] = removeRedundantExponents(E, G);
            const = sum(E, 1) == 0;
            c = c + sum(G(:, const), 2);
            G(:, const) = []; E(:, const) = [];
            keep = any(G, 1);
            G = G(:, keep); E = E(:, keep);
        end

        [A, EC, b] = aux_cleanConstraints(A, EC, b);
    end

    % Remove factors that no longer appear anywhere
    used = any([E, EC] ~= 0, 2);
    E = E(used, :); id = id(used);
    if ~isempty(EC), EC = EC(used, :); end

    if isempty(A)
        A = []; b = []; EC = [];
    end
    cPZ = conPolyZono(c, G, E, A, b, EC, GI, id);
    cPZ = compact_(cPZ, 'all', eps);
end


function [i, k] = aux_selectPivotCPZ(A, b, EC, G, E)
% Select (row i, column k) with EC(:, k) = e_p such that xi_p has degree
% <= 1 in all monomials, minimizing r * ||generators containing xi_p||.

    i = []; k = [];
    degMax = max([E, EC], [], 2);
    linCols = find(sum(EC, 1) == 1);
    if isempty(linCols), return; end

    [pIdx, ~] = find(EC(:, linCols));
    ok = degMax(pIdx) <= 1;
    K = linCols(ok); pIdx = pIdx(ok);
    if isempty(K), return; end

    % Ranges of all constraint monomials: [0, 1] if all exponents are even,
    % [-1, 1] otherwise
    isEven = all(mod(EC, 2) == 0, 1);
    mMid = 0.5 * isEven;
    mRad = 1 - 0.5 * isEven;
    rowMid = A * mMid';
    rowRad = abs(A) * mRad';

    AK    = A(:, K);
    absAK = abs(AK);
    valid = absAK > 1e-10 * rowRad;

    mid = abs((b - rowMid) ./ AK);             % candidate columns are linear (mid 0, rad 1)
    rad = (rowRad - absAK) ./ absAK;
    r   = max(0, mid + rad - 1);

    if isempty(G)
        w = zeros(1, numel(K));
    else
        w = sqrt((E(pIdx, :) > 0) * sum(G.^2, 1)')';
    end
    cost = r .* (w + 1e-6 * max([w, 1]));
    cost(~valid) = Inf;

    [minCost, idx] = min(cost(:));
    if isempty(minCost) || ~isfinite(minCost), return; end
    [i, kk] = ind2sub(size(cost), idx);
    k = K(kk);
end


function [M, EM] = aux_substituteFactor(M, EM, p, coef, exps)
% Replace xi_p (degree 1) in the columns of M by sum_t coef(t) * xi^exps(:, t).

    J = find(EM(p, :) > 0);
    if isempty(J) || isempty(M), return; end

    T = numel(coef);
    Ebase = EM(:, J);
    Ebase(p, :) = 0;

    Mnew = kron(coef, M(:, J));
    Enew = kron(ones(1, T), Ebase) + kron(exps, ones(1, numel(J)));

    M(:, J) = []; EM(:, J) = [];
    M  = [M, Mnew];
    EM = [EM, Enew];
end


function [A, EC, b] = aux_cleanConstraints(A, EC, b)
% Merge constraint columns with equal exponents, move constant columns to
% b, and remove zero columns and trivial (0 = 0) rows.

    if isempty(A), A = []; EC = []; b = []; return; end

    [EC, A] = removeRedundantExponents(EC, A);
    const = sum(EC, 1) == 0;
    b = b - sum(A(:, const), 2);
    A(:, const) = []; EC(:, const) = [];

    keep = any(A, 1);
    A = A(:, keep); EC = EC(:, keep);

    zeroRows = ~any([A, b], 2);
    A(zeroRows, :) = []; b(zeroRows) = [];
    if isempty(A), A = []; EC = []; b = []; end
end


function [A, b] = aux_independentRows(A, b)
% Keep a subset of rows of [A b] spanning its row space. Removed rows are
% (numerically) implied by the kept ones, so the set is unchanged.

    if isempty(A), return; end
    [~, R, P] = qr([A, b]', 0);
    d = abs(diag(R));
    if isempty(d), return; end
    rk = sum(d > max(size(A)) * eps(max(d)) * 1e3);
    keep = sort(P(1:rk));
    A = A(keep, :); b = b(keep);
end


function cPZ = aux_downliftCPZ(pZ, n, m, method)
% Transform reduced (n + m)-dimensional polyZonotope back to conPolyZono
% (mirrors CORA's @conPolyZono/reduce.m lines 76-138).

    A = []; b = []; E_ = []; GI = [];

    if isempty(pZ.G) || all(all(abs(pZ.G(1:n, :)) < eps))
        pZ = aux_removeIndepGens(pZ);

        c = pZ.c(1:n); G = pZ.G(1:n, :); E = pZ.E;
        id = (1:length(pZ.id))' + max([0; pZ.id(:)]) + 1;
        if m > 0
            b = -pZ.c(n+1:end); A = pZ.G(n+1:end, :); E_ = pZ.E;
        end
    else
        c = pZ.c(1:n); G = pZ.G(1:n, :); E = pZ.E;
        GI = pZ.GI; id = pZ.id;

        if m > 0
            A = pZ.G(n+1:end, :); b = -pZ.c(n+1:end); E_ = pZ.E;
            Anew = GI(n+1:end, :);

            if strcmp(method, 'girard')
                [A, Anew] = aux_addUncertainty(A, G, pZ.E, Anew(:, end-m+1:end));
                if ~isempty(Anew)
                    A = [A, Anew];
                    E_ = blkdiag(E_, eye(size(Anew, 2)));
                    E  = [E; zeros(size(Anew, 2), size(E, 2))];
                    id = [id; (max([0; id(:)]) + 1 : max([0; id(:)]) + size(Anew, 2))'];
                end
            else
                ind = find(sum(abs(Anew), 1) > 0);
                ind_ = setdiff(1:size(Anew, 2), ind);
                Anew = Anew(:, ind);
                A  = [A, Anew];
                G  = [G, GI(1:n, ind)];
                GI = GI(:, ind_);
                E_ = blkdiag(E_, eye(size(Anew, 2)));
                E  = blkdiag(E, eye(size(Anew, 2)));
                id = [id; (max([0; id(:)]) + 1 : max([0; id(:)]) + size(Anew, 2))'];
            end
        end

        if ~isempty(GI)
            GI = GI(1:n, :);
        end
    end

    cPZ = conPolyZono(c, G, E, A, b, E_, GI, id);
    cPZ = compact_(cPZ, 'all', eps);

    % Strip any trivially-zero constraint rows (0 = 0) that CORA's
    % conPolyZono/compact_ does not remove
    if ~isempty(cPZ.A)
        zeroRows = ~any([cPZ.A, cPZ.b], 2);
        if any(zeroRows)
            cPZ.A(zeroRows, :) = [];
            cPZ.b(zeroRows)    = [];
        end
    end
end


function [A, Anew] = aux_addUncertainty(A, G, E, GI)
% Absorb independent constraint uncertainty into dependent constraint columns
% where possible (mirrors CORA's @conPolyZono/reduce.m lines 145-160).

    Anew = []; m = size(A, 1);
    ind = find(sum(E, 1) == 1 & sum(abs(G), 1) == 0 & sum(abs(A) > 0, 1) == 1);

    for i = 1:m
        index = find(abs(A(i, ind)) > 0);
        if ~isempty(index)
            A(i, ind(index(1))) = abs(A(i, ind(index(1)))) + abs(GI(i, i));
        else
            Anew = [Anew, GI(:, i)]; %#ok<AGROW>
        end
    end
end


function pZ = aux_removeIndepGens(pZ)
% Convert independent generators into dependent generators.

    G = [pZ.G, pZ.GI];
    E = blkdiag(pZ.E, eye(size(pZ.GI, 2)));

    if isempty(pZ.id)
        id = (1:size(pZ.GI, 2))';
    else
        maxId = max(pZ.id);
        id = [pZ.id; (maxId + 1 : maxId + size(pZ.GI, 2))'];
    end

    pZ = polyZonotope(pZ.c, G, [], E, id);
end

%------------- END OF CODE --------------
