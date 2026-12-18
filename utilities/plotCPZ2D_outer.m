function [han, pgon] = plotCPZ2D_outer(S, varargin)
% plotCPZ2D_outer - fast, formally sound 2D outer-approximation plot for
%    constrained polynomial zonotopes using constrained-zonotope enclosures
%    per split piece and Gurobi support-function LPs.
%
% Syntax:
%    han = plotCPZ2D_outer(S)
%    han = plotCPZ2D_outer(S, dims)
%    han = plotCPZ2D_outer(S, dims, varargin)
%    [han, pgon] = plotCPZ2D_outer(...)
%
% Inputs:
%    S        - contSet object (optimized for conPolyZono; other contSet
%               types delegate to CORA's plot)
%    dims     - 2-element vector of projection dimensions (default: [1, 2])
%    varargin - standard CORA/MATLAB plot options (LineSpec and Name-Value
%               pairs such as 'g', 'Filled', false, 'LineWidth', 1.5), plus
%               optional Name-Value pairs:
%                 <'Splits', k>    - number of refinement splits on
%                                    nonlinear factors (default: 2)
%                 <'NumDirs', K>   - number of halfspace template
%                                    directions per piece (default: 48;
%                                    rounded up to a multiple of 4)
%                 <'Tol', tol>     - optional relative area-drop stopping
%                                    tolerance (default: 0, disabled; stops
%                                    early after 2 consecutive rounds with
%                                    relative area drop < tol)
%                 <'Verbose', tf>  - print per-round split count, area, and
%                                    timing (default: false)
%
% Outputs:
%    han      - graphics handle (compatible with legend())
%    pgon     - MATLAB polyshape of the sound outer-approximation (useful
%               for computing outer 2D area via area(pgon))
%
% Method:
%    1. Projects S onto dims and lifts it into an equivalent (2 + m)-dim
%       polyZonotope P (keeping all m constraints coupled via shared
%       exponents).
%    2. Encloses each split piece P with a sound 2D conZonotope C(P) that
%       preserves all linear constraints exactly and relaxes only degree >= 2
%       monomials. Computes a sound outer 2D polygon of C(P) by intersecting
%       K supporting halfspaces solved with Gurobi (Sutherland-Hodgman
%       clipping). Infeasible pieces are pruned immediately.
%    3. Repeats 'Splits' rounds: splits boundary pieces along the dependent
%       factor with the largest total 2D generator norm across degree >= 2
%       monomials (splitDepFactor), which transfers half of the bilinear
%       coupling back into constrained degree-1 terms on each split.
%    4. Takes the polygon union of all surviving pieces (preserving
%       nonconvexity) and plots with CORA's plotPolygon.
%
% See also: plotCPZ2D, contSet/plot, conPolyZono/conZonotope

%------------- BEGIN CODE --------------

% Parse dims and plot options identically to contSet/plot
dims = setDefaultValues({[1, 2]}, varargin);
inputArgsCheck({{S, 'att', 'contSet'};
                {dims, 'att', 'numeric', {'nonempty', 'integer', 'positive', 'vector'}}});

if length(dims) ~= 2
    throw(CORAerror('CORA:wrongValue', 'second', 'must specify exactly 2 dimensions.'));
end

NVpairs = varargin(2:end);
[NVpairs, splits]  = readNameValuePair(NVpairs, 'Splits',  'isscalar',  2);
[NVpairs, numDirs] = readNameValuePair(NVpairs, 'NumDirs', 'isscalar',  48);
[NVpairs, relTol]  = readNameValuePair(NVpairs, 'Tol',     'isscalar',  0);
[NVpairs, verbose] = readNameValuePair(NVpairs, 'Verbose', 'islogical', false);
NVpairs = readPlotOptions(NVpairs);

% Delegate non-conPolyZono sets directly to CORA's plot
if ~isa(S, 'conPolyZono')
    han = plot(S, dims, NVpairs{:});
    pgon = polyshape();
    if nargout == 0
        clear han;
    end
    return;
end

% Ensure numDirs is a multiple of 4 so cardinal axes (+/-e1, +/-e2) are exact
numDirs = max(4, 4 * ceil(numDirs / 4));
angles = linspace(0, 2 * pi, numDirs + 1);
angles = angles(1:end-1);
D = [cos(angles); sin(angles)];  % [2 x numDirs]

% Project to 2D (preserves all factors and constraints)
S2 = project(S, dims);

% Handle trivial point case
if isempty(S2.G) && isempty(S2.GI) && isempty(S2.A)
    pgon = polyshape();
    han = plotPolygon(S2.c, NVpairs{:});
    if nargout == 0
        clear han;
    end
    return;
end

% Lift to equivalent (2 + m)-dimensional polyZonotope (merges shared exponents)
cLift = [S2.c; -S2.b];
GLift = blkdiag(S2.G, S2.A);
ELift = [S2.E, S2.EC];
pZ = polyZonotope(cLift, GLift, [], ELift); % Merges shared exponents automatically.
GI = S2.GI;

% Turn off MATLAB polyshape cleanup warnings during union operations
warOrig = warning;
warning('off', 'MATLAB:polyshape:repairedBySimplify');
warning('off', 'MATLAB:polyshape:boundary3Points');

% Initial (splits = 0) sound conZonotope outer polygon
tRound = tic;
[poly0, V0, h0] = aux_pieceToOuterPolygon(pZ, GI, D);
if isempty(V0)
    warning(warOrig);
    pgon = polyshape();
    han = plotPolygon(double.empty(2, 0), NVpairs{:});
    if nargout == 0
        clear han;
    end
    return;
end

list = {struct('set', pZ, 'h', h0, 'poly', poly0)};
polyPrev = poly0;
areaPrev = area(polyPrev);
smallDropStreak = 0;

if verbose
    fprintf('  [plotCPZ2D_outer] Split %2d/%d | pieces: %4d | area: %.6g | %.2fs\n', ...
        0, splits, 1, areaPrev, toc(tRound));
end

% Iterative refinement by splitting dominant nonlinear factors
for sIter = 1:splits
    tRound = tic;
    listNext = {};
    polyVec  = polyshape.empty(1, 0);
    numSplit = 0;

    % Extract all boundary edges of the current union once per round
    [P1, P2] = aux_extractBoundaryEdges(polyPrev);
    D_P1 = D' * P1;          % [K x M]
    D_dP = D' * (P2 - P1);   % [K x M]

    for j = 1:length(list)
        piece = list{j};

        % Exact boundary test: piece touches boundary iff its halfspace
        % polygon {x : D'*x <= piece.h} intersects any boundary edge [P1, P2]
        onBoundary = (length(list) < 4) || aux_touchesBoundary(D_P1, D_dP, piece.h, 1e-8);

        factorId = [];
        if onBoundary
            factorId = aux_chooseNonlinearFactor(piece.set);
        end

        if ~isempty(factorId)
            numSplit = numSplit + 1;
            children = splitDepFactor(piece.set, factorId);
            for cIdx = 1:numel(children)
                [polyC, VC, hC] = aux_pieceToOuterPolygon(children{cIdx}, GI, D);
                if ~isempty(VC)
                    listNext{end + 1} = struct('set', children{cIdx}, 'h', hC, 'poly', polyC); %#ok<AGROW>
                    polyVec(end + 1)  = polyC; %#ok<AGROW>
                end
            end
        else
            listNext{end + 1} = piece; %#ok<AGROW>
            polyVec(end + 1)  = piece.poly; %#ok<AGROW>
        end
    end

    if isempty(listNext)
        polyPrev = polyshape();
        break;
    end

    % Vectorized polyshape union in a single call
    if numel(polyVec) == 1
        polyAll = polyVec(1);
    else
        polyAll = union(polyVec);
    end

    areaCur = area(polyAll);
    relDrop = (areaPrev - areaCur) / max(areaPrev, eps);

    if verbose
        fprintf('  [plotCPZ2D_outer] Split %2d/%d | split %3d/%4d pieces | area: %.6g (%+.2f%%) | %.2fs\n', ...
            sIter, splits, numSplit, numel(listNext), areaCur, -100 * relDrop, toc(tRound));
    end

    list = listNext;
    polyPrev = polyAll;
    areaPrev = areaCur;

    % Stop early if nothing was split
    if numSplit == 0
        break;
    end

    % Optional relative area-drop stopping criterion (2 consecutive small drops)
    if relTol > 0
        if relDrop < relTol
            smallDropStreak = smallDropStreak + 1;
            if smallDropStreak >= 2
                if verbose
                    fprintf('  [plotCPZ2D_outer] Converged (relDrop < %.2g for 2 consecutive rounds).\n', relTol);
                end
                break;
            end
        else
            smallDropStreak = 0;
        end
    end
end

warning(warOrig);
pgon = polyPrev;

% Extract boundary vertices and render via CORA's plotPolygon
if isempty(pgon.Vertices)
    Vplot = double.empty(2, 0);
    han = plotPolygon(Vplot, NVpairs{:});
else
    Vplot = pgon.Vertices.';
    if size(Vplot, 2) > 1 && ~any(isnan(Vplot), 'all')
        Vplot = [Vplot, Vplot(:, 1)];
        han = plotPolygon(Vplot, NVpairs{:});
    else
        [NVpairs, ~] = readNameValuePair(NVpairs, 'CloseRegions');
        han = plotPolygon(Vplot, 'CloseRegions', true, NVpairs{:});
    end
end

if nargout == 0
    clear han;
end

end


% Auxiliary functions -----------------------------------------------------

function factorId = aux_chooseNonlinearFactor(pZ)
% Choose the dependent factor ID with the largest total 2D generator length
% across degree >= 2 monomials. Returns [] if no nonlinear monomials exist.
    E = pZ.E;
    if isempty(E)
        factorId = [];
        return;
    end

    nlCols = (sum(E, 1) >= 2);
    if ~any(nlCols)
        factorId = [];
        return;
    end

    w = vecnorm(pZ.G(1:2, nlCols), 2, 1);
    if all(w < 1e-14)
        % Fall back to full lifted norm if nonlinear terms only appear in constraints
        w = vecnorm(pZ.G(:, nlCols), 2, 1);
    end

    scores = double(E(:, nlCols) > 0) * w.';
    [maxScore, rBest] = max(scores);
    if maxScore < 1e-14
        factorId = [];
    else
        factorId = pZ.id(rBest);
    end
end


function [poly, V, h] = aux_pieceToOuterPolygon(pZ, GI, D)
% Enclose lifted polyZonotope pZ with a sound 2D conZonotope C(pZ) and
% compute a sound outer 2D polygon by intersecting K supporting halfspaces
% d_k' * x <= h_k solved with Gurobi.

    Z = zonotope(pZ);
    c2 = Z.c(1:2);
    G2 = Z.G(1:2, :);
    nG = size(G2, 2);
    m  = length(Z.c) - 2;
    K  = size(D, 2);

    h = zeros(K, 1);
    pad = 1e-9;  % Tiny outward safety padding (keeps clipping sound & non-degenerate)

    if m > 0 && nG > 0
        A_cZ = Z.G(3:end, :);
        b_cZ = -Z.c(3:end);

        % Drop all-zero constraint rows (checking consistency first)
        nzRows = any(A_cZ ~= 0, 2);
        if any(abs(b_cZ(~nzRows)) > 1e-8)
            poly = polyshape();
            V = double.empty(2, 0);
            h = [];
            return;
        end
        A_cZ = A_cZ(nzRows, :);
        b_cZ = b_cZ(nzRows);
        mEff = size(A_cZ, 1);
    else
        mEff = 0;
        if m > 0 && any(abs(Z.c(3:end)) > 1e-8)
            poly = polyshape();
            V = double.empty(2, 0);
            h = [];
            return;
        end
    end

    if mEff > 0
        % Separate constrained columns from unconstrained (all-zero in A_cZ) columns
        conCols  = any(A_cZ ~= 0, 1);
        freeCols = ~conCols;
        A_con = A_cZ(:, conCols);
        G_con = G2(:, conCols);
        G_free = G2(:, freeCols);
        nCon = size(A_con, 2);

        % Fast necessary feasibility check per constraint row (zero LPs)
        if any(abs(b_cZ) > sum(abs(A_con), 2) + 1e-8)
            poly = polyshape();
            V = double.empty(2, 0);
            h = [];
            return;
        end

        % Reuse one Gurobi LP model on ONLY the constrained columns
        lpModel.A     = sparse(A_con);
        lpModel.rhs   = full(double(b_cZ));
        lpModel.sense = repmat('=', mEff, 1);
        lpModel.lb    = -ones(nCon, 1);
        lpModel.ub    =  ones(nCon, 1);

        lpParams.OutputFlag = 0;
        lpParams.Method     = 1;
        lpParams.Threads    = 1;

        G_con_D = G_con' * D;  % [nCon x K]
        for k = 1:K
            lpModel.obj = -G_con_D(:, k);  % Minimize -(d' * G_con) * gamma_con
            res = gurobi(lpModel, lpParams);

            if strcmp(res.status, 'OPTIMAL')
                val = -res.objval;
            elseif strcmp(res.status, 'INFEASIBLE') || strcmp(res.status, 'INF_OR_UNBD')
                poly = polyshape();
                V = double.empty(2, 0);
                h = [];
                return;
            elseif isfield(res, 'x') && ~isempty(res.x)
                val = G_con_D(:, k).' * res.x;
            else
                % Sound fallback if solver hits a numerical warning
                val = sum(abs(G_con_D(:, k)));
            end

            h(k) = D(:, k)' * c2 + val;
        end

        % Add closed-form support function of unconstrained columns
        if ~isempty(G_free)
            h = h + sum(abs(G_free' * D), 1).';
        end
    else
        % Unconstrained closed-form support function
        h = (D' * c2) + sum(abs(G2' * D), 1).';
    end

    % Add exact independent-generator support function
    if ~isempty(GI)
        h = h + sum(abs(GI' * D), 1).';
    end
    h = h + pad;

    % Initialize CCW bounding rectangle from the 4 cardinal halfspaces
    xMax =  h(1);
    yMax =  h(K / 4 + 1);
    xMin = -h(K / 2 + 1);
    yMin = -h(3 * K / 4 + 1);

    V = [xMin, xMax, xMax, xMin;
         yMin, yMin, yMax, yMax];

    % Intersect with all remaining supporting halfspaces (Sutherland-Hodgman)
    for k = 1:K
        if k == 1 || k == K / 4 + 1 || k == K / 2 + 1 || k == 3 * K / 4 + 1
            continue;
        end
        V = aux_clipHalfplane(V, D(:, k), h(k));
        if isempty(V)
            poly = polyshape();
            h = [];
            return;
        end
    end

    poly = polyshape(V(1, :), V(2, :));
end


function Vout = aux_clipHalfplane(V, d, h)
% Exact Sutherland-Hodgman clipping of convex 2D polygon V [2 x nV]
% against the halfplane d' * x <= h.
    nV = size(V, 2);
    if nV == 0
        Vout = V;
        return;
    end

    s = d' * V - h;
    if all(s <= 0)
        Vout = V;
        return;
    end
    if all(s > 0)
        Vout = double.empty(2, 0);
        return;
    end

    Vout = zeros(2, 2 * nV);
    cnt = 0;
    for i = 1:nV
        j = mod(i, nV) + 1;
        si = s(i);
        sj = s(j);
        inI = (si <= 0);
        inJ = (sj <= 0);

        if inI
            cnt = cnt + 1;
            Vout(:, cnt) = V(:, i);
        end
        if inI ~= inJ
            t = -si / (sj - si);
            if t > 1e-14 && t < 1 - 1e-14
                cnt = cnt + 1;
                Vout(:, cnt) = V(:, i) + t * (V(:, j) - V(:, i));
            end
        end
    end
    Vout = Vout(:, 1:cnt);
end


function [P1, P2] = aux_extractBoundaryEdges(pgon)
% Extract all boundary line segments [P1(:,m), P2(:,m)] of a MATLAB
% polyshape (handles multiple regions and holes separated by NaN rows).
    V = pgon.Vertices;
    if isempty(V)
        P1 = double.empty(2, 0);
        P2 = double.empty(2, 0);
        return;
    end

    nanIdx = find(any(isnan(V), 2));
    starts = [1; nanIdx + 1];
    ends   = [nanIdx - 1; size(V, 1)];

    P1 = zeros(2, size(V, 1));
    P2 = zeros(2, size(V, 1));
    cnt = 0;

    for r = 1:length(starts)
        i1 = starts(r);
        i2 = ends(r);
        len = i2 - i1 + 1;
        if len < 2
            continue;
        end
        loopV = V(i1:i2, :).';
        P1(:, cnt + 1 : cnt + len) = loopV;
        P2(:, cnt + 1 : cnt + len) = [loopV(:, 2:end), loopV(:, 1)];
        cnt = cnt + len;
    end
    P1 = P1(:, 1:cnt);
    P2 = P2(:, 1:cnt);
end


function tf = aux_touchesBoundary(D_P1, D_dP, h, tol)
% Exact Cyrus-Beck test: returns true iff convex polygon {x : D' * x <= h}
% intersects any boundary line segment [P1(:,m), P2(:,m)] (within tol).
% D_P1 = D' * P1 [K x M], D_dP = D' * (P2 - P1) [K x M], h [K x 1].
    M = size(D_P1, 2);
    if M == 0 || isempty(h)
        tf = true;
        return;
    end

    R = (h + tol) - D_P1;   % [K x M]
    epsA = 1e-13;

    % Check parallel halfplanes violated by an edge
    parMask = abs(D_dP) <= epsA;
    disjoint = any(parMask & (R < 0), 1);  % [1 x M]

    if all(disjoint)
        tf = false;
        return;
    end

    % Clip remaining candidate edges against non-parallel halfplanes
    A = D_dP(:, ~disjoint);
    R = R(:, ~disjoint);

    pos = A >  epsA;
    neg = A < -epsA;

    tMaxMat = ones(size(A));
    tMaxMat(pos) = R(pos) ./ A(pos);
    tMax = min(tMaxMat, [], 1);

    tMinMat = zeros(size(A));
    tMinMat(neg) = R(neg) ./ A(neg);
    tMin = max(tMinMat, [], 1);

    tf = any(tMin <= tMax + 1e-12);
end


%------------- END OF CODE --------------
