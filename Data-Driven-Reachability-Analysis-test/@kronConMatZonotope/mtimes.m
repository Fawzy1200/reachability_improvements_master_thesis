function cMZ = mtimes(factor1,factor2)
% mtimes - Overloaded '.*' operator for the multiplication of a matrix or an
%          interval matrix with a constrained matrix zonotope
%
% Syntax:
%    cZ = times(cmz,cZ)
%
% Inputs:
%    cmz - constrained matrix zonotope
%    cz - conZonotope or zonotope object
%
% Outputs:
%    cZ - constrained zonotpe after multiplication
%
% Example:
%
%    G = [0 1 0 1;0 1 2 -1];
%    A = [-2 1 -1];
%    b = 2;
%    cz = conZonotope(Z,A,b);
%    cMul = [3 1;2 4] * cz;
%
%    hold on
%    plot(cZono,[1,2],'r');
%    plot(cMul,[1,2],'b');
%
% Other m-files required: none
% Subfunctions: none
% MAT-files required: none
%
% See also: plus

% Author:       Amr Alanwar
% Written:
% Last update:  ---
% Last revision:---

%------------- BEGIN CODE --------------

if isa(factor2,'conZonotope')
    if isempty(factor2.A)
        matrixczono = factor1;
        zono = zonotope(factor2.c, factor2.G);
        cMZ = matrixczono*zono;
    else
        cmz = factor1;
        cz = factor2;
        res_center = cmz.center * cz.c;
        n_cz_g = size(cz.G, 2);
        gen_count = numgens(cmz) + n_cz_g + numgens(cmz) * n_cz_g;
        res_gens = zeros(size(cmz.center, 1), gen_count);
        for i = 1:numgens(cmz)
            res_gens(:, i) = cmz.G(:, :, i) * cz.c;
        end
        res_gens(:, numgens(cmz)+1:numgens(cmz)+n_cz_g) = cmz.center * cz.G;
        counter = 1;
        for i = 1:numgens(cmz)
            for j = 1:n_cz_g
                res_gens(:, numgens(cmz) + n_cz_g + counter) = cmz.G(:, :, i) * cz.G(:, j);
                counter = counter + 1;
            end
        end
        A_hat = zeros(numel(cmz.A{1}), numgens(cmz));
        for i = 1:numgens(cmz)
            A_hat(:, i) = cmz.A{1, i}(:);
        end
        b_hat = cmz.B(:);
        A_kron = kron(A_hat, cz.A);
        b_kron = kron(b_hat, cz.b);
        res_A = zeros(size(A_hat, 1) + size(cz.A, 1) + size(A_kron, 1), size(A_hat, 2) + size(cz.A, 2) + size(A_kron, 2));
        res_A(1:size(A_hat, 1), 1:size(A_hat, 2)) = A_hat;
        res_A(size(A_hat, 1) + 1 : size(A_hat, 1) + size(cz.A, 1), size(A_hat, 2) + 1 : size(A_hat, 2) + size(cz.A, 2)) = cz.A;
        res_A(end-size(A_kron, 1)+1:end, end-size(A_kron, 2)+1:end) = A_kron;
        res_b = [b_hat; cz.b; b_kron];

        cMZ = conZonotope(res_center, res_gens, res_A, res_b);
    end
elseif isa(factor2,'zonotope')
    %same code as constrained zonotope with empty A
    matrixczono = factor1;
    czono = factor2;
    c_new = matrixczono.center * czono.c;
    G_new = matrixczono.center * czono.G;
   
    for i=1:numgens(matrixczono)
        %mat generators * center
        Zadd=matrixczono.G(:, :, i)*czono.c;
        G_new(:, end+1)=Zadd;
    end
    Amat =[];
    for j=1:length(factor1.A)
        Amat(:,j) = mat2vec(factor1.A{j}) ;
    end
    bmat = mat2vec(factor1.B); %*factor2.c];
    %noOfGen = numgens(matrixczono) + size(czono.G,2) +numgens(matrixczono) * size(czono.G,2);
    sizLeftZeros = size(czono.G,2);
    sizeRightZeros = numgens(matrixczono) * size(czono.G,2);
    Anew= [ zeros(size(Amat,1),sizLeftZeros),Amat,...
        zeros(size(Amat,1),sizeRightZeros)];
    %%
    Beta_matzono=minBeta(conZonotope(ones(2,1),ones(2,size(Amat,2)),Amat,bmat));
    
    index=1;
    for i =1:size(Amat,2)
        for j=1:size(czono.G,2)
            Beta_t(index) = Beta_matzono(i)*interval(-1,1);%noneed for multiplication
            temp = Beta_t(index);
            maxfac(index) = max(abs(temp.inf),abs(temp.sup));
            index = index+1;
        end
    end
    index=1;
    for i=1:numgens(matrixczono)
        %generators * generators
        for j=1:size(czono.G,2)
            Zadd=matrixczono.G(:, :, i)*czono.G(:, j)*maxfac(index);
            G_new(:,end+1)=Zadd;
            index = index+1;
        end
    end

    cMZ = conZonotope(c_new, G_new, Anew, bmat);
elseif  isnumeric(factor2)
    cMZCenGen = mtimes@matZonotope(factor1,factor2);
    cMZ = kronConMatZonotope(cMZCenGen.C,cMZCenGen.G,factor1.A,factor1.B);
else
    cMZ = mtimes@matZonotope(factor1,factor2);
end

%------------- END OF CODE --------------