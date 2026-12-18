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
        common_dim = size(cmz.center, 2);
        lifted_cmz_center = [cmz.center; fix_cols_pad_zeros(-cmz.B, common_dim)];
        lifted_cmz_generators = zeros([size(lifted_cmz_center), numgens(cmz)]);
        for i = 1:numgens(cmz)
            lifted_cmz_generators(:, :, i) = [cmz.G(:, :, i); fix_cols_pad_zeros(cmz.A{i}, common_dim)];
        end
        lifted_cz_center = [cz.c fix_rows_pad_zeros(cz.b, common_dim)];
        cz_gen_count = size(cz.A, 2);
        lifted_cz_generators = zeros([size(lifted_cz_center), cz_gen_count]);
        for i = 1:cz_gen_count
            lifted_cz_generators(:, :, i) = [cz.G(:, i) fix_rows_pad_zeros(cz.A(:, i), common_dim)];
        end
        lifted_res = matZonotope(lifted_cmz_center, lifted_cmz_generators) * matZonotope(lifted_cz_center, lifted_cz_generators);

        res_len = size(cmz.center, 1);
        res_center = lifted_res.C(1:res_len, 1);
        res_generators = zeros(res_len, numgens(lifted_res));
        for i = 1:numgens(lifted_res)
            res_generators(:, i) = lifted_res.G(1:res_len, 1, i);
        end
        res_A = zeros(numel(lifted_res.center) - res_len, numgens(lifted_res));
        for i = 1:numgens(lifted_res)
            temp_top = lifted_res.G(1:res_len, 2:end, i);
            temp_bot = lifted_res.G(res_len+1:end, :, i);
            res_A(:, i) = [temp_top(:); temp_bot(:)];
        end
        temp_top = lifted_res.C(1:res_len, 2:end);
        temp_bot = lifted_res.C(res_len+1:end, :);
        res_B = [temp_top(:); temp_bot(:)];
        cMZ = conZonotope(res_center, res_generators, res_A, res_B);

        % Z_lifted = [cz.Z; -cz.b cz.A];
        % if size(C_lifted, 2) < size(Z_lifted, 1)
        %     diff = size(Z_lifted, 1) - size(C_lifted, 2);
        %     C_lifted = [C_lifted zeros(size(C_lifted, 1), diff)];
        %     for i = 1:numgens(cmz)
        %         G_lifted{i} = [G_lifted{i} zeros(size(C_lifted, 1), diff)];
        %     end
        % end
        % if size(C_lifted, 2) > size(Z_lifted, 1)
        %     diff = size(C_lifted, 2) - size(Z_lifted, 1);
        %     Z_lifted = [Z_lifted; zeros(diff, size(Z_lifted, 2))];
        % end
        % lifted_cmz = matZonotope(C_lifted, G_lifted);
        % lifted_cz = zonotope(Z_lifted);
        % lifted_res = lifted_cmz * lifted_cz;
        % res_len = size(cmz.center, 1);
        % res_Z = lifted_res.Z(1:res_len, :);
        % res_b = -lifted_res.Z(res_len+1:end, 1);
        % res_A = lifted_res.Z(res_len+1:end, 2:end);
        % cMZ = conZonotope(res_Z, res_A, res_b);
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
    cMZ = liftConMatZonotope(cMZCenGen.C,cMZCenGen.G,factor1.A,factor1.B);
else
    cMZ = mtimes@matZonotope(factor1,factor2);
end

end

function modified_mat = fix_cols_pad_zeros(input_mat, num_cols)
    v = input_mat.';
    v = v(:);
    num_rows = ceil(numel(v) / num_cols);
    target_len = num_rows * num_cols;
    v(target_len) = 0; % Pads remaining slots with zeros
    modified_mat = reshape(v, num_cols, num_rows).';
end

function modified_mat = fix_rows_pad_zeros(input_mat, num_rows)
    v = input_mat.';
    v = v(:);
    num_cols = ceil(numel(v) / num_rows);
    target_len = num_rows * num_cols;
    v(target_len) = 0; % Pads remaining slots with zeros
    modified_mat = reshape(v, num_cols, num_rows).';
end

%------------- END OF CODE --------------