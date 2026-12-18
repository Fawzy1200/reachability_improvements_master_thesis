function Dksi = minBeta(obj)    
% ksi_optimizer - determine the tighend domains for the zonotope factors
%                 ksi by solving a linear program
%
% Syntax:  
%    Dksi = ksi_optimizer(obj)
%
% Inputs:
%    obj - constrained zonotope object
%
% Outputs:
%    Dksi - new tighend domains for the zonotope factors (class: interval)
%
% Other m-files required: none
% Subfunctions: none
% MAT-files required: none
%
% See also: ---
%
% References: 
%   [1] J. Scott et al. "Constrained zonotope: A new tool for set-based
%       estimation and fault detection"

% Author:       Dmitry Grebenyuk, Niklas Kochdumper
% Written:      11-May-2018
% Last update:  ---
% Last revision:---

%------------- BEGIN CODE --------------

    if ~isempty(obj.A)
        
        % object properties  
        n = size(obj.A, 2);

        % Gurobi model: A * ksi = b, ksi in [-1, 1]
        model = struct();
        model.A = sparse(obj.A);
        model.rhs = obj.b;
        model.sense = '=';
        model.modelsense = 'min';
        model.lb = -ones(n, 1);
        model.ub = ones(n, 1);

        params = struct();
        params.OutputFlag = 0;
        params.Method = 1;
        params.Threads = 1;

        ksi_l = zeros(n, 1);
        ksi_u = zeros(n, 1);
        f = zeros(n, 1);

        for i = 1:n
            % minimize ksi_i (Equation (25) in [1])
            f(i) = 1;
            model.obj = f;
            res_min = gurobi(model, params);
            ksi_l(i) = res_min.objval;

            % maximize ksi_i (Equation (26) in [1])
            f(i) = -1;
            model.obj = f;
            res_max = gurobi(model, params);
            ksi_u(i) = -res_max.objval;

            f(i) = 0;
        end

        ksi_u = max(ksi_u, ksi_l);
        Dksi = interval(ksi_l, ksi_u);


    else        % no constraints -> return unit-cube as domain for ksi

        n = size(obj.Z,2)-1;
        Dksi = interval(-ones(n,1),ones(n,1));
    end
    
end   

%------------- END OF CODE --------------