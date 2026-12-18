% Dimensions
gamma = size(A_hat, 2);
% Equality constraints: A_hat * x = b_hat
He = A_hat;
Ke = b_hat;
H = [ eye(gamma); 
     -eye(gamma) ];
K = [ ones(gamma, 1); 
      ones(gamma, 1) ];

exact_poly = polytope(H, K, He, Ke);
% Number of approximation models
num_approx = length(coeff_zono);

% Generate 3 random dimension pairs by selecting 6 distinct dimensions 
% from the total available dimensions (gamma)
rand_dims = randperm(gamma, 6);
pair1 = rand_dims(1:2);
pair2 = rand_dims(3:4);
pair3 = rand_dims(5:6);

fig = figure;
% Dynamically set the grid to have 'num_approx' rows and 3 columns
tiledlayout(num_approx, 3, 'TileSpacing', 'loose', 'Padding', 'compact');
for i = 1:num_approx
    % --- Column 1: Random Pair 1 ---
    nexttile;
    coeff_zono{i}.plot(pair1);
    hold on;
    exact_poly.plot(pair1);
    xlabel(sprintf('Dim %d', pair1(1)));
    
    % Multi-line ylabel to show the method name in bold above the dimension
    ylabel({sprintf('\\textbf{%s}', methods{i}), sprintf('Dim %d', pair1(2))}, 'Interpreter', 'latex', 'FontSize', 12); 
    hold off;
    
    % --- Column 2: Random Pair 2 ---
    nexttile;
    coeff_zono{i}.plot(pair2);
    hold on;
    exact_poly.plot(pair2);
    
    % Only render the legend on the top row's middle plot to prevent clutter
    if i == 1
        legend('Over-approximating zonotope $\mathcal{Z}_\xi$', 'Exact coefficient space $\Xi$', ...
            'Interpreter', 'latex', 'Location', 'best', 'FontSize', 12);
    end
    
    xlabel(sprintf('Dim %d', pair2(1)));
    ylabel(sprintf('Dim %d', pair2(2)));
    hold off;
    
    % --- Column 3: Random Pair 3 ---
    nexttile;
    coeff_zono{i}.plot(pair3);
    hold on;
    exact_poly.plot(pair3);
    xlabel(sprintf('Dim %d', pair3(1)));
    ylabel(sprintf('Dim %d', pair3(2)));
    hold off;
end
%savefig(fig, 'coef');
%exportgraphics(fig, 'test.pdf', 'ContentType', 'vector');