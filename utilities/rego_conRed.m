function approx_cZ = rego_conRed(cZ, target_nc, rescale_flag)
    % approx_cZ = aux_redConRed(cZ);
    approx_cZ = rescale(cZ, 'iter').compact_('zeros',eps);

    while size(approx_cZ.A, 1) > target_nc
        weight = inf;
        iter_cZ = approx_cZ; 
        
        for i = 1:size(approx_cZ.A, 1)
            [~, j] = max(abs(approx_cZ.A(i, :)));
            val_A = approx_cZ.A(i, j);
            
            % Efficient outer-product calculations avoiding explicit E_ji construction
            col_G = approx_cZ.G(:, j);
            col_A = approx_cZ.A(:, j);
            row_A = approx_cZ.A(i, :);
            
            % Apply constraint reduction (Lemma 6)
            tilde_G = approx_cZ.G - (col_G * row_A) / val_A;
            tilde_c = approx_cZ.c + (col_G * approx_cZ.b(i)) / val_A;
            tilde_A = approx_cZ.A - (col_A * row_A) / val_A;
            tilde_b = approx_cZ.b - (col_A * approx_cZ.b(i)) / val_A;
            
            % Remove respective row and column
            tilde_G(:, j) = [];
            tilde_A(i, :) = [];
            tilde_A(:, j) = [];
            tilde_b(i, :) = [];
            
            % Overapproximate using Lemmas 1 and 3
            scale_factor = max(1, sqrt(size(tilde_G, 2)));
            bar_G = scale_factor * tilde_G;
            bar_A = scale_factor * tilde_A;
            
            t = pinv(bar_A) * tilde_b;
            T = sqrt(max(0, 1 - norm(t)^2)) * null(bar_A);
            
            ellips_G = bar_G * T;
            % if ~isequal(size(ellips_G), [30, 30])
            %     fprintf('Violated! null(bar_A): (%d, %d), ellips_G: (%d, %d)\n', size(T, 1), size(T, 2), size(ellips_G, 1), size(ellips_G, 2));
            % end
            new_weight = norm(ellips_G, 2);
            
            if new_weight < weight
                iter_cZ = conZonotope(tilde_c, tilde_G, tilde_A, tilde_b);
                weight = new_weight;
            end
        end

        % approx_cZ = iter_cZ;
        if ~isempty(iter_cZ.A) & rescale_flag
            approx_cZ = rescale(iter_cZ, 'iter');
        else
            approx_cZ = iter_cZ;
        end
    end
    approx_cZ = approx_cZ.compact_('zeros', eps);
end
