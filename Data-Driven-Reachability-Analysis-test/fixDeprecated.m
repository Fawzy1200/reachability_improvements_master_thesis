% --- MATLAB Recursive Batch Text Replacement Script ---

% 1. Define the target directory relative to your working directory
targetDir = 'thesis_evaluation'; 

% 2. Get a list of all MATLAB (.m) files recursively
fileList = dir(fullfile(targetDir, '**', '*.m'));

if isempty(fileList)
    disp('No .m files found in the specified directory or its subfolders.');
    return;
end

% 3. Loop through each file
for i = 1:length(fileList)
    currentFile = fullfile(fileList(i).folder, fileList(i).name);
    textData = fileread(currentFile);
    
    % --- Apply replacements ---
    
    % 1. .G(:, :,  ... ) -> .G(:, :, ...)
    textData = regexprep(textData, '\.generator\{([^}]+)\}', '.G(:, :, $1)');
    
    % 2. numgens(variable) -> numgens(variable)
    textData = regexprep(textData, '([a-zA-Z0-9_.(),{}]+)\.gens(?![a-zA-Z0-9_])', 'numgens($1)');
    
    % 3. .c -> .c
    textData = regexprep(textData, '\.Z\(:,\s*1\s*\)', '.c');
    
    % 4. .G -> .G
    textData = regexprep(textData, '\.Z\(:,\s*2:end\s*\)', '.G');
    
    % 5. .G(:, variable) -> .G(:, variable) 
    % (Captures any variable name like j, i, k, idx and removes the +1)
    textData = regexprep(textData, '\.Z\(:,\s*([a-zA-Z0-9_]+)\s*\+\s*1\s*\)', '.G(:, $1)');
    
    % --- Write the updated text back to the file ---
    fid = fopen(currentFile, 'w');
    if fid == -1
        warning('Cannot open %s for writing. Skipping file.', currentFile);
        continue;
    end
    fprintf(fid, '%s', textData);
    fclose(fid);
    
    fprintf('Processed: %s (in %s)\n', fileList(i).name, fileList(i).folder);
end

disp('Recursive batch replacement completed successfully!');