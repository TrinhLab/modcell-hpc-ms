function OK = BuildMPS(A, b, Aeq, beq, cost, L, U, PbName, varargin)
% mcBuildMPSUsage:
% OK = mcBuildMPS(A, b, Aeq, beq, cost, L, U, PbName, 'VarNames', rxns, ...
%                     'EqtNames', eqts, 'EleNames', ineqs, 'MPSfilename', 'model.mps');

    %% 1. Parse and Validate Inputs
    p = inputParser;
    addParameter(p, 'VarNames', {}, @iscell);
    addParameter(p, 'EqtNames', {}, @iscell);
    addParameter(p, 'EleNames', {}, @iscell);
    addParameter(p, 'MPSfilename', 'model.mps', @ischar);
    addParameter(p, 'Integer', [], @isnumeric);
    addParameter(p, 'Binary', [], @isnumeric);
    parse(p, varargin{:});

    opts = p.Results;
    filename = opts.MPSfilename;

    % Basic Dimension checks
    nvar = max([size(A,2), size(Aeq,2), length(cost)]);
    nle  = size(A, 1);
    neq  = size(Aeq, 1);

    if isempty(cost), cost = zeros(nvar, 1); else, cost = cost(:); end
    if isempty(L), L = -inf(nvar, 1); else, L = L(:); end
    if isempty(U), U = inf(nvar, 1); else, U = U(:); end
    if isscalar(L), L = repmat(L, nvar, 1); end
    if isscalar(U), U = repmat(U, nvar, 1); end

    %% 2. Generate Default Names if Missing
    if isempty(opts.VarNames)
        varNames = arrayfun(@(x) sprintf('X%d', x), 1:nvar, 'UniformOutput', false);
    else
        varNames = opts.VarNames(:)';
    end

    if isempty(opts.EqtNames)
        eqtNames = arrayfun(@(x) sprintf('EQ%d', x), 1:neq, 'UniformOutput', false);
    else
        eqtNames = opts.EqtNames(:)';
    end

    if isempty(opts.EleNames)
        eleNames = arrayfun(@(x) sprintf('LE%d', x), 1:nle, 'UniformOutput', false);
    else
        eleNames = opts.EleNames(:)';
    end

    if nargin < 8 || isempty(PbName)
        PbName = 'MODEL';
    end

    %% 3. Robust Name Sanitization for Free MPS
    % Replaces all whitespace characters (spaces, tabs) with '_'
    sanitize = @(str) regexprep(strtrim(str), '\s+', '_');

    PbName   = sanitize(PbName);
    varNames = cellfun(sanitize, varNames, 'UniformOutput', false);
    eqtNames = cellfun(sanitize, eqtNames, 'UniformOutput', false);
    eleNames = cellfun(sanitize, eleNames, 'UniformOutput', false);

    %% 4. Construct Constraint Matrix & Row Mapping
    M = [cost'; Aeq; A];
    rowNames = [{'COST'}, eqtNames, eleNames];
    rowTypes = ['N', repmat('E', 1, neq), repmat('L', 1, nle)];

    %% 5. Write to File
    fid = fopen(filename, 'W');
    if fid == -1
        warning('writeFreeMPS:FileError', 'Could not open file %s for writing.', filename);
        OK = false;
        return;
    end

    % 5.1 NAME SECTION
    fprintf(fid, 'NAME          %s\n', PbName);

    % 5.2 ROWS SECTION
    fprintf(fid, 'ROWS\n');
    for i = 1:length(rowTypes)
        fprintf(fid, ' %c  %s\n', rowTypes(i), rowNames{i});
    end

    % 5.3 COLUMNS SECTION
    fprintf(fid, 'COLUMNS\n');
    
    if ~issparse(M)
        M = sparse(M);
    end
    [rIdx, cIdx, vals] = find(M);

    is_int = false(1, nvar);
    if ~isempty(opts.Integer), is_int(opts.Integer) = true; end
    
    is_bin = false(1, nvar);
    if ~isempty(opts.Binary),  is_bin(opts.Binary)  = true; end

    current_col = 0;
    for k = 1:length(vals)
        col = cIdx(k);
        row = rIdx(k);
        val = vals(k);

        % Integer marker logic with correct MATLAB quote escaping ('' instead of \')
        if col ~= current_col
            if current_col > 0 && is_int(current_col)
                fprintf(fid, '    MARKEND   ''MARKER''                 ''INTEND''\n');
            end
            if is_int(col)
                fprintf(fid, '    MARKSTRT  ''MARKER''                 ''INTORG''\n');
            end
            current_col = col;
        end

        fprintf(fid, '    %s  %s  %.16g\n', varNames{col}, rowNames{row}, val);
    end
    if current_col > 0 && is_int(current_col)
        fprintf(fid, '    MARKEND   ''MARKER''                 ''INTEND''\n');
    end

    % 5.4 RHS SECTION
    fprintf(fid, 'RHS\n');
    rhs_vals = [0; beq(:); b(:)];
    nonZeroRHS = find(rhs_vals ~= 0);
    for i = 1:length(nonZeroRHS)
        idx = nonZeroRHS(i);
        fprintf(fid, '    RHS1  %s  %.16g\n', rowNames{idx}, rhs_vals(idx));
    end

    % 5.5 BOUNDS SECTION
    fprintf(fid, 'BOUNDS\n');
    for j = 1:nvar
        vName = varNames{j};
        lb = L(j);
        ub = U(j);

        if is_bin(j)
            fprintf(fid, ' BV BND1  %s\n', vName);
            continue;
        end

        if lb == -inf && ub == inf
            fprintf(fid, ' FR BND1  %s\n', vName);
        else
            if lb ~= 0 && lb ~= -inf
                if is_int(j)
                    fprintf(fid, ' LI BND1  %s  %.16g\n', vName, lb);
                else
                    fprintf(fid, ' LO BND1  %s  %.16g\n', vName, lb);
                end
            elseif lb == -inf
                fprintf(fid, ' MI BND1  %s\n', vName);
            end

            if ub ~= inf
                if is_int(j)
                    fprintf(fid, ' UI BND1  %s  %.16g\n', vName, ub);
                else
                    fprintf(fid, ' UP BND1  %s  %.16g\n', vName, ub);
                end
            end
        end
    end

    % 5.6 ENDATA
    fprintf(fid, 'ENDATA\n');
    fclose(fid);
    OK = true;
end