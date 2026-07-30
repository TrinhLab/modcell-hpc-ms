function prodnet2txt(prodnet_path, design_objective, output_dir)
% PRODNET2TXT Converts key model information in prodnet datastructure to plain text files.
% Includes a file with candidates for deletion and a file for each production network in Free MPS format.
%
% Notes:
% - The appropriate objective, based on the overall design objective (e.g. wGCP) is set for the models.
% - MPS assumes minimization so all objectives are negated since ModCell assumes maximization.
% - Uses Free MPS format with full-length reaction and model IDs (no 7/8 character limits).

%% Parse inputs
if ~exist('design_objective', 'var') || isempty(design_objective)
    design_objective = 'wGCP';
end

if ~exist('output_dir', 'var') || isempty(output_dir)
    output_dir = '.';
end

% Ensure output directory exists
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

switch design_objective
    case {'wGCP', 'sGCP', 'lsGCP'}
        state = 'growth';
    case {'NGP'}
        state = 'nongrowth';
    otherwise
        error('Unknown design objective: %s', design_objective);
end

%% Load ProdNet Data
data = load(prodnet_path);
pn = data.prodnet;

%% Set state
pn.set_mip_state(design_objective, state, 0, 1);
pn.set_deletion_type('reactions', design_objective);

%% Sanitize IDs for Free MPS Format
% Free MPS allows long names, but prohibits spaces and illegal whitespace.
sanitize_id = @(str) regexprep(strtrim(str), '\s+', '_');

% 1) Sanitize Model IDs
og_model_ids = pn.prod_id(:);
new_model_ids = cellfun(sanitize_id, og_model_ids, 'UniformOutput', false);

if length(og_model_ids) ~= length(unique(new_model_ids))
    error('Sanitizing model IDs resulted in duplicates. Check original model IDs.');
end

% Save mapping for reference
writetable(table(og_model_ids, new_model_ids, 'VariableNames', {'Original_Model_ID', 'Sanitized_Model_ID'}), ...
    fullfile(output_dir, 'modelidmap.csv'));
pn.prod_id = new_model_ids;

% 2) Sanitize Reaction IDs across parent model and all production networks
all_ids = {};
for i = 1:length(pn.prod_id)
    all_ids = union(all_ids, pn.model_array(i).rxns);
end
all_ids = union(all_ids, pn.parent_model.rxns);

new_ids = cellfun(sanitize_id, all_ids, 'UniformOutput', false);

if length(all_ids) ~= length(unique(new_ids))
    error('Sanitizing reaction IDs resulted in duplicates. Check original reaction names.');
end

idmap = containers.Map(all_ids, new_ids);

% Update Parent Model reaction names
for j = 1:length(pn.parent_model.rxns)
    pn.parent_model.rxns{j} = idmap(pn.parent_model.rxns{j});
end

% Update Production Networks reaction names
for i = 1:length(pn.prod_id)
    for j = 1:length(pn.model_array(i).rxns)
        pn.model_array(i).rxns{j} = idmap(pn.model_array(i).rxns{j});
    end
end

% Save reaction mapping for reference
writetable(table(all_ids(:), new_ids(:), 'VariableNames', {'Original_Rxn_ID', 'Sanitized_Rxn_ID'}), ...
    fullfile(output_dir, 'rxnidmap.csv'));

%% Write Candidates
fileID = fopen(fullfile(output_dir, 'cand'), 'w');
for i = 1:length(pn.cand_ind)
    fprintf(fileID, '%s\n', pn.parent_model.rxns{pn.cand_ind(i)});
end
fclose(fileID);

%% Write Models and Related Info
fprintf('Writing model info.... \n');
for i = 1:length(pn.prod_id)
    mID = pn.prod_id{i};
    fprintf('\t%s\n', mID);
    model = pn.model_array(i);

    % Build full file paths inside output_dir
    mps_path   = fullfile(output_dir, [mID, '.mps']);
    ncand_path = fullfile(output_dir, [mID, '.ncand']);
    param_path = fullfile(output_dir, [mID, '.param']);

    % Export model using writeFreeMPS
    % A=[], b=[] (Inequalities), Aeq=model.S, beq=model.b (Equalities)
    OK = mcBuildMPS([], [], model.S, model.b, -model.c, model.lb, model.ub, mID, ...
        'VarNames', model.rxns, 'MPSfilename', mps_path);
    
    if ~OK
        warning('Something went wrong when building MPS file for model %s', mID);
    end

    % Write non-candidates
    fileID = fopen(ncand_path, 'w');
    ncand = setdiff(pn.parent_model.rxns(pn.cand_ind), model.rxns(model.candk));
    for j = 1:length(ncand)
        fprintf(fileID, '%s\n', ncand{j});
    end
    fclose(fileID);

    % Write parameters
    fileID = fopen(param_path, 'w');
    fprintf(fileID, 'prod_rxn_name=%s\n', model.rxns{model.product_secretion_ind});
    fprintf(fileID, 'max_prod_growth=%f\n', pn.max_product_rate_growth(i));
    fprintf(fileID, 'max_prod_non_growth=%f\n', pn.max_product_rate_nongrowth(i));
    fprintf(fileID, 'bio_rxn_name=%s\n', model.biomass_reaction_id);
    fclose(fileID);
end

end
