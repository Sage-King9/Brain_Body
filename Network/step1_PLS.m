clear
clc
DataPath = pwd; % Run from the input directory for the cohort/site being analyzed.
ResultPath = fullfile(DataPath,'Results','Regi');
if ~isfolder(ResultPath), mkdir(ResultPath); end
cd(DataPath)

%% 挑选Taxon 20% 的人群上都有，且平均丰度>0.001
Taxon = xlsread('g_subID_ordered.xlsx');% Rows: taxa; columns: participants.
Taxon(end,:) =[];
Taxon(isnan(Taxon)) = 0;
num_samples = size(Taxon, 2);
min_presence = ceil(0.2 * num_samples);  % 至少 20% 样本
min_mean_abundance = 0.001;

presence_count = sum(Taxon > 0 & ~isnan(Taxon), 2);
mean_abundance = mean(Taxon, 2, 'omitnan');

idx = (presence_count >= min_presence) & ...
    (mean_abundance > min_mean_abundance);

Taxon_data = Taxon(idx, :);
save Taxon_data.mat Taxon_data

%% 进行菌群和影像的协变量
cd(DataPath)
load('Taxon_data.mat')
load('covariates.mat','covariates')
assert(size(covariates,1) == size(Taxon_data,2), ...
    'Microbial data and covariates must contain the same participants in the same order.');

[Y_res] = gretna_removal_covariate_effect(Taxon_data',covariates,2,Taxon_data',covariates);
Core_taxon= Y_res;
save Taxon_codata.mat Core_taxon

%% Regress covariates and run PLS for each regional imaging measure
% Each Regional_<metric>.mat contains <metric> (participants x regions).
% All inputs must already have matching participant order.
Mats = dir(fullfile(DataPath,'Regional_*.mat'));
assert(~isempty(Mats), 'No Regional_*.mat input files found.');

for inet = 1:numel(Mats)
    fname = Mats(inet).name;
    [~, stem] = fileparts(fname);
    metric = upper(stem(numel('Regional_')+1:end));
    source = load(fullfile(DataPath,fname));
    names = fieldnames(source);
    hit = strcmpi(names,metric);
    assert(nnz(hit) == 1, 'Expected a variable named %s in %s.', metric, fname);
    raw = source.(names{hit});
    assert(isnumeric(raw) && ismatrix(raw) && size(raw,1) == size(covariates,1), ...
        '%s must be a numeric participants-by-regions matrix matching the covariates.', fname);

    brain_data = gretna_removal_covariate_effect(raw,covariates,2,raw,covariates);
    base = ['Regional_' metric];
    save(fullfile(ResultPath,[base '.mat']),'brain_data');

    input = struct();
    input.brain_data = brain_data;
    input.behav_data = Core_taxon;
    input.grouping = ones(size(brain_data,1),1);
    input.group_names={'group 1'};
    input.behav_names = {'taxa'};
    for ii = 1:size(brain_data,2); input.img_names{ii,1} = ['img ' num2str(ii)]; end
    clear group

    %% ---------- Options for PLS ----------
    % --- Permutations & Bootstrapping ---
    pls_opts.nPerms = 10000;
    pls_opts.nBootstraps = 10000;

    pls_opts.normalization_img = 1;% 1: zscore across all subjects
    pls_opts.normalization_behav = 1;

    pls_opts.grouped_PLS = 0; % 0: PLS will computed over all subjects
    pls_opts.grouped_perm = 0;% 0: permutations ignoring grouping
    pls_opts.grouped_boot = 0;% 0: bootstrapping ignoring grouping
    pls_opts.boot_procrustes_mod = 2; % 2: average rotation of U and V
    pls_opts.save_boot_resampling=1;
    pls_opts.behav_type = 'behavior';

    %% ---------- Options for result saving and plotting ----------
    % --- path where to save the results ---
    save_opts.output_path = ResultPath;
    % save_opts.output_path = sprintf('./%s','gut_nSD');
    % save_opts.prefix = sprintf('myPLS_%s_norm%d-%d',pls_opts.behav_type,...
    %   pls_opts.normalization_img, pls_opts.normalization_behav);

    save_opts.prefix = sprintf('myPLS_%s_%s_norm%d-%d', ...
        base, ...
        pls_opts.behav_type, ...
        pls_opts.normalization_img, ...
        pls_opts.normalization_behav);

    % save_opts.prefix = sprintf('myPLS_%s_norm%d-%d',pls_opts.behav_type,...
    %    pls_opts.normalization_img, pls_opts.normalization_behav,inet);

    save_opts.grouped_plots = 0;
    save_opts.alpha = 0.1; % for the sake of the example data
    input.brain_data = input.brain_data(:,1:size(brain_data,2));
    save_opts.img_type = 'barPlot';
    save_opts.fig_pos_img = [440   606   560   192];
    save_opts.BSR_thres = [-2.3 2.3]; % negative and positive threshold for visualization of bootstrap ratios
    save_opts.load_thres = [-0.4 0.4]; % negative and positive threshold for visualization of loadings
    save_opts.mask_file = 'example_mask.nii'; % filename of binary mask that will constrain analysis
    save_opts.struct_file = 'example_struct.nii';
    save_opts.volume_orientation = 'axial'; %'axial','coronal','sagittal'
    save_opts.plot_boot_samples = 1; % binary variable indicating if bootstrap samples should be plotted in bar plots
    save_opts.errorbar_mode = 'CI'; % 'std' = plotting standard deviations; 'CI' = plotting 95% confidence intervals
    save_opts.hl_stable = 1; % binary variable indicating if stable bootstrap scores should be highlighted
    save_opts.fig_pos_behav = [440   606   320   192];

    %% Check all inputs for validity
    [input,pls_opts,save_opts] = myPLS_initialize(input,pls_opts,save_opts);
    res = myPLS_analysis(input,pls_opts);

    save(fullfile(save_opts.output_path,[save_opts.prefix '_res']),'res','-v7.3');
end

cd(DataPath)
