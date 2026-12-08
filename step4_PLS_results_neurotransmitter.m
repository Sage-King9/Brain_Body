clear
clc
% Run from the cohort/site input directory.
resultsDir = fullfile(pwd,'Results');
regiDir = fullfile(resultsDir,'Regi');
randDir = fullfile(resultsDir,'Rand_data');
%% Neurotransmitter maps
cd(regiDir)
S = load('Brain_Loading.mat');%% ALFF FCS GMV MSS
Loading = S.Loading;
Temp = Loading(:,1:3); % ALFF, FCS, GMV

cd(resultsDir)
S = load('PET_data.mat');
Data = S.New_PET;

nLoad = size(Temp,2);
nPET  = size(Data,2);

[r,~] = corr(abs(Temp),Data,'type','Spearman');

cd(randDir)
% If filenames do not contain metric labels, enter the exact three names below.
metricNames = {'ALFF','FCS','GMV'};
nullFiles = {'','',''};
Mats = dir('*brain_*.mat');
for i = 1:nLoad
    if isempty(nullFiles{i})
        pattern = ['(^|[^a-z])' metricNames{i} '([^a-z]|$)'];
        hit = ~cellfun(@isempty,regexpi({Mats.name},pattern,'once'));
        assert(nnz(hit)==1,'Specify the surrogate filename for %s in nullFiles.',metricNames{i});
        nullFiles{i} = Mats(hit).name;
    end
end
assert(numel(unique(nullFiles))==nLoad,'Use a different surrogate file for each metric.');

for i = 1:nLoad
    Rand = load(nullFiles{i});
    brain_rand = Rand.surrogate_maps;

    [r_rand,~]= corr(Data,abs(brain_rand)','type','Spearman');

    for j = 1:nPET
        p_spin(i,j) = sum(abs(r_rand(j,:))>= abs(r(i,j)))/10001;

    end
end


for i = 1:size(p_spin,1)
    Pin = gretna_FDR(p_spin(i,:),0.05);
    if isempty(Pin)
        FDR_p(1,i) = NaN; % No significant PET maps.
    else
        FDR_p(1,i) = Pin;
    end
end

cd(resultsDir)
save Data_transmitter_Loading.mat r p_spin FDR_p metricNames
%% Neurosynth 246
cd(regiDir)

map_num = nLoad;
term_num = 123;

data = zeros(246,map_num);
cd(regiDir)
load Brain_Loading.mat;%% ALFF FCS GMV MSS

Temp = Loading(:,1:3); % ALFF, FCS, GMV
data = Temp;

Permutation_times = 10000;


neurosynth_tbl = readtable("atl-Fan246_res-400_neurosynth.csv");
activation_score = table2array(neurosynth_tbl(:,2:end));
terms = neurosynth_tbl.Properties.VariableNames(2:end);

P = zeros(1,map_num);

Cog_result = cell(1,map_num);
for imap = 1 : map_num
    results = struct;
    map = abs(data(:,imap));

    if size(map, 1) == 1; map = map.'; end

    [r_list,~] = corr(map,activation_score,"type","Spearman");

    load(fullfile(randDir,nullFiles{imap}),'surrogate_maps');
    [r_list_rand,~] = corr(surrogate_maps',activation_score,"type","Spearman");

    p_list = (sum(abs(r_list) <= abs(r_list_rand),1) + 1)/(Permutation_times + 1);

    Cog_result{imap}.r = r_list;
    Cog_result{imap}.p = p_list;
    Cog_result{imap}.thr = gretna_FDR(p_list,0.05);
    Cog_result{imap}.sig_index = false(size(p_list));
    if ~isempty(Cog_result{imap}.thr)
        Cog_result{imap}.sig_index = (p_list <= Cog_result{imap}.thr);
    end
end

save Cog_result_spearman_246_abs.mat Cog_result

%% Export significant terms
clc
% ALFF FCS GMV
load Cog_result_spearman_246_abs.mat

Ind_ALFF = find(Cog_result{1, 1}.sig_index)';
R_ALFF = Cog_result{1, 1}.r(Ind_ALFF)';
P_ALFF = Cog_result{1, 1}.p(Ind_ALFF)';

Ind_FCS = find(Cog_result{1, 2}.sig_index)';
R_FCS = Cog_result{1, 2}.r(Ind_FCS)';
P_FCS = Cog_result{1, 2}.p(Ind_FCS)';

Ind_GMV = find(Cog_result{1, 3}.sig_index)';
R_GMV = Cog_result{1, 3}.r(Ind_GMV)';
P_GMV = Cog_result{1, 3}.p(Ind_GMV)';

save Cog_spearman_246.mat Ind_ALFF R_ALFF P_ALFF Ind_FCS R_FCS P_FCS ...
    Ind_GMV R_GMV P_GMV

cd(fileparts(resultsDir))
