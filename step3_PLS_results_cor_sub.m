clear
clc

ResultPath = fullfile(pwd,'Results','Regi'); % Start in the cohort/site input directory.
cd(ResultPath);

load Result_PLS.mat
load Brain_Ind.mat

cor_ind = 1:210;
sub_ind = 211:246;

lab = Ind(:,1);
lower_ind = intersect(find(lab==1 | lab==2), cor_ind);
high_ind  = intersect(find(lab==3 | lab==4 | lab==6 | lab==7), cor_ind);

M = 10000;
Mats = dir('myPLS_*.mat');

Out_cor_sub  = struct([]);
Out_high_low = struct([]);
outIdx = 0;

for fi = 1:numel(Mats)

    fname = Mats(fi).name;
    hit = find(strcmpi({Result.File}, fname));

    LCsig = unique([Result(hit).LC]);

    S = load(fname);
    if ~isfield(S,'res') || ~isfield(S.res,'LC_img_loadings')
        warning('Skip %s (missing res.LC_img_loadings).', fname);
        continue;
    end
    res = S.res;

    itemName = parse_metric_name(fname);

    L = res.LC_img_loadings(:, LCsig);
    temp_c = sum(abs(L), 2);

    pool_all = abs(temp_c(temp_c~=0));
    if isempty(pool_all)
        warning('Skip %s (all loadings are zero).', fname);
        continue;
    end

    pool_cor = abs(temp_c(cor_ind));
    pool_cor = pool_cor(pool_cor~=0);
    if isempty(pool_cor)
        pool_cor = pool_all;
    end

    %  cortex vs subcortex
    cor_data = temp_c(cor_ind);
    sub_data = temp_c(sub_ind);

    n_cor = nnz(cor_data); if n_cor==0, n_cor = numel(cor_ind); end
    n_sub = nnz(sub_data); if n_sub==0, n_sub = numel(sub_ind); end

    realdiff_cor_sub = sum(cor_data) - sum(sub_data);
    [z_cor_sub, p_cor_sub]   = perm_test_sumdiff(pool_all, n_cor, n_sub, realdiff_cor_sub, M);

    %  high vs lower (within cortex)

    high_data  = abs(temp_c(high_ind));
    lower_data = abs(temp_c(lower_ind));

    n_high = nnz(high_data);  if n_high==0, n_high = numel(high_ind); end
    n_low  = nnz(lower_data); if n_low==0,  n_low  = numel(lower_ind); end

    realdiff_high_low = sum(high_data) - sum(lower_data);
    [z_high_low, p_high_low] = perm_test_sumdiff(pool_cor, n_high, n_low, realdiff_high_low, M);

    outIdx = outIdx + 1;

    Out_cor_sub(outIdx).Name     = itemName;
    Out_cor_sub(outIdx).File     = fname;
    Out_cor_sub(outIdx).LC       = LCsig;
    Out_cor_sub(outIdx).Diff     = realdiff_cor_sub;
    Out_cor_sub(outIdx).Z        = z_cor_sub;
    Out_cor_sub(outIdx).P        = p_cor_sub;

    Out_high_low(outIdx).Name    = itemName;
    Out_high_low(outIdx).File    = fname;
    Out_high_low(outIdx).LC      = LCsig;
    Out_high_low(outIdx).Diff    = realdiff_high_low;
    Out_high_low(outIdx).Z       = z_high_low;
    Out_high_low(outIdx).P       = p_high_low;

end

save(fullfile(ResultPath,'Perm_CorSub_and_HighLow.mat'), ...
    'Out_cor_sub','Out_high_low', ...
    'cor_ind','sub_ind','high_ind','lower_ind','M');

cd(fileparts(fileparts(ResultPath)))
