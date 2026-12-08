clear; clc

ResultPath = fullfile(pwd,'Results','Regi'); % Start in the cohort/site input directory.
cd(ResultPath)

File_filter = 'myPLS_';
Mats = dir([File_filter '*.mat']);

Result = struct([]);
p_fdr_img_all  = struct([]);   % 每个文件一个元素
p_fdr_taxa_all = struct([]);   % 每个文件一个元素

outIdx = 0;

for fi = 1:numel(Mats)

    fname = Mats(fi).name;
    S = load(fname);
    if ~isfield(S,'res')
        warning('File %s: no variable "res". Skipped.', fname);
        continue;
    end
    res = S.res;

    tok = regexp(fname, '^myPLS_(.+?)_behavior_norm\d+-\d+_res\.mat$', 'tokens', 'once');
    if isempty(tok)
        itemName = regexprep(fname, '\.mat$', '');
        itemName = regexprep(itemName, '^myPLS_', '');
        itemName = regexprep(itemName, '_res$', '');
    else
        itemName = tok{1};
    end

    % --------- 显著 LC（FDR on LC_pvals）---------
    if ~isfield(res,'LC_pvals') || isempty(res.LC_pvals)
        warning('File %s: LC_pvals missing/empty. Skipped.', fname);
        continue;
    end

    lc_p_all = res.LC_pvals(:);
    validMask = ~isnan(lc_p_all);
    lc_p = lc_p_all(validMask);

    if isempty(lc_p)
        warning('File %s: LC_pvals all NaN. Skipped.', fname);
        continue;
    end

    LV_p = gretna_FDR(lc_p, 0.05);   
    if isempty(LV_p) || any(isnan(LV_p))
        continue;
    end

    Ind = find(lc_p_all <= LV_p);

    if isempty(Ind)
        continue;
    end

    outIdx = outIdx + 1;

    Result(outIdx).Name = itemName;
    Result(outIdx).File = fname;
    Result(outIdx).LC   = Ind(:)';

    if isfield(res,'explCovLC') && ~isempty(res.explCovLC)
        Result(outIdx).Exp = res.explCovLC(Ind(:))';
    else
        Result(outIdx).Exp = nan(1, numel(Ind));
    end

    if isfield(res,'Lx') && isfield(res,'Ly') && ~isempty(res.Lx) && ~isempty(res.Ly)
        rtmp = nan(1,numel(Ind));
        ptmp = nan(1,numel(Ind));
        for k = 1:numel(Ind)
            lc = Ind(k);
            if lc <= size(res.Lx,2) && lc <= size(res.Ly,2)
                [rtmp(k), ptmp(k)] = corr(res.Lx(:,lc), res.Ly(:,lc), ...
                                          'Type','Pearson','Rows','pairwise');
            end
        end
        Result(outIdx).r = rtmp;
        Result(outIdx).p = ptmp;
    else
        Result(outIdx).r = [];
        Result(outIdx).p = [];
    end

    % --------- Loading 显著性（需要 boot_results）---------
    hasBoot = isfield(res,'boot_results') && ~isempty(res.boot_results) && ...
              isfield(res.boot_results,'LC_img_loadings_std') && ...
              isfield(res.boot_results,'LC_behav_loadings_std');

    if ~hasBoot
        p_fdr_img_all(outIdx).Name = itemName;
        p_fdr_img_all(outIdx).File = fname;
        p_fdr_img_all(outIdx).LC   = Ind(:)';
        p_fdr_img_all(outIdx).LC_features = cell(1,numel(Ind));  % 每个 LC 一个 cell，空
        p_fdr_taxa_all(outIdx) = p_fdr_img_all(outIdx);
        continue;
    end

    % 计算 Z  p
    Z_img  = res.LC_img_loadings  ./ res.boot_results.LC_img_loadings_std;
    Z_taxa = res.LC_behav_loadings ./ res.boot_results.LC_behav_loadings_std;

    p_img   = 2 * normcdf(-abs(Z_img));
    p_behav = 2 * normcdf(-abs(Z_taxa));

    % 
    p_fdr_img_all(outIdx).Name = itemName;
    p_fdr_img_all(outIdx).File = fname;
    p_fdr_img_all(outIdx).LC   = Ind(:)';

    p_fdr_taxa_all(outIdx).Name = itemName;
    p_fdr_taxa_all(outIdx).File = fname;
    p_fdr_taxa_all(outIdx).LC   = Ind(:)';

    p_fdr_img_all(outIdx).LC_features  = cell(1, numel(Ind));
    p_fdr_taxa_all(outIdx).LC_features = cell(1, numel(Ind));

    % --- img loadings: 对每个显著 LC，在所有 brain feature 上做 FDR ---
    for k = 1:numel(Ind)
        lc = Ind(k);

        pv = p_img(:,lc);
        pv = pv(:);

        FDR_p = gretna_FDR(pv, 0.05);
        if isempty(FDR_p) || any(isnan(FDR_p))
            p_fdr_img_all(outIdx).LC_features{k} = struct('LC',lc,'net',[],'P',[],'r',[]);
            continue;
        end

        tmp = find(pv <= FDR_p);

        p_fdr_img_all(outIdx).LC_features{k} = struct( ...
            'LC', lc, ...
            'net', tmp(:)', ...
            'P', pv(tmp(:))', ...
            'r', res.LC_img_loadings(tmp(:), lc)' ...
        );
    end

    % --- taxa loadings: 对每个显著 LC，在所有 taxa feature 上做 FDR ---
    for k = 1:numel(Ind)
        lc = Ind(k);

        pv = p_behav(:,lc);
        pv = pv(:);

        FDR_p = gretna_FDR(pv, 0.05);
        if isempty(FDR_p) || any(isnan(FDR_p))
            p_fdr_taxa_all(outIdx).LC_features{k} = struct('LC',lc,'net',[],'P',[],'r',[]);
            continue;
        end

        tmp = find(pv <= FDR_p);

        p_fdr_taxa_all(outIdx).LC_features{k} = struct( ...
            'LC', lc, ...
            'net', tmp(:)', ...
            'P', pv(tmp(:))', ...
            'r', res.LC_behav_loadings(tmp(:), lc)' ...
        );
    end

end

save(fullfile(ResultPath,'Result_PLS.mat'), 'Result', 'p_fdr_img_all', 'p_fdr_taxa_all');

cd(fileparts(fileparts(ResultPath)))
