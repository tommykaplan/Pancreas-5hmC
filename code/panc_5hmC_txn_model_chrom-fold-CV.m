function panc_5hmC_txn_model9(inds, doImportance, nBoot, chrCol)
%% panc_5hmC_txn_model9([0 2 16 128 73 146 292 219 511], false, 1000);
%% chrom-fold cross-validation of 5hmC-based transcription model (model9) for pancreatic cell types.

if nargin < 1, inds = [0 2 16 128 73 146 292 219 511]; end
validateattributes(inds, {'numeric'}, {'vector', 'nonempty', 'integer', '>=', 0, '<=', 511});
inds = unique(inds(:).', 'stable');

if nargin < 2, doImportance = false; end
if nargin < 3, nBoot = 1000; end
validateattributes(nBoot, {'numeric'}, {'scalar', 'integer', 'nonnegative'});

xlsxPath  = 'Panc-5hmC-scRNA4.xlsx';
cellTypes = ["Beta","Delta","Alpha","Duct","Acinar","Blood-T"];
regions   = ["promoter","body","flanking"];
plotTypes = ["Beta","Delta","Alpha","Duct","Acinar","T"];

rng(1);
T = readtable(xlsxPath, 'Sheet', 'Sheet1', 'PreserveVariableNames', true);

requiredCols = ["Gene","type","from","to","Blood-T scRNA"];
for j = 1:numel(requiredCols)
    assert(ismember(requiredCols(j), string(T.Properties.VariableNames)), ...
        'Missing column: %s', requiredCols(j));
end

% Identify chromosome column; allow an explicit override.
if nargin < 4 || isempty(chrCol)
    names = string(T.Properties.VariableNames);
    hit = ismember(lower(names), ["chr","chrom","chromosome"]);
    assert(nnz(hit)==1, 'Specify chromosome column as fourth argument.');
    chrCol = names(hit);
end
chr = upper(strtrim(string(T.(char(chrCol)))));
chr = regexprep(chr, '^CHR', '');
chrOK = ~ismissing(chr) & strlength(chr)>0 & ~ismember(chr,["NA","NAN","<UNDEFINED>","."]);

isCGI = ismember(string(T.('type')), "CGI");
regionLen = T.('to') - T.('from');

expr = load_expression_matrix(T, cellTypes);
M = load_modification_matrix(T, cellTypes, regions);

allVars = {'p5mC','p5hmC','pC', ...
           'b5mC','b5hmC','bC', ...
           'f5mC','f5hmC','fC'};

outFile = 'results.model9.all.tsv';
writeHeader = ~isfile(outFile);

fid = fopen(outFile, 'a');
assert(fid > 0, 'Cannot open output file: %s', outFile);
cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

if writeHeader
    fprintf(fid, 'type\tind\tvars\tcell_type\tn\trho\tfeature\timp\timp_pct\n');
end

% Separate output preserves compatibility with results.all.tsv.
metricsFile = 'results.model9.metrics.tsv';
writeMetricsHeader = ~isfile(metricsFile);
fm = fopen(metricsFile, 'a');
assert(fm > 0, 'Cannot open output file: %s', metricsFile);
cleanupMetrics = onCleanup(@() fclose(fm)); %#ok<NASGU>
metricsHeader = ['ind\tvars\tcell_type\tn\trho\trho_p2_5\trho_p25\t' ...
    'rho_p75\trho_p97_5\tpearson\tR2\tRMSE\tMAE\tbias\tcal_slope\tcal_intercept\n'];
if writeMetricsHeader, fprintf(fm, metricsHeader); end
fprintf(1, metricsHeader);

foldFile = 'results.model9.folds.tsv';
ff = fopen(foldFile, 'w');
assert(ff > 0, 'Cannot open fold output');
cleanupFolds = onCleanup(@() fclose(ff));
fprintf(ff, 'cell_type\tchromosome\tfold\tn_genes\n');

for i = 1:numel(cellTypes)
    ee = expr(:, i);
    y = log10(ee + 1e-4);

    S = build_features_for_celltype(M, i, isCGI);
    fullVars = [allVars, {'isCGI'}];
    X = cell2mat(cellfun(@(v) double(S.(v)), fullVars, 'UniformOutput', false));
    keepRows = isfinite(y) & imag(y)==0 & all(isfinite(X), 2) & ...
        isfinite(regionLen) & (regionLen >= 1000);
    fullTT = array2table(X(keepRows, :), 'VariableNames', fullVars);
    fullTT.y = real(y(keepRows));
    ee2 = ee(keepRows);
    nGenes = height(fullTT);
    assert(all(chrOK(keepRows)), 'Missing chromosome among eligible genes; resolve before comparing with model8.');
    [chroms, ~, group] = unique(chr(keepRows));
    assert(numel(chroms)>=5, 'At least five chromosomes required.');
    counts = accumarray(group, 1);
    [~, order] = sort(counts, 'descend');
    loads = zeros(1,5);
    chrFold = zeros(numel(chroms),1);
    for j = order(:).'
        [~, k] = min(loads);
        chrFold(j) = k;
        loads(k) = loads(k) + counts(j);
    end
    fold = chrFold(group);
    for j = 1:numel(chroms)
        fprintf(ff, '%s\t%s\t%d\t%d\n', plotTypes(i), chroms(j), chrFold(j), counts(j));
    end

    for ind = inds
    mask = logical(bitget(uint32(ind), 1:numel(allVars)));
    vars = [allVars(mask), {'isCGI'}];
    varsStr = strjoin(vars, ';');
    TT = fullTT(:, [vars, {'y'}]);
    if nGenes < 5
        fprintf(fid, 'SKIP\t%d\t%s\t%s\t%d\t.\t.\t.\t.\n', ...
            ind, varsStr, plotTypes(i), nGenes);
        continue;
    end
    rng(10000 + 512*i + ind);
    yhatCV = nan(nGenes, 1);

	if doImportance, impFolds = nan(5, numel(vars)); else, impFolds = []; end

    for k = 1:5
        tr = fold ~= k;
        te = fold == k;

        TTtr = TT(tr, :);
        TTte = TT(te, :);

        mdl = fitrgam(TTtr, 'y', 'CategoricalPredictors', 'isCGI');

        yhat_te = predict(mdl, TTte);
        yhatCV(te) = yhat_te;

        hat_te = max(10.^yhat_te - 1e-4, 0);
		if doImportance
            rho0 = corr(hat_te, ee2(te), 'type', 'Spearman', 'rows', 'pairwise');
			for j = 1:numel(vars)
				TTperm = TTte;
				TTperm{:, j} = TTperm{randperm(height(TTte)), j};

				yhat_perm = predict(mdl, TTperm);
				hat_perm = max(10.^yhat_perm - 1e-4, 0);

				rho_perm = corr(hat_perm, ee2(te), 'type', 'Spearman', 'rows', 'pairwise');
				impFolds(k, j) = rho0 - rho_perm;
			end
		end
    end

    hat = max(10.^yhatCV - 1e-4, 0);
    rho = corr(hat, ee2, 'type', 'Spearman', 'rows', 'pairwise');

    % Gene-level paired bootstrap (same as model8; ignores spatial dependence).
    % Paired bootstrap of pooled held-out predictions, on the original
    % expression scale to match the existing Spearman calculation.
    % Independent RNG stream avoids changing subsequent CV partitions.
    ok = isfinite(hat) & isfinite(ee2) & isfinite(yhatCV) & isfinite(TT.y);
    obsExpr = ee2(ok);
    predExpr = hat(ok);
    obs = TT.y(ok);
    pred = yhatCV(ok);
    n = numel(obs);
    stream = RandStream('mt19937ar', 'Seed', 1000 + i);
    bootRho = nan(nBoot, 1);
    for b = 1:nBoot
        if n < 2, break; end
        ix = randi(stream, n, n, 1);
        bootRho(b) = corr(predExpr(ix), obsExpr(ix), 'type', 'Spearman');
    end
    q = nan(1, 4);
    if any(isfinite(bootRho))
        q = prctile(bootRho(isfinite(bootRho)), [2.5 25 75 97.5]);
    end

    % Regression metrics and calibration on the model's log10 scale.
    err = pred - obs;
    sst = sum((obs - mean(obs)).^2);
    R2 = NaN;
    if sst > 0, R2 = 1 - sum(err.^2) / sst; end
    RMSE = sqrt(mean(err.^2));
    MAE = mean(abs(err));
    bias = mean(err);
    pearson = corr(obs, pred, 'type', 'Pearson');
    cal = [NaN NaN];
    if n >= 2 && max(pred) > min(pred)
        cal = polyfit(pred, obs, 1);
    end
    metricsLine = sprintf(['%d\t%s\t%s\t%d' repmat('\t%.8g', 1, 12) '\n'], ...
        ind, varsStr, plotTypes(i), n, rho, q, pearson, R2, RMSE, MAE, bias, cal(1), cal(2));
    fprintf(fm, '%s', metricsLine);
    fprintf(1, '%s', metricsLine);


	if doImportance,
		imp = mean(impFolds, 1, 'omitnan');
		posImp = max(imp, 0);
		posSum = sum(posImp);
	else
		imp = nan(1, numel(vars));
		posImp = nan(1, numel(vars));
		posSum = nan;
	end

    line = sprintf('RHO\t%d\t%s\t%s\t%d\t%.6f\t.\t.\t.\n', ind, varsStr, plotTypes(i), nGenes, rho);
    fprintf(fid, '%s', line);

	if doImportance,
		for j = 1:numel(vars)
			if posSum > 0
				impPct = 100 * posImp(j) / posSum;
			else
				impPct = 0;
			end

			line = sprintf('IMP\t%d\t%s\t%s\t%d\t%.6f\t%s\t%.6g\t%.6f\n', ...
				ind, varsStr, plotTypes(i), nGenes, rho, vars{j}, imp(j), impPct);
			fprintf(fid, '%s', line);
		end
	end
    end % feature combinations
end % cell types

% line = sprintf('DONE\t%d\t%s\t.\t.\t.\t.\t.\t.\n', ind, varsStr); fprintf(fid, '%s', line);
end


function expr = load_expression_matrix(T, cellTypes)
    expr = nan(height(T), numel(cellTypes));
    for i = 1:5
        col = "Kang snRNA " + cellTypes(i);
        assert(ismember(col, string(T.Properties.VariableNames)), ...
            'Missing column: %s', col);
        expr(:, i) = T.(col);
    end
    expr(:, 6) = T.('Blood-T scRNA');
end


function M = load_modification_matrix(T, cellTypes, regions)
    M = struct();
    for r = 1:numel(regions)
        for c = 1:numel(cellTypes)
            col_hmC  = regions(r) + " " + cellTypes(c) + " 5hmC";
            col_modC = regions(r) + " " + cellTypes(c) + " modC";

            assert(ismember(col_hmC, string(T.Properties.VariableNames)), ...
                'Missing column: %s', col_hmC);
            assert(ismember(col_modC, string(T.Properties.VariableNames)), ...
                'Missing column: %s', col_modC);

            M.(regions(r)).hmC(:, c)  = 100 * T.(col_hmC);
            M.(regions(r)).modC(:, c) = 100 * T.(col_modC);
        end
    end
end


function S = build_features_for_celltype(M, i, isCGI)
    eps0 = 1e-5;

    [pmod, p5mC, p5hmC, pC, ptet, prat] = region_features(M.promoter, i, eps0);
    [bmod, b5mC, b5hmC, bC, btet, brat] = region_features(M.body,     i, eps0);
    [fmod, f5mC, f5hmC, fC, ftet, frat] = region_features(M.flanking, i, eps0);

    S = struct( ...
        'pmod', pmod, 'p5mC', p5mC, 'p5hmC', p5hmC, 'pC', pC, 'prat', prat, 'ptet', ptet, ...
        'bmod', bmod, 'b5mC', b5mC, 'b5hmC', b5hmC, 'bC', bC, 'brat', brat, 'btet', btet, ...
        'fmod', fmod, 'f5mC', f5mC, 'f5hmC', f5hmC, 'fC', fC, 'frat', frat, 'ftet', ftet, ...
        'isCGI', isCGI);
end


function [modC, mC, hmC, C, tet, ratio] = region_features(R, i, eps0)
    hmC  = R.hmC(:, i);
    modC = R.modC(:, i);

    mC = max(modC - hmC, 0);
    C  = max(100 - modC, 0);

    tet   = log2((C + hmC + eps0) ./ (hmC + mC + eps0));
    ratio = 100 * (hmC + eps0) ./ (modC + eps0);
end
