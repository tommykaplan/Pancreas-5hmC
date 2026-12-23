function panc_5hmC_txn_model4(ind)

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

isCGI = ismember(string(T.('type')), "CGI");
regionLen = T.('to') - T.('from');

expr = load_expression_matrix(T, cellTypes);
% expr = expr(randperm(size(expr, 1)), :);      % permute rows
% expr = expr(:, randperm(size(expr, 2)));      % permute columns

M = load_modification_matrix(T, cellTypes, regions);

figure(1); clf;
figure(2); clf;

for i = 1:numel(cellTypes)
    ee = expr(:, i);
    y = log10(ee + 1e-4);
    S = build_features_for_celltype(M, i, isCGI);
	allVars = {'p5mC','p5hmC','pC', 'b5mC','b5hmC','bC', 'f5mC','f5hmC','fC'};

	mask = logical(bitget(uint32(ind), 1:numel(allVars)));
	% vars = [allVars(mask), {'ftet','btet','isCGI'}];
	vars = [allVars(mask), {'isCGI'}];
	if isempty(vars), error('ind=%d selects no variables.', ind); end
	X = cell2mat(cellfun(@(v) double(S.(v)), vars, 'UniformOutput', false));

    keepRows = isfinite(y) & all(isfinite(X), 2) & isfinite(regionLen) & (regionLen >= 1000);

    TT = array2table(X(keepRows, :), 'VariableNames', vars);
    TT.y = y(keepRows);
    ee2 = ee(keepRows);
	gg = T.('Gene')(keepRows);

    % fprintf('Cell type: %s, genes after filtering: %d\n', cellTypes(i), height(TT));

    % if height(TT) < 5, warning('Skipping %s: too few genes after filtering (%d).', cellTypes(i), height(TT)); continue; end

    cv = cvpartition(height(TT), 'KFold', 5);
    yhatCV = nan(height(TT), 1);
    impFolds = nan(cv.NumTestSets, numel(vars));

    for k = 1:cv.NumTestSets
        tr = training(cv, k);
        te = test(cv, k);
        TTtr = TT(tr, :); TTte = TT(te, :);

		% w = ones(size(ee2)); % w(ee2>1) =10; w(ee2>10) = 100;
		% GAM
		% mdl = fitrgam(TTtr, 'y', 'CategoricalPredictors', 'isCGI', 'Interactions', 'all');
		% mdl = fitrgam(TTtr, 'y', 'CategoricalPredictors', 'isCGI', 'Interactions', 'all', 'Weights', w(tr));
		% mdl = fitrgam(TTtr, 'y', 'CategoricalPredictors', 'isCGI','Weights', w(tr));
		mdl = fitrgam(TTtr, 'y', 'CategoricalPredictors', 'isCGI');

		% XGBoost
		% t = templateTree('MinLeafSize', 5, 'MaxNumSplits', 100);
		% mdl = fitrensemble(TTtr, 'y','Method', 'LSBoost','Learners', templateTree('MinLeafSize', 20), 'Weights', w(tr),...
		% 				    'NumLearningCycles', 500, 'LearnRate', 0.03, 'CategoricalPredictors', 'isCGI');

        yhat_te = predict(mdl, TTte);
        yhatCV(te) = yhat_te;

        hat_te = max(10.^yhat_te - 1e-4, 0);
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

	hat = max(10.^yhatCV - 1e-4, 0);
	% tom % hat = S.b5hmC(keepRows);

    [rho,pv] = corr(hat, ee2, 'type', 'Spearman', 'rows', 'pairwise');
	fprintf('Cell type: %s, Spearman rho=%.3f (p=%.2g)\n', cellTypes(i), rho, pv);
    imp = mean(impFolds, 1, 'omitnan');

    posImp = max(imp, 0);
    % fprintf('%s', plotTypes(i));
    % if sum(posImp) > 0, fprintf('\t%.1f', 100 * posImp ./ sum(posImp)); else, fprintf('\tall_zero'); end
    % fprintf('\n');

    [impSorted, order] = sort(imp, 'descend'); featNames = vars(order);
    keepImp = impSorted > 0; impSorted = impSorted(keepImp); featNames = featNames(keepImp);

	% save prediction and actual values, for each cell type, as a text file, with gene name
	fid=fopen(sprintf('F3C-predictions.%03d.%s.txt', ind, plotTypes(i)), 'w');
	fprintf(fid, 'Gene\tActual\tPredicted\n');
	for j = 1:length(hat), fprintf(fid, '%s\t%.4f\t%.4f\n', gg{j}, ee2(j), hat(j)); end
	fclose(fid);

    figure(1);
    subplot(2, 3, i);
    plot(hat, ee2, '.', 'Color', [0.2 0.4 0.8], 'MarkerSize', 6);
	% tom % set(gca, 'XScale', 'linear', 'YScale', 'log', 'FontSize', 18); axis([0 50 2e-3 2e2]);
    set(gca, 'XScale', 'log', 'YScale', 'log', 'FontSize', 19); axis([2e-3 2e2 2e-3 2e2]);
    grid on;
    text(4e-3, 100, sprintf('rho=%.3f (CV)', rho), 'HorizontalAlignment', 'left', 'FontSize', 22);
    % tom % text(2, 100, sprintf('rho=%.3f', rho), 'HorizontalAlignment', 'left', 'FontSize', 18);
	xticks([1e-2 1e0 1e2]); yticks([1e-2 1e0 1e2]); set(gca,'FontSize', 22);
    % set(gca, 'FontSize', 22);
    xlabel('Prediction');
    % tom % xlabel('Body 5hmC (%)');
    ylabel('snRNA-seq');
    if i == 6, ylabel('scRNA-seq'); end
    title(plotTypes(i));

    figure(2);
    subplot(6, 1, i);
    if ~isempty(impSorted)
        bar(100 * impSorted ./ sum(impSorted), 'FaceColor', [0.2 0.4 0.8]);
        set(gca, 'XTick', 1:numel(featNames), 'XTickLabel', featNames, 'FontSize', 12);
        xtickangle(45);
    else
        bar(0); set(gca, 'XTick', 1, 'XTickLabel', {'none'}, 'FontSize', 12);
    end
    ylabel('Importance (%)');
    title(plotTypes(i));
    grid on;
end

titleStr = strjoin(vars, ' | '); tagStr   = strjoin(vars, '_');
figure(1); sgtitle(titleStr);
set(gcf, 'PaperSize', [60 38], 'PaperPosition', [0 0 60 38]);
print(gcf, '-dpdf', '-r300', sprintf('F4-models-tk.%03d.%s.pdf', ind, tagStr));
% print(gcf, '-dpdf', '-r300', sprintf('F4-models-tk.%d.pdf', ind));

figure(2); sgtitle(titleStr);
set(gcf, 'PaperSize', [20 40], 'PaperPosition', [0 0 20 40]);
print(gcf, '-dpdf', '-r300', sprintf('F4-weights-tk.%03d.%s.pdf', ind, tagStr));
% print(gcf, '-dpdf', '-r300', sprintf('F4-weights-tk.%d.pdf', ind));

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
    eps0 = 1e-6;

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
    hmC  = R.hmC(:, i);       % percent [0,100]
    modC = R.modC(:, i);      % percent [0,100]

    mC = max(modC - hmC, 0);  % percent [0,100]
    C  = max(100 - modC, 0);  % percent [0,100]

    tet   = log2((C + hmC + eps0) ./ (hmC + mC + eps0));
    ratio = 100 * (hmC + eps0) ./ (modC + eps0);   % percent-like scale [0,100]
end
