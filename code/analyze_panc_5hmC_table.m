function [] = analyze_panc_5hmC_table()
% analyze_panc_5hmC_table
% Minimal, robust analysis pipeline for:
% - global averages per cell type/region/mod
% - CGI vs non-CGI promoter stratification
% - transcriptional history (lineage memory)
% - gene-body modC vs 5hmC decomposition
% - regression models
% - enrichment tests
%
% Usage:
%   results = analyze_pancreas_5hmC_table('yourfile.xlsx');

%% -------------------- Parameters --------------------
xlsxPath = 'Panc-5hmC-scRNA4.xlsx'; % 'Pancreatic_methylation_by_genes.xlsx';
cellTypes = ["Beta","Delta","Alpha","Duct","Acinar","Blood-T"];
regions   = ["promoter","body","flanking"];
mods      = ["5hmC","5mC","modC"];
mods2     = ["hmC","mC","modC"];

%% -------------------- Load table --------------------
if ~exist('T','var'),
	T = readtable(xlsxPath, "Sheet", "Sheet1", "PreserveVariableNames", true);
end
% iterate over T.Properties.VariableNames to replace ModC by modC

% Basic columns
gene = string(T.("Gene"));

% Expression columns
expr = nan(height(T), 5);
for i = 1:5,
   % col = cellTypes(i) + " scRNA HPAP"; expr(:,i) = 100 * T.(col);
   % col = cellTypes(i) + " scRNA"; expr(:,i) = T.(col);
   col = "Kang snRNA " + cellTypes(i); expr(:,i) = T.(col);
end
expr(:,i+1) = T.("Blood-T scRNA");

isCGI=ismember(T.type,'CGI');
promLen = T.("length");

%% -------------------- Build region/mod matrices --------------------
% Convention in file:
% promoter columns: "Alpha 5hmC", "Alpha 5mC", "Alpha modC"
% body columns:     "Alpha 5hmC.1", ...
% flanks columns:   "Alpha 5hmC.2", ...
M = struct();
for r = 1:numel(regions)
    for m = 1:numel(mods)
        for c = 1:numel(cellTypes)
            col = regions(r) + " " + cellTypes(c) + " " + mods(m);
            if ~ismember(col, string(T.Properties.VariableNames))
                error("Missing column: %s", col);
            end
            M.(regions(r)).(mods2(m))(:,c) = 100 * T.(col);
        end
    end
end

% Quick check: boxplots of all region/mod combinations 

% figure(1); clf;
% fid = fopen('Fig1.all_genes.averages.txt','w');
% fprintf(fid,'Region\tModification\tCellType\tMean\tSEM\tprc25\tprc50\tprc75\n');
% for r = 0:3
% 	for m = 1:3
% 		D = M.(regions(max(r,1))).(mods2(m));
% 		if r==0, D = D(isCGI,:);% only CGI promoters
% 		elseif r==1, D = D(isCGI==0,:); end
% 		D2 = D / 100;
% 		ms = nanmean(D2,1); stds = nanstd(D2,0,1);
% 		prct25 = prctile(D2,25); prct50 = prctile(D2,50); prct75 = prctile(D2,75);
% 		for c = 1:numel(cellTypes)
% 			fprintf(fid,'%s\t%s\t%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\n',...
% 					regions(max(r,1)), mods(m), cellTypes(c), ms(c), stds(c), ...
% 					prct25(c), prct50(c), prct75(c));
% 		end
% 
% 		% boxplot 25th-75th percentiles, no outliers, wide, colored boxes
% 		subplot(4,3,3*r+m,'align');
% 		boxplot(D,cellTypes,'Whisker',0,'Symbol','','MedianStyle','line','Widths',.75);
% 		title(regions(max(r,1)) + " " + mods(m));
% 
% 		% v=violinplot(D,cellTypes, 'Bandwidth',.1,'QuartileStyle','none','DataStyle','scatter','ShowMean',false,...
% 		%	'ShowMedian',true, 'ShowWhiskers',false,'ViolinAlpha',1, 'EdgeColor',[0 0 0],'MarkerSize',1, 'Width',.3);
% 
% 		grid on; set(gca,'XLim',[0.5 6.5],'YLim',[min(prctile(D,20)) max(prctile(D,80))],'FontSize',12);
% 	end
% end
% fclose(fid);


% group by expression
ax=figure(3); clf;

% Colors
colors = [0.75 0.85 0.95; 0.45 0.65 0.90; 0.20 0.40 0.80; 0.35 0.35 0.35 ];
reg = ["CGI promoter","non-CGI promoter","gene body","flanking"];
types = ["Beta","Delta","Alpha","Duct","Acinar","T"];
mods{2} = '5hmC/modC';
prctiles = [1 10 25 50 75 90 99]; GG=["Silenced","Low","High"];
fid = fopen('F3.prctiles.txt','w');
fprintf(fid,'Region\tMod\tType\tGroup'); fprintf(fid,'\t%g', prctiles); fprintf(fid,'\n');
% rp=randperm(size(expr,1)); expr=expr(rp,:);
for r = 0:3
	for m = 1:3
		D = M.(regions(max(r,1))).(mods2(m)); clear Y;
		% if m==2, D = log2((100-M.(regions(max(r,1))).(mods2(2))) ./ ... % C + 5hmC = 100 - mC
		% 			(M.(regions(max(r,1))).(mods2(3)))); end % 5mC + 5hmC = modC
		if m==2, D =100*(0.1+M.(regions(max(r,1))).(mods2(1)))./(0.2+M.(regions(max(r,1))).(mods2(3))); end % 5hmC/modC
		% if m==2, D =100*(0.1+M.(regions(max(r,1))).(mods2(1)))./(0.2+M.(regions(max(r,1))).(mods2(2))); end % 5hmC/5mC
		II = true(size(D,1),1);  II = promLen >= 250;
		if r==0, II = II & isCGI; elseif r==1, II = II & ~isCGI; end
		ax = subplot(4,3,3*r+m,'align'); set(ax,'FontSize',13);

		% t1=10; t2=40; t3=60; t4=99; % HPAP
		t1=10; t2=50; t3=75; t4=97.5; % scRNA-seq
		% alpha
		thr1 = prctile(expr(:,1),t1); thr2 = prctile(expr(:,1),t2); thr3 = prctile(expr(:,1),t3); thr4 = prctile(expr(:,1),t4);
		% fprintf('0\t%.1f\t%.1f\t%.1f\t%.1f\n', thr1, thr2, thr3, thr4);
		I = II & expr(:,1) <= thr1;                    Y{1} = D(I,1); % Silenced
		% if r==3, fid = fopen(sprintf('genes.Alpha.0.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		I = II & expr(:,1) >= thr2 & expr(:,1) < thr3; Y{2} = D(I,1); % Low
		% if r==3, fid = fopen(sprintf('genes.Alpha.1.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		I = II & expr(:,1) >= thr4;                    Y{3} = D(I,1); % High
		% if r==3, fid = fopen(sprintf('genes.Alpha.2.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		% beta
		thr1 = prctile(expr(:,2),t1); thr2 = prctile(expr(:,2),t2); thr3 = prctile(expr(:,2),t3); thr4 = prctile(expr(:,2),t4);
		I = II & expr(:,2) <= thr1;                    Y{4} = D(I,2); % Silenced
		% if r==3, fid = fopen(sprintf('genes.Beta.0.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		I = II & expr(:,2) >= thr2 & expr(:,2) < thr3; Y{5} = D(I,2); % Low
		% if r==3, fid = fopen(sprintf('genes.Beta.1.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		I = II & expr(:,2) >= thr4;                    Y{6} = D(I,2); % High
		% if r==3, fid = fopen(sprintf('genes.Beta.2.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		% delta
		thr1 = prctile(expr(:,3),t1); thr2 = prctile(expr(:,3),t2); thr3 = prctile(expr(:,3),t3); thr4 = prctile(expr(:,3),t4);
		I = II & expr(:,3) <= thr1;                    Y{7} = D(I,3); % Silenced
		% if r==3, fid = fopen(sprintf('genes.Delta.0.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		I = II & expr(:,3) >= thr2 & expr(:,3) < thr3; Y{8} = D(I,3); % Low
		% if r==3, fid = fopen(sprintf('genes.Delta.1.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		I = II & expr(:,3) >= thr4;                    Y{9} = D(I,3); % High
		% if r==3, fid = fopen(sprintf('genes.Delta.2.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		% acinar
		thr1 = prctile(expr(:,4),t1); thr2 = prctile(expr(:,4),t2); thr3 = prctile(expr(:,4),t3); thr4 = prctile(expr(:,4),t4);
		I = II & expr(:,4) <= thr1;                    Y{10} = D(I,4); % Silenced
		% if r==3, fid = fopen(sprintf('genes.Acinar.0.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		I = II & expr(:,4) >= thr2 & expr(:,4) < thr3; Y{11} = D(I,4); % Low
		% if r==3, fid = fopen(sprintf('genes.Acinar.1.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		I = II & expr(:,4) >= thr4;                    Y{12} = D(I,4); % High
		% if r==3, fid = fopen(sprintf('genes.Acinar.2.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		% duct
		thr1 = prctile(expr(:,5),t1); thr2 = prctile(expr(:,5),t2); thr3 = prctile(expr(:,5),t3); thr4 = prctile(expr(:,5),t4);
		I = II & expr(:,5) <= thr1;                    Y{13} = D(I,5); % Silenced
		% if r==3, fid = fopen(sprintf('genes.Duct.0.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		I = II & expr(:,5) >= thr2 & expr(:,5) < thr3; Y{14} = D(I,5); % Low
		% if r==3, fid = fopen(sprintf('genes.Duct.1.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		I = II & expr(:,5) >= thr4;                    Y{15} = D(I,5); % High
		% if r==3, fid = fopen(sprintf('genes.Duct.2.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		% T-cells (all)
		thr1 = prctile(expr(:,6),t1); thr2 = prctile(expr(:,6),t2); thr3 = prctile(expr(:,6),t3); thr4 = prctile(expr(:,6),t4);
		I = II & expr(:,6) <= thr1;                    Y{16} = D(I,6); % Silenced
		% if r==3, fid = fopen(sprintf('genes.Blood-T.0.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		I = II & expr(:,6) >= thr2 & expr(:,5) < thr3; Y{17} = D(I,6); % Low
		% if r==3, fid = fopen(sprintf('genes.Blood-T.1.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end
		I = II & expr(:,6) >= thr4;                    Y{18} = D(I,6); % High
		% if r==3, fid = fopen(sprintf('genes.Blood-T.2.txt', r),'w'); fprintf(fid, '%s\n', gene(I)); fclose(fid); end

		% disp(reshape(cellfun(@(x) sum(~isnan(x)), Y(1:15)), 3, 5)');
		plotGroupedBoxchart(ax, Y, types, colors);
		title(ax, reg(r+1) + " " + mods(m));
		if r==0 && m==1, legend({'Silenced','Low','High'}, 'Location','ne', 'FontSize',12, 'Box','on'); end

		for i=1:6, for j=1:3, k = (i-1)*3 + j; vals = Y{k};
			fprintf(fid, '%s\t%s\t%s\t%s', reg(r+1), mods(m), types(i), GG{j});
			fprintf(fid, '\t%g', prctile(vals, prctiles)); fprintf(fid, '\n');
		end; end
	end
end
fclose(fid);
figure(3); set(gcf,'PaperSize',[40 40],'PaperPosition',[0 0 40 40]); print(gcf,'-dpdf','-r300','F3.10Kb.pdf');


figure(1); clf;
for i=1:6,
	subplot(2,3,i); 
	hh=M.body.hmC(:,i)+1e-4;
	mm=M.body.modC(:,i)+1e-4;
	rr=100*hh./mm;
	ee=expr(:,i);

	plot(rr,ee,'.','Color',[0.2 0.4 0.8],'MarkerSize',7);
	set(gca,'YScale','log','FontSize',18); 
	xr=prctile(rr,97.5); axis([0 xr 1e-2 2e2]); grid;
	% if i==6, set(gca, 'YLim',[1 2e4]); end
	c=corr(rr,ee,'type','Spearman','rows','pairwise');
	text(.95*xr,100,sprintf('rho=%.2f',c), 'HorizontalAlignment','right', 'FontSize',18);
	xlabel('5hmC/modC ratio');
	ylabel('Expression');
	title(types(i));
end
set(gcf,'PaperSize',[80 40],'PaperPosition',[0 0 80 40]); print(gcf,'-dpdf','-r300','F4-ratio.pdf');


figure(1); clf;
for i=1:6;
	subplot(2,3,i); 
	hh=M.body.hmC(:,i)+1e-4;
	ee=expr(:,i);

	plot(hh,ee,'.','Color',[0.2 0.4 0.8],'MarkerSize',7);
	xr=prctile(hh,97.5); axis([0 xr 1e-2 2e2]); grid;
	set(gca,'YScale','log','FontSize',18);
	c=corr(hh,ee,'type','Spearman','rows','pairwise');
	text(.95*xr,100,sprintf('rho=%.2f',c), 'HorizontalAlignment','right', 'FontSize',18);
	xlabel('5hmC');
	ylabel('Expression');
	title(types(i));
end
set(gcf,'PaperSize',[80 40],'PaperPosition',[0 0 80 40]); print(gcf,'-dpdf','-r300','F4-5hmC.pdf');


figure(1); clf;
for i=1:6,
	subplot(2,3,i); 
	bmod=M.body.modC(:,i)+1e-4;
	ee=expr(:,i);

	plot(bmod,ee,'.','Color',[0.2 0.4 0.8],'MarkerSize',7);
	set(gca,'YScale','log','FontSize',18);
	axis([0 100 1e-2 2e2]); grid;
	c=corr(bmod,ee,'type','Spearman','rows','pairwise');
	text(5,2e-2,sprintf('rho=%.2f',c), 'HorizontalAlignment','left', 'FontSize',18);
	xlabel('modC');
	ylabel('Expression');
	title(types(i));
end
set(gcf,'PaperSize',[80 40],'PaperPosition',[0 0 80 40]); print(gcf,'-dpdf','-r300','F4-modC.pdf');


figure(1); clf;
for i=1:6,
    subplot(2,3,i);
	ee = expr(:,i); y  = log10(ee + 1e-3);

    p5hC=M.promoter.hmC(:,i); pmod=M.promoter.modC(:,i); pC=100-pmod; p5C=max(pmod-p5hC,0); prat=100*min(max(p5hC./pmod,0),1);
    b5hC=M.body.hmC(:,i);     bmod=M.body.modC(:,i);     bC=100-bmod; b5C=max(bmod-b5hC,0); brat=100*min(max(b5hC./bmod,0),1);
    f5hC=M.flanking.hmC(:,i); fmod=M.flanking.modC(:,i); fC=100-fmod; f5C=max(fmod-f5hC,0); frat=100*min(max(f5hC./fmod,0),1);

	X = [pmod, p5hC, prat, bmod, b5hC, brat, fmod, f5hC, frat, isCGI];

	II = isfinite(y) & all(isfinite(X),2) & T.to-T.from>=1000;

	TT = array2table(X(II,:),'VariableNames', ...
			{'pmod', 'p5hC', 'prat', 'bmod', 'b5hC', 'brat', 'fmod', 'f5hC', 'frat', 'isCGI'});
	TT.y = y(II);

	gam = fitrgam(TT, 'y', 'CategoricalPredictors', 'isCGI');
	yhat = predict(gam, TT); hat  = 10.^yhat - 1e-3;
	[c,p] = corr(hat, ee(II), 'type', 'Spearman', 'rows', 'pairwise');

	% importance
	[rho0,p0] = corr(hat, ee(II), 'type','Spearman'); nfeat = width(TT) - 1; imp = zeros(nfeat,1);
	for j = 1:nfeat
		TTperm = TT; TTperm{:,j} = TTperm{randperm(height(TT)), j};
		yhat_p = predict(gam, TTperm); hat_p  = 10.^yhat_p - 1e-3;
		rho_p = corr(hat_p, ee(II), 'type','Spearman'); imp(j) = rho0 - rho_p;  % drop in performance
	end
	fprintf('%s',types(i)); fprintf('\t%.1f',100*imp./sum(imp)); fprintf('\n');
	vars=TT.Properties.VariableNames(1:end-1);
	[imp,JJ] = sort(imp,'descend'); vars=vars(JJ); vars(imp<=0) = []; imp(imp<=0) = [];
	figure(2); subplot(6,1,i); bar(100*imp./sum(imp), 'FaceColor',[0.2 0.4 0.8]);
	set(gca,'XTickLabels', vars,'FontSize',12); ylabel('Importance (%)'); title(types(i)); grid on;
	figure(1);
	
	% figure(2); clf; bar(100*imp./sum(imp), 'FaceColor',[0.2 0.4 0.8]);
	% set(gca,'XTickLabels', TT.Properties.VariableNames,'FontSize',16);
	% ylabel('Importance (%)'); title(types(i)); grid on;
    plot(hat, ee(II),'.','Color',[0.2 0.4 0.8],'MarkerSize',8);
    set(gca,'YScale','log','XScale','log','FontSize',18);
    axis([1e-2 2e2 1e-2 2e2]); grid;

    text(2e-2,100,sprintf('rho=%.3f',c), 'HorizontalAlignment','left', 'FontSize',18);
    xlabel('Prediction'); ylabel('Expression'); title(types(i));
end
set(gcf,'PaperSize',[80 40],'PaperPosition',[0 0 80 40]); print(gcf,'-dpdf','-r300','F4-model.pdf');

% --
rng(1);
for i = 1:6
	figure(1); subplot(2,3,i);

	ee = expr(:,i); y  = log10(ee + 1e-3);

	p5hC = M.promoter.hmC(:,i); pmod=M.promoter.modC(:,i); pC=100-pmod; p5C=max(pmod-p5hC, 0); prat=100*min(max(p5hC./(pmod+1e-6),0),1);
	b5hC = M.body.hmC(:,i);     bmod=M.body.modC(:,i);     bC=100-bmod; b5C=max(bmod-b5hC, 0); brat=100*min(max(b5hC./(bmod+1e-6),0),1);
	f5hC = M.flanking.hmC(:,i); fmod=M.flanking.modC(:,i); fC=100-fmod; f5C=max(fmod-f5hC, 0); frat=100*min(max(f5hC./(fmod+1e-6),0),1);

	X = [pmod, p5hC, bmod, brat, b5hC, frat, f5hC, isCGI];
	II = isfinite(y) & all(isfinite(X),2) & (T.to - T.from >= 1000);
	TT = array2table(X(II,:), 'VariableNames', {'pmod', 'p5hC', 'bmod', 'brat', 'b5hC', 'frat', 'f5hC', 'isCGI'});
	TT.y = y(II); ee2 = ee(II); nfeat = width(TT) - 1;

	%-----------------------------
	% 5-fold CV prediction
	%-----------------------------
	cv = cvpartition(height(TT), 'KFold', 5); yhat_cv = nan(height(TT), 1); imp_folds = nan(cv.NumTestSets, nfeat);

	for k = 1:cv.NumTestSets
		tr = training(cv, k); te = test(cv, k); TTtr = TT(tr,:); TTte = TT(te,:);
		gam_k = fitrgam(TTtr, 'y', 'CategoricalPredictors', 'isCGI');
		% ordinary prediction on test fold
		yhat_te = predict(gam_k, TTte); yhat_cv(te) = yhat_te; hat_te = 10.^yhat_te - 1e-3;
		rho0 = corr(hat_te, ee2(te), 'type', 'Spearman', 'rows', 'pairwise');
		% permutation importance on test fold
		for j = 1:nfeat
			TTperm = TTte; TTperm{:,j} = TTperm{randperm(height(TTte)), j};
			yhat_perm = predict(gam_k, TTperm); hat_perm  = 10.^yhat_perm - 1e-3;
			rho_perm = corr(hat_perm, ee2(te), 'type', 'Spearman', 'rows', 'pairwise');
			imp_folds(k,j) = rho0 - rho_perm;
		end
	end

	% CV performance
	hat = 10.^yhat_cv - 1e-3; [c,p] = corr(hat, ee2, 'type', 'Spearman', 'rows', 'pairwise');
	% average CV importance across folds
	imp = mean(imp_folds, 1, 'omitnan');

	% print importance
	fprintf('%s', types(i));
	if sum(imp(imp>0)) > 0, fprintf('\t%.1f', 100 * imp ./ sum(imp(imp>0))); else fprintf('\tall_zero'); end
	fprintf('\n');

	% sort importance for barplot
	vars = TT.Properties.VariableNames(1:end-1); [imp_sorted, JJ] = sort(imp, 'descend'); vars_sorted = vars(JJ);
	keep = imp_sorted > 0; imp_sorted = imp_sorted(keep); vars_sorted = vars_sorted(keep);

	figure(2); subplot(6,1,i);
	if ~isempty(imp_sorted)
		bar(100 * imp_sorted / sum(imp_sorted), 'FaceColor', [0.2 0.4 0.8]);
		set(gca, 'XTick', 1:numel(vars_sorted), 'XTickLabel', vars_sorted, 'FontSize', 12);
	else
		bar(0);
		set(gca, 'XTick', 1, 'XTickLabel', {'none'}, 'FontSize', 12);
	end
	ylabel('Importance (%)'); title(types(i)); grid on;

	% prediction plot
	figure(1); plot(hat, ee2, '.', 'Color', [0.2 0.4 0.8], 'MarkerSize', 8);
	set(gca, 'YScale', 'log', 'XScale', 'log', 'FontSize', 18); axis([1e-2 2e2 1e-2 2e2]); grid on;
	text(2e-2, 100, sprintf('CV rho=%.3f', c), 'HorizontalAlignment', 'left', 'FontSize', 18);
	xlabel('Prediction'); ylabel('Expression'); title(types(i));
end
set(gcf,'PaperSize',[80 40],'PaperPosition',[0 0 80 40]); print(gcf,'-dpdf','-r300','F4-model-CV2.pdf');

%--

figure(1); clf;
for i=1:6,
    subplot(2,3,i);

    ee=expr(:,i);
    b5hC=M.body.hmC(:,i)+1e-6; bmod=M.body.modC(:,i)+1e-6; b5C=bmod-b5hC; b5C(b5C<0)=0; br=100*b5hC./bmod;
    f5hC=M.flanking.hmC(:,i)+1e-6; fmod=M.flanking.modC(:,i)+1e-6; f5C=fmod-f5hC; f5C(f5C<0)=0; fr=100*f5hC./fmod;
    p5hC=M.promoter.hmC(:,i)+1e-6; pmod=M.promoter.modC(:,i)+1e-6; p5C=pmod-p5hC; p5C(p5C<0)=0; pr=100*p5hC./pmod;

	y = log10(ee+1e-3);

	% fit expression as a function of body 5hmC and flanking 5hmC
	X = [b5hC, bmod, br, f5hC, isCGI, p5hC, pmod, pr];
	II = isfinite(y) & all(~isnan(X),2);

	% quadratic model
	stat = regstats(y(II), X(II,:),'quadratic');
	hat = 10.^(stat.yhat)-1e-3;
	[c,p]=corr(hat, ee(II), 'type','Spearman','rows','pairwise');

    plot(hat,ee(II),'.','Color',[0.2 0.4 0.8],'MarkerSize',8);
    set(gca,'YScale','log','XScale','log','FontSize',18);
    axis([1e-2 2e2 1e-2 2e2]); grid;

    text(2e-2,100,sprintf('rho=%.2f',c), 'HorizontalAlignment','left', 'FontSize',18);
    xlabel('Prediction');
    ylabel('Expression');
    title(types(i));
end
set(gcf,'PaperSize',[80 40],'PaperPosition',[0 0 80 40]); print(gcf,'-dpdf','-r300','F4-model.pdf');


figure(1); clf;
for i=1:6,
    subplot(2,3,i);
    ee=expr(:,i);

    bmod=M.body.modC(:,i)+1e-4;
    b5C=M.body.mC(:,i)+1e-4;

    fmod=M.flanking.modC(:,i)+1e-4;
    f5C=M.flanking.mC(:,i)+1e-4;

    pmod=M.promoter.modC(:,i)+1e-4;
    p5C=M.promoter.mC(:,i)+1e-4;

	y = log10(ee+1e-3);

	% fit expression as a function of body 5hmC and flanking 5hmC
	% X = [bmod, b5C, fmod, f5C, pmod, p5C, isCGI];
	X = [bmod, fmod, pmod, isCGI];
	II = isfinite(y) & all(~isnan(X),2);

	% quadratic model
	stat = regstats(y(II), X(II,:)); 
	disp([stat.tstat.beta]');
	disp([stat.tstat.pval]');
	stat = regstats(y(II), X(II,:),'quadratic');
	hat = 10.^(stat.yhat)-1e-3;
	[c,p]=corr(hat, ee(II), 'type','Spearman','rows','pairwise');

    plot(hat,ee(II),'.','Color',[0.2 0.4 0.8],'MarkerSize',6);
    set(gca,'YScale','log','XScale','log','FontSize',18);
    axis([1e-2 2e2 1e-2 2e2]); grid;

    text(2e-2,100,sprintf('rho=%.2f',c), 'HorizontalAlignment','left', 'FontSize',18);
    xlabel('Prediction');
    ylabel('Expression');
    title(types(i));
end
set(gcf,'PaperSize',[80 40],'PaperPosition',[0 0 80 40]); print(gcf,'-dpdf','-r300','F4-model-modC.pdf');

figure(1); clf;
for i=1:6;
    subplot(2,3,i);
    ee=expr(:,i); b5hC=M.body.hmC(:,i)+1e-4; bmod=M.body.modC(:,i)+1e-4; b5C=bmod - b5hC; b5C(b5C<0)=0; br = 100*b5hC./bmod;
	k = 25; p = 1.5; ok = ~isnan(ee); N  = sum(ok);
	[~,ord0] = sort(ee(ok), 'ascend'); idxAll = find(ok); ord = idxAll(ord0);
	u = linspace(0,1,k+1); rEdges = floor( 1 + (N-1) * (1 - (1-u).^p) ); rEdges(end) = N+1;

	med_b5hC = nan(k,1); med_b5C = nan(k,1); med_bmod = nan(k,1); med_br  = nan(k,1); med_count = nan(k,1);
	for d = 1:k
		idx = ord(rEdges(d):rEdges(d+1)-1); med_b5hC(d) = nanmedian(b5hC(idx)); med_b5C(d)  = nanmedian(b5C(idx));
		med_bmod(d) = nanmedian(bmod(idx)); med_br(d)   = nanmedian(br(idx)); med_count(d) = numel(idx);
	end
	cmap = parula(k+4); cmap = cmap(2:end-3,:); x = med_bmod; y = med_br;
	plot(x, y, '-','Color',[0.3 0.3 0.3],'LineWidth',3);
	% plot arrows between points
	for d = 1:k-1,
		hold on;
		quiver(x(d), y(d), x(d+1)-x(d), y(d+1)-y(d), 0, 'Color',[0.3 0.3 0.3], 'MaxHeadSize',1.5, 'AutoScale','off', 'LineWidth',3);
		hold off;
	end
	hold on;
	for d = 1:k, plot(x(d), y(d), 'o','Color',cmap(d,:),'MarkerSize',10,'MarkerFaceColor',cmap(d,:),'MarkerEdgeColor','none'); end
	hold off;
	xlabel('5hmC+5mC'); ylabel('5hmC/modC'); title(types(i)); set(gca,'FontSize',17); grid; axis([0 100 0 50]);
	yt = get(gca,'YTick'); yticks = arrayfun(@(v) sprintf('%.0f%%',v), yt, 'UniformOutput', false);
	xt = get(gca,'XTick'); xticks = arrayfun(@(v) sprintf('%.0f%%',v), xt, 'UniformOutput', false);
	set(gca,'YTickLabel',yticks,'XTickLabel',xticks);
end	
set(gcf,'PaperSize',[50 30],'PaperPosition',[0 0 50 30]); print(gcf,'-dpdf','-r300','F4-expression2.pdf');


figure(1); clf;
for i=1:6;
    subplot(2,3,i);
    ee=expr(:,i); b5hC=M.body.hmC(:,i)+1e-4; bmod=M.body.modC(:,i)+1e-4; b5C=bmod-b5hC; b5C(b5C<0)=0; br=100*b5hC./bmod;
	k = 15; p = 3.25; ok = ~isnan(ee); N  = sum(ok); % k = 25; p = 3.1; ok = ~isnan(ee); N  = sum(ok);
	[~,ord0] = sort(ee(ok), 'ascend'); idxAll = find(ok); ord = idxAll(ord0);
	u = linspace(0,1,k+1); rEdges = floor( 1 + (N-1) * (1 - (1-u).^p) ); rEdges(end) = N+1;

	tt = nan(k,1); med_b5hC=tt; med_bmod=tt; med_br=tt; med_count=tt; med_expr=tt; med_b5C=tt;
	for d = 1:k
		idx = ord(rEdges(d):rEdges(d+1)-1);
		med_b5hC(d)=nanmedian(b5hC(idx)); med_b5C(d)=nanmedian(b5C(idx)); med_expr(d)=nanmedian(ee(idx));
		med_bmod(d)=nanmedian(bmod(idx)); med_br(d) =nanmedian(br(idx));  med_count(d) = numel(idx);
	end
	% ttt1(:,i)=med_b5C; ttt2(:,i)=med_b5hC;
	cmap = parula(k+4); cmap = cmap(2:end-3,:); x = med_b5C; y = med_b5hC;
	plot(x, y, '-','Color',[0.3 0.3 0.3],'LineWidth',3);
	% plot arrows between points
	for d = 1:k-1,
		hold on;
		quiver(x(d), y(d), x(d+1)-x(d), y(d+1)-y(d), 0, 'Color',[0.3 0.3 0.3], 'MaxHeadSize',0.25, 'AutoScale','off', 'LineWidth',3);
		hold off;
	end
	hold on;
	for d = 1:k, plot(x(d), y(d), 'o','Color',cmap(d,:),'MarkerSize',10,'MarkerFaceColor',cmap(d,:),'MarkerEdgeColor','none'); end
	hold off;
	xlabel('5mC'); ylabel('5hmC'); title(types(i)); set(gca,'FontSize',17); grid; axis([0 100 0 50]);
	yt = get(gca,'YTick'); yticks = arrayfun(@(v) sprintf('%.0f%%',v), yt, 'UniformOutput', false);
	xt = get(gca,'XTick'); xticks = arrayfun(@(v) sprintf('%.0f%%',v), xt, 'UniformOutput', false);
	set(gca,'YTickLabel',yticks,'XTickLabel',xticks);

	st = x(1)+y(1); st = floor((5+st)/10)*10; en = x(end)+y(end); en = floor((5+en)/10)*10;
	hold on;
	for C = 0:10:150,
		x0 = max(0, C-50); x1 = min(100, C);  % clip to axis([0 100 0 50])
		if C==st || C==en,
			plot([x0 x1], [C-x0 C-x1], '-', 'Color',[0.85 .7 .7],'LineWidth',0.75); 
		else
			plot([x0 x1], [C-x0 C-x1], '--', 'Color',[0.85 .85 .85],'LineWidth',0.75); 
		end
	end
	hold off;
end	
set(gcf,'PaperSize',[50 30],'PaperPosition',[0 0 50 30]); print(gcf,'-dpdf','-r300','F4-expression.pdf');


figure(4); clf;
for i=1:6,
	subplot(2,3,i);
	x=M.body.mC(:,i);
	y=M.body.hmC(:,i);
	c=expr(:,i);
	clim = 2; if i==6, clim=25; end
	hexbin(x,y,c,'NumBins',35,'BinFcn',@mean,'MinCount',1,'CLim',[0 clim], 'axes',[0 100 0 50]);
	axis([0 100 0 50]); set(gca,'FontSize',18);
	map=parula(30); map=map(1:25,:); colormap(map); cb=colorbar; set(cb,'Ticks',[]);
	title(types{i});
	xlabel('5mC'); ylabel('5hmC'); title(types(i)); set(gca,'FontSize',18, 'XLim',[0 100]); grid on;
	yt = get(gca,'YTick'); yticks = arrayfun(@(v) sprintf('%.0f%%',v), yt, 'UniformOutput', false);
	xt = get(gca,'XTick'); xticks = arrayfun(@(v) sprintf('%.0f%%',v), xt, 'UniformOutput', false);
	set(gca,'YTick', yt, 'XTick', xt, 'YTickLabel',yticks,'XTickLabel',xticks);
end
set(gcf,'PaperSize',[70 35],'PaperPosition',[0 0 70 35]); print(gcf,'-dpdf','-r300','F5-expression.pdf');
