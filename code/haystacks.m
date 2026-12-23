% function [] = analyze_panc_5hmC_table()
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
noncoding = ismember(T.protID,'');
len = T.("body length");
strand = T.("strand");
% calculate 3-UTR legnth by subtracting "to" from "cds_to" (for positive strand) or "cds_from" from "from" (for negative strand)
len3UTR = nan(height(T),1);
I = find(strand == "+"); len3UTR(I) = T.to(I) - T.cdsTo(I);
I = find(strand == "-"); len3UTR(I) = T.cdsFrom(I) - T.from(I);

% Expression columns
expr = nan(height(T), 5);
for i = 1:5,
   % col = cellTypes(i) + " scRNA HPAP"; expr(:,i) = 100 * T.(col);
   % col = "Baron " + cellTypes(i) + " scRNA"; expr(:,i) = T.(col);
   col = "Kang snRNA " + cellTypes(i); expr(:,i) = T.(col);
   % col = "Kang scRNA " + cellTypes(i); expr(:,i) = T.(col);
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


gg = {'NKX6-1','PDX1','MAFA','INS','IAPP','GCK','GCG','CLPS','ARX',...
	'CELA3A','SST','CPA1','TTR','SLC2A2','MAFB','LEPR','PRSS1',...
	'REG1','KRT19','CFTR','SOX9','LDHA','GAST','PAX6','NKX2-2',...
	'PCSK1','PCSK2','CPE','CHGA','CHGB'};
gg = {'INS','GCG','SST','IAPP', 'GAST','CLPS','MAFA','PDX1','CFTR','PRSS1','REG1'}; gg=gg(end:-1:1);
% gg = {'TAC1','CX3CL1','SCN4A','MUSK','HSPA5','HERPUD1','MTHFD2','PTGS2','TBX21','MOCOS','CST7','LAMP3',...
% 	'IL12RB2','TBX15','CDC6','DERL3','SLC17A9','TRIB3','SGCG','FGF21','AGR2','P2RX1','CHRNE','CRTAM',...
% 		'IFNG','ULBP1','PTP4A1','SLC17A2','IRX4','IL1RL1','TCF21','TNFSF18','ZBP1','TREM1','WNT1',...
% 		'ADM2','SDF2L1','CHAC1','CDH15','KLHDC7B','IDO1','XAF1','LYVE1','KLRC1','PSAT1','IL6','CASP5',...
% 		'ITPKA','CH25H','FGF2','CXCL9','C4orf17','INHBE','WARS1','SECTM1','XCL1','XCL2','TRPM8','MYH15',...
% 		'MANF','IGFBP1','HYOU1','MKX','SLC7A11','OLAH','GBP5','PDIA4','GLYATL2','MEGF11','WNT9B','RCAN1',...
% 		'ST6GALNAC6','ATF3','IL24','RFTN2','SPTA1','PTX3','IL31RA','TMEM71','PLEKHF1','HSP90B1','MEI1',...
% 		'BEST1','CXCL10','CXCL11','WNT10B','HOXB9','SDR16C5','MUCL1','DDIT3','ZBED2','ZNF114','ERFE',...
% 		'MSC','BHLHA15','IZUMO1','GPR1','CRELD2','DNAH17','HMX3','PAX9','PNLIPRP3','TRIM40','TRIM31',...
% 		'FER1L6','RNF148','SLFN14','FOXD1','AL157935.2','SLC22A31','CBSL','CCDC163'};
% gg = {'TBX21','CST7','LAMP3','DERL3','SGCG','FGF21','IFNG','WNT1','KLHDC7B','IDO1','CXCL9','INHBE','XCL2','IGFBP1','MKX','OLAH','MEI1','ZBED2','GPR1','PNLIPRP3'};

types = ["Beta","Delta","Alpha","Duct","Acinar","T"];
figure(4); clf;
II = [1:6];
for j=1:6,
	i=II(j);
	subplot(2,3,j);
	% only genes with body length > 1kb, non-CpG island promoters
	JJ = find(len>=1000); fprintf('N=%d genes\n', length(JJ));
	x=M.body.mC(JJ,i);
	y=M.body.hmC(JJ,i);
	c=expr(JJ,i);
	% c=(len-len3UTR)/10000;
	% c=len3UTR/1000;
	% c=len/10000;
	clim = 2; if i==6, clim=25; end
	hexbin(x,y,c,'NumBins',35,'BinFcn',@mean,'MinCount',1,'CLim',[0 clim], 'axes',[-1 100 -.5 50]);
	% clim = 50; hexbin(x,y,c,'NumBins',50,'BinFcn',@numel,'MinCount',1,'CLim',[0 clim], 'axes',[-1 100 -.5 50]);
	set(gca,'FontSize',18);
	map=parula(30); map=map(1:25,:); colormap(map); cb=colorbar; % set(cb,'Ticks',[]);
	title(types{i});
	xlabel('5mC'); ylabel('5hmC'); title(types(i)); set(gca,'FontSize',18); grid on;
	yt = get(gca,'YTick'); yticks = arrayfun(@(v) sprintf('%.0f%%',v), yt, 'UniformOutput', false);
	xt = get(gca,'XTick'); xticks = arrayfun(@(v) sprintf('%.0f%%',v), xt, 'UniformOutput', false);
	set(gca,'YTick', yt, 'XTick', xt, 'YTickLabel',yticks,'XTickLabel',xticks);

	if j>=0,
		for g=1:length(gg),
			ggg = gg{g}; I=find(gene==ggg);
			if ~isempty(I),
				xx = M.body.mC(I,i); yy = M.body.hmC(I,i);
				text(xx,yy+1,ggg,'FontSize',4,'HorizontalAlignment','center','VerticalAlignment','middle',...
						'Color','m','BackgroundColor','w','FontWeight','bold','Margin',.1);
			end
		end
	end
end
set(gcf,'PaperSize',[60 30],'PaperPosition',[0 0 60 30]); print(gcf,'-dpdf','-r300','F5.Kang_snRNA.up.pdf');

% print a table of each gene across the 6 cell types, with 5mC and 5hmC values, and expression values
% fid = fopen('F5.epi_snRNA.xls','w');
% fprintf(fid, 'Gene\t'); for k=1:5, fprintf(fid, '%s_5hmC\t%s_5mC\t%s_modC\t%s_expr\t', types{k}, types{k}, types{k}, types{k}); end;
% fprintf(fid,'\n');
% for g=1:length(gg),
% 	ggg = gg{g}; I=find(gene==ggg);
% 	if ~isempty(I),
% 		fprintf(fid, '%s\t', ggg);
% 		for k=1:5,
% 			fprintf(fid,'%.1f%%\t%.1f%%\t%.1f%%\t%.1f\t', M.body.hmC(I,k), M.body.mC(I,k), M.body.modC(I,k), expr(I,k));
% 		end
% 		fprintf(fid, '\n');
% 	end
% end
% fclose(fid);
