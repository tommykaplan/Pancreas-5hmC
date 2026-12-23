function panc_5hmC_txn_model11(inds, nBoot, xlsxPath)
% Leave one replicate out; no gene-level cross-validation.
% Use model8 feature construction and metrics, as in corrected model10.
% Train on equal-weight mean raw modifications of the remaining replicates.
% Pooled predictions average LOO model predictions on the log scale; this
% is a descriptive benchmark, not independent validation.
if nargin < 1 || isempty(inds), inds = [0 2 16 128 73 146 219 511]; end
if nargin < 2 || isempty(nBoot), nBoot = 0; end
if nargin < 3 || isempty(xlsxPath), xlsxPath = 'Panc-5hmC-scRNA4.replicates.age-sorted.xlsx'; end
validateattributes(inds, {'numeric'}, {'vector','nonempty','integer','>=',0,'<=',511});
validateattributes(nBoot, {'numeric'}, {'scalar','integer','nonnegative'});
inds = unique(inds(:).', 'stable');
cellTypes = ["Beta","Delta","Alpha","Duct","Acinar","Blood-T"];
regions = ["promoter","body","flanking"];
allVars = {'p5mC','p5hmC','pC','b5mC','b5hmC','bC','f5mC','f5hmC','fC'};
fullVars = [allVars, {'isCGI'}];
samples = { ["Beta-41","Beta-24","Beta-32","Beta-11","Beta-43","Beta-22","Beta-28","Beta-10"], ...
    ["Delta-13","Delta-15","Delta-14"], ...
    ["Alpha-23","Alpha-31","Alpha-09","Alpha-07","Alpha-21","Alpha-27","Alpha-08"], ...
    ["Duct-30","Duct-04","Duct-06","Duct-05","Duct-26"], ...
    ["Acinar-29","Acinar-01","Acinar-02","Acinar-03"], ...
    ["Blood-T-ZD768","Blood-T-ZD801"] };
ages = { [13 18 22 31 42 56 62 69], [31 36 49], [18 22 36 38 56 62 69], ...
    [22 23 29 58 62], [22 23 55 58], [NaN NaN] };
flagged = {logical([1 0 0 0 1 0 0 0]), false(1,3), false(1,7), false(1,5), false(1,4), false(1,2)};
rng(1);
T = readtable(xlsxPath, 'Sheet','Sheet1','PreserveVariableNames',true);
isCGI = ismember(string(T.('type')), 'CGI');
regionLen = T.('to') - T.('from');
% Overwrite output files on each run to avoid duplicated records.
fm = fopen('results.model11.metrics.tsv','w'); assert(fm>0,'Cannot open metrics output');
cm = onCleanup(@() fclose(fm)); %#ok<NASGU>
fa = fopen('results.model11.age.tsv','w'); assert(fa>0,'Cannot open age output');
ca = onCleanup(@() fclose(fa)); %#ok<NASGU>
fs = fopen('results.model11.summary.tsv','w'); assert(fs>0,'Cannot open summary output');
cs = onCleanup(@() fclose(fs)); %#ok<NASGU>
fprintf(fs,'ind\tvars\tcell_type\tn_replicates\trho_mean\trho_sd\n');
header = ['ind\tvars\tcell_type\tsample\tage\tflagged\tn_pooled_eligible\tn\trho\trho_p2_5\trho_p25\trho_p75\trho_p97_5\t' ...
    'pearson\tR2\tRMSE\tMAE\tbias\tcal_slope\tcal_intercept\tdelta_rho_vs_pool\tn_train_replicates\tn_train_genes\n'];
fprintf(fm,header); fprintf(1,header);
fprintf(fa,'ind\tvars\tcell_type\tsubset\tn_samples\tage_spearman\tage_spearman_p\tslope_rho_per_year\tpearson_age\n');
for i = 1:numel(cellTypes)
    ct = cellTypes(i);
    if ct == "Blood-T", ecol = "Blood-T scRNA"; else, ecol = "Kang snRNA " + ct; end
    ee = double(T.(ecol));
    y = log10(ee+1e-4);
    names = [ct, samples{i}];
    aa = [NaN, ages{i}]; ff = [false, flagged{i}];
    X = cell(1,numel(names));
    for s = 1:numel(names)
        X{s} = features(T,names(s),regions,isCGI);
    end
    eligible = isfinite(y) & imag(y)==0 & isfinite(regionLen) & regionLen>=1000 & all(isfinite(X{1}),2);
    nGenes = sum(eligible);
    if nGenes < 5, warning('Skipping %s: fewer than five pooled eligible genes',ct); continue; end
    obs = real(y(eligible)); obsExpr = ee(eligible);
    TT = cell(1,numel(names));
    available = false(nGenes,numel(names));
    for s = 1:numel(names)
        Z = X{s}(eligible,:);
        available(:,s) = all(isfinite(Z),2);
        TT{s} = array2table(Z,'VariableNames',fullVars);
        TT{s}.y = obs;
    end
    nr = numel(names)-1;
    if nr < 2, warning('Skipping %s: fewer than two replicates',ct); continue; end
    % Average raw modifications before applying the exact v8 clipping rules.
    % Ordinary mean deliberately retains missing values (no imputation).
    raw = nan(nGenes,6,nr);
    for r = 1:numel(regions)
        for j = 1:nr
            h = 100*double(T.(regions(r)+" "+names(j+1)+" 5hmC"));
            m = 100*double(T.(regions(r)+" "+names(j+1)+" modC"));
            raw(:,2*r-1,j) = h(eligible);
            raw(:,2*r,j) = m(eligible);
        end
    end
    looTrain = cell(1,nr);
    nTrain = zeros(1,nr);
    for j = 1:nr
        z = mean(raw(:,:,setdiff(1:nr,j)),3);
        f = nan(nGenes,10);
        for r = 1:numel(regions)
            h = z(:,2*r-1); m = z(:,2*r);
            f(:,3*r-2:3*r) = [max(m-h,0),h,max(100-m,0)];
        end
        f(:,10) = double(isCGI(eligible));
        trainOK = all(isfinite(f),2);
        nTrain(j) = sum(trainOK);
        looTrain{j} = array2table(f(trainOK,:),'VariableNames',fullVars);
        looTrain{j}.y = obs(trainOK);
    end
    fprintf(2,'%s: %d pooled eligible genes; replicate evaluation counts: %s; LOO training counts: %s\n',ct,nGenes,mat2str(sum(available,1)),mat2str(nTrain));
    for ind = inds
        mask = logical(bitget(uint32(ind),1:numel(allVars)));
        vars = [allVars(mask), {'isCGI'}]; varsStr = strjoin(vars,';');
        pred = nan(nGenes,numel(names));
        poolPred = nan(nGenes,nr);
        for j = 1:nr
            if nTrain(j)<5
                warning('Skipping %s: fewer than five training genes',names(j+1));
                continue;
            end
            rng(10000+512*i+ind);
            mdl = fitrgam(looTrain{j}(:,[vars, {'y'}]),'y','CategoricalPredictors','isCGI');
            te = available(:,j+1);
            if any(te)
                pred(te,j+1) = predict(mdl,TT{j+1}(te,[vars, {'y'}]));
            end
            poolPred(:,j) = predict(mdl,TT{1}(:,[vars, {'y'}]));
        end
        % Require every LOO model for the descriptive pooled ensemble.
        if all(nTrain>=5), pred(:,1) = mean(poolPred,2); end
        rhos = nan(1,numel(names));
        for s = 1:numel(names)
            % Match model8: calculate rho before filtering regression pairs.
            use = available(:,s);
            if (s==1 && any(nTrain<5)) || (s>1 && nTrain(s-1)<5), use(:)=false; end
            hAll = max(10.^pred(use,s)-1e-4,0);
            eAll = obsExpr(use);
            rho = NaN;
            if numel(eAll)>=2
                rho = corr(hAll,eAll,'type','Spearman','rows','pairwise');
            end
            rhos(s) = rho;
            pp = pred(use,s); oo = obs(use);
            ok = isfinite(hAll) & isfinite(eAll) & isfinite(pp) & isfinite(oo);
            p = pp(ok); o = oo(ok); e = eAll(ok); h = hAll(ok);
            nEval = numel(o);
            % Same bootstrap seed as model8; gene sets can differ across profiles.
            stream = RandStream('mt19937ar','Seed',1000+i);
            bootRho = nan(nBoot,1);
            for b = 1:nBoot
                if nEval < 2, break; end
                ix = randi(stream,nEval,nEval,1);
                bootRho(b) = corr(h(ix),e(ix),'type','Spearman');
            end
            q = nan(1,4);
            if any(isfinite(bootRho)), q = prctile(bootRho(isfinite(bootRho)),[2.5 25 75 97.5]); end
            err = p-o; sst = sum((o-mean(o)).^2); R2 = NaN;
            if sst>0, R2 = 1-sum(err.^2)/sst; end
            RMSE = sqrt(mean(err.^2)); MAE = mean(abs(err)); bias = mean(err);
            pearson = NaN; cal = [NaN NaN];
            if nEval >= 2
                pearson = corr(o,p,'type','Pearson');
                if max(p)>min(p), cal = polyfit(p,o,1); end
            end
            trainCount = NaN;
            if s>1, trainCount = nTrain(s-1); end
            line = sprintf(['%d\t%s\t%s\t%s\t%.8g\t%d\t%d\t%d' repmat('\t%.8g',1,13) '\t%d\t%.8g\n'], ...
                ind,varsStr,ct,names(s),aa(s),ff(s),nGenes,nEval,rho,q,pearson,R2,RMSE,MAE,bias,cal(1),cal(2),rho-rhos(1),nr-1,trainCount);
            fprintf(fm,'%s',line); fprintf(1,'%s',line);
        end
        % Summarise held-out replicate correlations (exclude pooled ensemble).
        % Include flagged samples and samples with unknown ages.
        replicateRho = rhos(2:end);
        replicateRho = replicateRho(isfinite(replicateRho));
        nRep = numel(replicateRho);
        rhoMean = NaN; rhoSD = NaN;
        if nRep >= 1, rhoMean = mean(replicateRho); end
        if nRep >= 2, rhoSD = std(replicateRho,0); end % sample SD (n-1)
        fprintf(fs,'%d\t%s\t%s\t%d\t%.8g\t%.8g\n', ...
            ind,varsStr,ct,nRep,rhoMean,rhoSD);
        % Age analysis uses biological replicates only, not the pooled profile.
        for mode = 1:2
            use = isfinite(aa) & isfinite(rhos);
            if mode==1, label='all'; else, label='exclude_flagged'; use=use & ~ff; end
            if mode==2 && ~any(ff), continue; end
            a = aa(use).'; r = rhos(use).'; ns = numel(a);
            rs=NaN; pv=NaN; slope=NaN; rp=NaN;
            if ns>=3 && max(a)>min(a) && max(r)>min(r)
                [rs,pv]=corr(a,r,'type','Spearman');
                c=polyfit(a,r,1); slope=c(1); rp=corr(a,r,'type','Pearson');
            end
            fprintf(fa,'%d\t%s\t%s\t%s\t%d\t%.8g\t%.8g\t%.8g\t%.8g\n',ind,varsStr,ct,label,ns,rs,pv,slope,rp);
        end
    end
end
end

function X = features(T,sample,regions,isCGI)
X = nan(height(T),10);
for r = 1:numel(regions)
    h = 100*double(T.(regions(r)+" "+sample+" 5hmC"));
    m = 100*double(T.(regions(r)+" "+sample+" modC"));
    X(:,3*r-2:3*r) = [max(m-h,0),h,max(100-m,0)];
    % Intentionally match model8 missing-value and clipping semantics.
end
X(:,10)=double(isCGI);
end
