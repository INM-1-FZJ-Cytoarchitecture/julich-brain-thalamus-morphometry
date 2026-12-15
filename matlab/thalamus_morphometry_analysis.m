function thalamus_morphometry_analysis(data_csv, out_dir, nperm)
% THALAMUS_MORPHOMETRY_ANALYSIS  Statistics of the cellular morphometry of 29 thalamic nuclei.
%
%   thalamus_morphometry_analysis(data_csv, out_dir)
%   thalamus_morphometry_analysis(data_csv, out_dir, nperm)
%
% Input   data_csv  data/thalamus_morphometric_features.csv (one area-weighted
%                   feature set per subject x section x nucleus x hemisphere, n = 4,830)
%         out_dir   folder for the result tables (created if missing)
%         nperm     number of permutations (default 4999, as in the paper)
%
% Analyses (see STAR Methods of the paper)
%   1. Per feature, linear mixed model (REML)
%         feature ~ nucleus + area_z + hemisphere + (1|subject) + (1|subject:section)
%      omnibus Type-III F with Satterthwaite df, partial eta^2, Box-Cox transform
%      chosen by residual normality (Shapiro-Wilk W)              -> Table 4
%   2. Pairwise contrasts of the 406 nucleus pairs per feature, FDR within feature
%      and across all 5,684 tests                                 -> Results text
%   3. Subject x nucleus aggregates (n = 290): global PERMANOVA (location) and
%      PERMDISP (dispersion), nucleus labels permuted within subject -> Results text
%   4. Pairwise multivariate PERMANOVA of the 406 pairs, FDR      -> Figure 2
%   Robustness layers: slope homogeneity (nucleus x area_z), cluster-robust omnibus,
%   sensitivity models, variance components, feature redundancy, VIM/VLP/VPL contrasts.
%
% Requires MATLAB R2025b or newer with the Statistics and Machine Learning Toolbox.

if nargin < 3 || isempty(nperm); nperm = 4999; end
if ~exist(out_dir, 'dir'); mkdir(out_dir); end
rng(20260529);   % fixed seed: the permutation p-values of the paper are reproduced exactly

%% --- Load ----------------------------------------------------------------
T = readtable(data_csv, 'TextType', 'string');
fprintf('Loaded %d observations from %s\n', height(T), data_csv);

% Nuclei in anatomical order (reference level of the models = AD)
anat_order = ["AD","AM","AV","LD","MD","MV","LP","PuA","PuI","PuL","PuM", ...
              "VA","VAmc","VIM","VLP","VLa","VM","VPL","VPM","VPMpc","VPi", ...
              "CeM","CL","CM","ILvp","Pf","sPf","Rt","ZI"];
% Category order of the subjects as in the original run. Only the order in which
% the subjects are visited by the seeded permutation loops depends on it; all model
% fits are independent of it.
subject_order = ["sub-10","sub-11","sub-12","sub-13","sub-21", ...
                 "sub-05","sub-06","sub-07","sub-08","sub-09"];
trio = ["VIM","VLP","VPL"];

T.nucleus    = categorical(T.nucleus, anat_order);
T.subject    = categorical(T.subject, subject_order);
T.section    = categorical(string(T.section));
T.hemisphere = categorical(T.hemisphere);
T.area_z     = zscore(T.mask_area_px);
fprintf('%d observations, %d nuclei, %d subjects.\n', height(T), ...
        numel(categories(T.nucleus)), numel(categories(T.subject)));

%% --- Features and variance-stabilising transform -------------------------
feat = {
 'area_median_um2' 'size'; 'log_area_sd' 'size'; 'feret_max_mean_um' 'size'; 'area_skew' 'size';
 'circularity_mean' 'shape'; 'eccentricity_mean' 'shape'; 'solidity_mean' 'shape';
 'cell_density_per_mm2' 'density'; 'total_cell_area_fraction' 'density';
 'intensity_mean_mean' 'intensity'; 'intensity_std_mean' 'intensity';
 'nn_dist_mean_um' 'spatial'; 'clark_evans_R' 'spatial'; 'voronoi_area_cv' 'spatial'};
fnames = feat(:,1); fgroup = feat(:,2); nF = numel(fnames);
lam_grid = [-1 -0.5 0 0.33 0.5 1 2]; simple = [0 0.5 1];
mcol = cell(nF,1); chosen_lam = nan(nF,1); tname = strings(nF,1);
RHS = 'nucleus + area_z + hemisphere + (1|subject) + (1|subject:section)';
for i = 1:nF
    x = T.(fnames{i}); Wbest = -inf; lbest = 1;
    for lam = lam_grid
        xx = x; xx(xx<=0) = NaN;
        if lam == 0; y = log(xx); else; y = (xx.^lam-1)/lam; end
        sub = T(~isnan(y),:); sub.y = y(~isnan(y));
        try; lme = fitlme(sub, ['y ~ ' RHS]); W = shapiro_wilk(residuals(lme)); catch; W = -inf; end
        if W > Wbest+0.005 || (abs(W-Wbest) <= 0.005 && ismember(lam,simple) && ~ismember(lbest,simple))
            Wbest = W; lbest = lam;
        end
    end
    chosen_lam(i) = lbest; xx = x; xx(xx<=0) = NaN; m = ['m_' fnames{i}];
    switch lbest
        case 0;    T.(m) = log(xx);              tname(i) = "log";
        case 1;    T.(m) = xx;                   tname(i) = "none";
        case 0.5;  T.(m) = sqrt(xx);             tname(i) = "sqrt";
        case -1;   T.(m) = 1./xx;                tname(i) = "inverse";
        otherwise; T.(m) = (xx.^lbest-1)/lbest;  tname(i) = "boxcox";
    end
    mcol{i} = m;
end

%% --- Omnibus LMM, variance components, slope homogeneity, robust F -------
omni = table('Size',[nF 11],'VariableTypes',{'string','string','string','double','double','double','double','double','double','double','double'}, ...
 'VariableNames',{'feature','group','transform','lambda','F','df1','df2_satt','p_omnibus','partial_eta2','resid_shapiro_W','p_slope_homog'});
VC  = table('Size',[nF 6],'VariableTypes',{'string','double','double','double','double','double'}, ...
 'VariableNames',{'feature','var_subject','var_section','var_resid','ICC_subject','ICC_section'});
INT = table('Size',[nF 5],'VariableTypes',{'string','double','double','double','double'}, ...
 'VariableNames',{'feature','eta2_interaction','p_interaction','n_crossover_sig_pairs','frac_crossover_sig'});
ROB = table('Size',[nF 4],'VariableTypes',{'string','double','double','double'}, ...
 'VariableNames',{'feature','F_robust','df2_clusters','p_robust_clusterSE'});
azq = containers.Map('KeyType','char','ValueType','any');   % observed 5-95 % range of area_z
for k = 1:numel(anat_order); az = T.area_z(T.nucleus==anat_order(k)); azq(char(anat_order(k))) = prctile(az,[5 95]); end
lmes = cell(nF,1);
for i = 1:nF
    f = mcol{i}; sub = T(~isnan(T.(f)),:);
    lme = fitlme(sub, sprintf('%s ~ %s', f, RHS)); lmes{i} = lme;
    av = anova(lme, 'DFMethod', 'satterthwaite'); r = strcmp(av.Term, 'nucleus');
    F = av.FStat(r); df1 = av.DF1(r); df2 = av.DF2(r);
    omni.feature(i) = fnames{i}; omni.group(i) = fgroup{i}; omni.transform(i) = tname(i); omni.lambda(i) = chosen_lam(i);
    omni.F(i) = F; omni.df1(i) = df1; omni.df2_satt(i) = df2; omni.p_omnibus(i) = av.pValue(r);
    omni.partial_eta2(i) = (F*df1)/(F*df1+df2); omni.resid_shapiro_W(i) = shapiro_wilk(residuals(lme));

    % slope homogeneity: nucleus x area_z (likelihood ratio, ML)
    INT.feature(i) = fnames{i};
    try
        l1 = fitlme(sub, sprintf('%s ~ nucleus + area_z + hemisphere + (1|subject) + (1|subject:section)',f), 'FitMethod','ML');
        l2 = fitlme(sub, sprintf('%s ~ nucleus*area_z + hemisphere + (1|subject) + (1|subject:section)',f), 'FitMethod','ML');
        LR = 2*(l2.LogLikelihood-l1.LogLikelihood); ddf = l2.NumCoefficients-l1.NumCoefficients;
        omni.p_slope_homog(i) = 1-chi2cdf(LR,ddf); INT.p_interaction(i) = omni.p_slope_homog(i);
        ai = anova(l2, 'DFMethod','satterthwaite'); ri = strcmp(ai.Term, 'nucleus:area_z');
        INT.eta2_interaction(i) = (ai.FStat(ri)*ai.DF1(ri))/(ai.FStat(ri)*ai.DF1(ri)+ai.DF2(ri));
    catch
        omni.p_slope_homog(i) = NaN; INT.p_interaction(i) = NaN; INT.eta2_interaction(i) = NaN;
    end

    % cluster-robust omnibus (CR1, clusters = subject:section)
    [Fr,pr,G] = cluster_robust_omnibus(sub, f);
    ROB.feature(i) = fnames{i}; ROB.F_robust(i) = Fr; ROB.df2_clusters(i) = G; ROB.p_robust_clusterSE(i) = pr;

    % variance components / ICC
    [psi,mse] = covarianceParameters(lme); vb = psi{1}; vs = psi{2};
    VC.feature(i) = fnames{i}; VC.var_subject(i) = vb; VC.var_section(i) = vs; VC.var_resid(i) = mse;
    VC.ICC_subject(i) = vb/(vb+vs+mse); VC.ICC_section(i) = vs/(vb+vs+mse);
end
omni.p_omnibus_fdr = fdr_bh(omni.p_omnibus);
[~,oidx] = sort(omni.p_omnibus); omni = omni(oidx,:);
writetable(omni, fullfile(out_dir,'omnibus_results.csv'));
writetable(VC,   fullfile(out_dir,'variance_components.csv'));
writetable(ROB,  fullfile(out_dir,'omnibus_robust_clusterSE.csv'));
fprintf('Omnibus LMM done (%d features).\n', nF);

%% --- Sensitivity: + (1|subject:nucleus) and subject-level OLS -------------
SS = table('Size',[nF 7],'VariableTypes',{'string','double','double','double','double','double','double'}, ...
 'VariableNames',{'feature','F_primary','p_primary','F_S1_subjectXnucleus','p_S1','F_S2_subjectlevel','p_S2'});
for i = 1:nF
    f = mcol{i}; sub = T(~isnan(T.(f)),:); k = omni.feature==fnames{i};
    SS.feature(i) = fnames{i}; SS.F_primary(i) = omni.F(k); SS.p_primary(i) = omni.p_omnibus(k);
    try
        l1 = fitlme(sub, sprintf('%s ~ %s + (1|subject:nucleus)', f, RHS));
        a1 = anova(l1, 'DFMethod','satterthwaite'); r = strcmp(a1.Term,'nucleus');
        SS.F_S1_subjectXnucleus(i) = a1.FStat(r); SS.p_S1(i) = a1.pValue(r);
    catch; SS.F_S1_subjectXnucleus(i) = NaN; SS.p_S1(i) = NaN; end
    g = findgroups(sub.subject, sub.nucleus);
    Tb = table(splitapply(@mean,sub.(f),g), splitapply(@mean,sub.area_z,g), ...
               categorical(splitapply(@(x)x(1),sub.nucleus,g)), 'VariableNames',{'y','area_z','nucleus'});
    try
        lm = fitlm(Tb, 'y ~ nucleus + area_z'); ac = anova(lm); r = strcmp(ac.Properties.RowNames,'nucleus');
        SS.F_S2_subjectlevel(i) = ac.F(r); SS.p_S2(i) = ac.pValue(r);
    catch; SS.F_S2_subjectlevel(i) = NaN; SS.p_S2(i) = NaN; end
end
writetable(SS, fullfile(out_dir,'omnibus_sensitivity.csv'));

%% --- Pairwise contrasts per feature (FDR within feature and global) ------
nuc = categories(T.nucleus); pairs = nchoosek(1:numel(nuc),2); nP = size(pairs,1);
PW = table('Size',[nF*nP 11],'VariableTypes',[repmat({'string'},1,3) repmat({'double'},1,8)], ...
 'VariableNames',{'feature','nucleusA','nucleusB','est_transformed','se','ci_lo','ci_hi','ratio_AoverB','p','p_fdr_within_feature','p_fdr_global'});
r = 0;
for i = 1:nF
    lme = lmes{i}; cn = lme.CoefficientNames; beta = lme.Coefficients.Estimate; Cov = lme.CoefficientCovariance;
    pv = nan(nP,1); es = pv; se = pv;
    for j = 1:nP
        H = coefE(cn,nuc{pairs(j,1)}) - coefE(cn,nuc{pairs(j,2)});
        es(j) = H*beta; se(j) = sqrt(H*Cov*H'); pv(j) = coefTest(lme,H);
    end
    pf = fdr_bh(pv);
    for j = 1:nP
        r = r+1; PW.feature(r) = fnames{i}; PW.nucleusA(r) = nuc{pairs(j,1)}; PW.nucleusB(r) = nuc{pairs(j,2)};
        PW.est_transformed(r) = es(j); PW.se(r) = se(j); PW.ci_lo(r) = es(j)-1.96*se(j); PW.ci_hi(r) = es(j)+1.96*se(j);
        if tname(i)=="log"; PW.ratio_AoverB(r) = exp(es(j)); else; PW.ratio_AoverB(r) = NaN; end
        PW.p(r) = pv(j); PW.p_fdr_within_feature(r) = pf(j);
    end
end
PW.p_fdr_global = fdr_bh(PW.p);
writetable(PW, fullfile(out_dir,'pairwise_comparisons.csv'));
fprintf('Pairwise per feature: %d tests, FDR<0.05 within feature = %d, global = %d\n', ...
        height(PW), sum(PW.p_fdr_within_feature<0.05), sum(PW.p_fdr_global<0.05));

%% --- In-range crossover of the nucleus x area_z slopes -------------------
for i = 1:nF
    f = mcol{i}; sub = T(~isnan(T.(f)),:); sub.y = sub.(f);
    l2 = fitlme(sub, 'y ~ nucleus*area_z + hemisphere + (1|subject) + (1|subject:section)');
    cn = l2.CoefficientNames; b = l2.Coefficients.Estimate;
    gv = @(nm) sum(b(strcmp(cn,nm)));
    a0 = zeros(numel(nuc),1); sk = a0;
    for k = 1:numel(nuc)
        a0(k) = gv('(Intercept)') + gv(['nucleus_' nuc{k}]);
        sk(k) = gv('area_z') + gv(['nucleus_' nuc{k} ':area_z']);
    end
    Pf = PW(PW.feature==fnames{i},:); nc = 0; ns = 0;
    for j = 1:nP
        ia = pairs(j,1); ib = pairs(j,2);
        if Pf.p_fdr_within_feature(j) >= 0.05; continue; end
        ns = ns+1; qa = azq(nuc{ia}); qb = azq(nuc{ib});
        lo = max(qa(1),qb(1)); hi = min(qa(2),qb(2)); if hi <= lo; continue; end
        dlo = (a0(ia)+sk(ia)*lo)-(a0(ib)+sk(ib)*lo); dhi = (a0(ia)+sk(ia)*hi)-(a0(ib)+sk(ib)*hi);
        if sign(dlo)~=sign(dhi) && abs(dlo)>1e-9 && abs(dhi)>1e-9; nc = nc+1; end
    end
    INT.n_crossover_sig_pairs(i) = nc; INT.frac_crossover_sig(i) = nc/max(ns,1);
end
writetable(INT, fullfile(out_dir,'interaction_diagnostics.csv'));

%% --- VIM / VLP / VPL contrasts per feature --------------------------------
VV = table('Size',[nF 10],'VariableTypes',[repmat({'string'},1,2) repmat({'double'},1,8)], ...
 'VariableNames',{'feature','transform','p_joint','p_joint_fdr','est_VIMmVLP','p_VIMvVLP','est_VIMmVPL','p_VIMvVPL','est_VLPmVPL','p_VLPvVPL'});
for i = 1:nF
    lme = lmes{i}; cn = lme.CoefficientNames; beta = lme.Coefficients.Estimate;
    h1 = coefE(cn,'VIM')-coefE(cn,'VLP'); h2 = coefE(cn,'VIM')-coefE(cn,'VPL'); h3 = coefE(cn,'VLP')-coefE(cn,'VPL');
    VV.feature(i) = fnames{i}; VV.transform(i) = tname(i); VV.p_joint(i) = coefTest(lme,[h1; h3]);
    VV.est_VIMmVLP(i) = h1*beta; VV.p_VIMvVLP(i) = coefTest(lme,h1);
    VV.est_VIMmVPL(i) = h2*beta; VV.p_VIMvVPL(i) = coefTest(lme,h2);
    VV.est_VLPmVPL(i) = h3*beta; VV.p_VLPvVPL(i) = coefTest(lme,h3);
end
VV.p_joint_fdr = fdr_bh(VV.p_joint); [~,vi] = sort(VV.p_joint); VV = VV(vi,:);
writetable(VV, fullfile(out_dir,'vim_vlp_vpl_per_feature.csv'));

%% --- Subject x nucleus aggregates (n = 290) -------------------------------
gA = findgroups(T.subject, T.nucleus);
A = table(splitapply(@(x)x(1),T.subject,gA), removecats(splitapply(@(x)x(1),T.nucleus,gA)), ...
          splitapply(@(v)mean(v,'omitnan'),T.area_z,gA), 'VariableNames',{'subject','nucleus','area'});
Y = zeros(max(gA),nF);
for i = 1:nF; Y(:,i) = splitapply(@(v)mean(v,'omitnan'),T.(mcol{i}),gA); end

%% --- Global PERMANOVA / PERMDISP ------------------------------------------
GA = global_mv(A, Y, true(height(A),1), 'all 29 nuclei', nperm);
GT = global_mv(A, Y, ismember(string(A.nucleus),trio), 'VIM/VLP/VPL', nperm);
writetable(GA, fullfile(out_dir,'global_multivariate_all_nuclei.csv'));
writetable(GT, fullfile(out_dir,'vim_vlp_vpl_global.csv'));
writetable(permdisp_per_nucleus(A,Y,anat_order), fullfile(out_dir,'permdisp_per_nucleus.csv'));

%% --- Pairwise multivariate PERMANOVA (Figure 2) ---------------------------
ok = all(~isnan(Y),2); SA = A(ok,:); YA = zscore(Y(ok,:));
B = dummyvar(removecats(SA.subject)); X = [ones(height(SA),1) SA.area B(:,2:end)];
YR = YA - X*(X\YA); gN = removecats(SA.nucleus); bS = double(removecats(SA.subject));
nucM = categories(gN); prM = nchoosek(1:numel(nucM),2);
PMV = table('Size',[size(prM,1) 5],'VariableTypes',{'string','string','double','double','double'}, ...
 'VariableNames',{'nucleusA','nucleusB','pseudoF','p','p_fdr'});
for j = 1:size(prM,1)
    a = nucM{prM(j,1)}; b = nucM{prM(j,2)}; sel = gN==a | gN==b;
    [F,p] = permanova(YR(sel,:), removecats(gN(sel)), bS(sel), nperm);
    PMV.nucleusA(j) = a; PMV.nucleusB(j) = b; PMV.pseudoF(j) = F; PMV.p(j) = p;
end
PMV.p_fdr = fdr_bh(PMV.p);
writetable(PMV, fullfile(out_dir,'pairwise_multivariate.csv'));
fprintf('Pairwise multivariate: %d pairs, FDR<0.05 = %d, nominal only = %d\n', ...
        height(PMV), sum(PMV.p_fdr<0.05), sum(PMV.p<0.05 & PMV.p_fdr>=0.05));

%% --- Feature redundancy -----------------------------------------------------
Yz = zscore(Y(all(~isnan(Y),2),:)); R = corr(Yz); offdiag = R(~eye(nF));
[~,~,~,~,expl] = pca(Yz); k95 = find(cumsum(expl)>=95,1);
RD = table(fnames(:),'VariableNames',{'feature'});
RD.mean_abs_corr_with_others = arrayfun(@(j)mean(abs(R(j,[1:j-1 j+1:nF]))),(1:nF)');
writetable(RD, fullfile(out_dir,'feature_redundancy.csv'));
fid = fopen(fullfile(out_dir,'feature_redundancy_summary.txt'),'w');
fprintf(fid,'Mean |pairwise correlation| across 14 features = %.3f (max=%.3f)\n',mean(abs(offdiag)),max(abs(offdiag)));
fprintf(fid,'PCA effective dimensionality: %d PCs explain >=95%% variance (of 14).\n',k95);
fprintf(fid,'Variance explained by PC1..PC5: %s %%\n',strjoin(compose('%.1f',expl(1:5)'),' '));
fclose(fid);
fprintf('Analysis finished. Results in %s\n', out_dir);
end

%% ============================ helpers ======================================
function e = coefE(cn, level)
% contrast vector selecting the fixed effect of one nucleus (zero for the reference AD)
e = double(strcmp(cn, ['nucleus_' level]));
end

function [Fr,pr,G] = cluster_robust_omnibus(sub, fcol)
% CR1 cluster-robust Wald F for the nucleus block; clusters = subject:section
y = sub.(fcol);
O = dummyvar(removecats(sub.nucleus)); O = O(:,2:end);
H = dummyvar(removecats(sub.hemisphere)); H = H(:,2:end);
X = [ones(numel(y),1) O sub.area_z H];
b = X\y; e = y-X*b; [N,kp] = size(X);
clus = findgroups(sub.subject, sub.section); G = max(clus);
bread = inv(X'*X); meat = zeros(kp);
for g = 1:G; sc = X(clus==g,:)'*e(clus==g); meat = meat+sc*sc'; end
V = (G/(G-1))*((N-1)/(N-kp)) * (bread*meat*bread);
q = size(O,2); idx = 2:(1+q); bR = b(idx);
Fr = (bR'*(V(idx,idx)\bR))/q; pr = 1-fcdf(Fr,q,max(G-q,1));
end

function G = global_mv(A, Y, keep, tag, nperm)
% PERMANOVA (location) + PERMDISP on subject x nucleus aggregates; subject and
% area_z residualised; nucleus labels permuted within subject
S = A(keep,:); Yk = Y(keep,:); ok = all(~isnan(Yk),2); S = S(ok,:); Yk = Yk(ok,:);
B = dummyvar(removecats(S.subject)); X = [ones(height(S),1) S.area B(:,2:end)];
Yz = zscore(Yk); Yr = Yz - X*(X\Yz); grp = removecats(S.nucleus); blk = double(removecats(S.subject));
[F,p_perm] = permanova(Yr, grp, blk, nperm);
[Fd,p_disp] = permdisp(Yr, grp, blk, nperm);
try; [~,pw] = manova1(Yr,grp); p_wilks = pw(1); catch; p_wilks = NaN; end
G = table(string(tag), numel(grp), numel(categories(grp)), F, p_perm, Fd, p_disp, p_wilks, ...
 'VariableNames',{'set','n_obs','n_nuclei','pseudoF_location','p_permanova','F_dispersion','p_permdisp','p_manova_wilks'});
fprintf('Global %-13s n=%d k=%d pseudo-F=%.2f p=%.4f | PERMDISP F=%.2f p=%.4f\n', ...
        tag, G.n_obs, G.n_nuclei, F, p_perm, Fd, p_disp);
end

function PDN = permdisp_per_nucleus(A, Y, levels)
% mean distance of the residualised aggregates to their nucleus centroid
ok = all(~isnan(Y),2); S = A(ok,:); B = dummyvar(removecats(S.subject));
X = [ones(height(S),1) S.area B(:,2:end)]; Yz = zscore(Y(ok,:)); Yr = Yz - X*(X\Yz);
md = zeros(numel(levels),1);
for c = 1:numel(levels)
    idx = S.nucleus==levels(c); md(c) = mean(sqrt(sum((Yr(idx,:)-mean(Yr(idx,:),1)).^2,2)));
end
PDN = table(levels(:), md, 'VariableNames',{'nucleus','mean_dist_to_centroid'});
end

function [F,p] = permanova(Y, grp, blk, nperm)
N = size(Y,1); SST = sum(sum((Y-mean(Y,1)).^2)); F = permF(Y,grp,N,SST);
g = double(removecats(grp)); ge = zeros(nperm,1);
for it = 1:nperm; ge(it) = permF(Y, categorical(shuffle_within(g,blk)), N, SST); end
p = (sum(ge>=F)+1)/(nperm+1);
end

function F = permF(Y, grp, N, SST)
gg = removecats(grp); cats = categories(gg); a = numel(cats); SSW = 0;
for c = 1:a; Yc = Y(gg==cats{c},:); SSW = SSW + sum(sum((Yc-mean(Yc,1)).^2)); end
F = ((SST-SSW)/(a-1))/(SSW/(N-a));
end

function [F,p] = permdisp(Y, grp, blk, nperm)
gg = removecats(grp); cats = categories(gg); d = zeros(size(Y,1),1);
for c = 1:numel(cats); idx = gg==cats{c}; d(idx) = sqrt(sum((Y(idx,:)-mean(Y(idx,:),1)).^2,2)); end
F = anovaF(d,gg); g = double(gg); ge = zeros(nperm,1);
for it = 1:nperm; ge(it) = anovaF(d, categorical(shuffle_within(g,blk))); end
p = (sum(ge>=F)+1)/(nperm+1);
end

function gp = shuffle_within(g, blk)
% permute group labels within each block (subject)
gp = g;
for bb = unique(blk)'; ix = find(blk==bb); gp(ix) = g(ix(randperm(numel(ix)))); end
end

function F = anovaF(y, grp)
gg = removecats(grp); cats = categories(gg); a = numel(cats); N = numel(y); gm = mean(y); SSB = 0; SSW = 0;
for c = 1:a; yc = y(gg==cats{c}); SSB = SSB + numel(yc)*(mean(yc)-gm)^2; SSW = SSW + sum((yc-mean(yc)).^2); end
F = (SSB/(a-1))/(SSW/(N-a));
end

function padj = fdr_bh(p)
% Benjamini-Hochberg adjusted p-values (NaN ignored)
p = p(:); padj = nan(size(p)); ok = ~isnan(p); ps = p(ok); m = numel(ps);
[s,ix] = sort(ps); adj = min(1, flipud(cummin(flipud(s.*m./(1:m)'))));
out = nan(m,1); out(ix) = adj; padj(ok) = out;
end

function W = shapiro_wilk(x)
% Shapiro-Wilk W statistic (Royston approximation), 3 <= n <= 5000
x = sort(x(~isnan(x))); n = numel(x); if n<3 || n>5000; W = NaN; return; end
mt = norminv(((1:n)'-0.375)/(n+0.25)); c = mt/sqrt(mt'*mt); u = 1/sqrt(n); a = c;
a(n) = -2.706056*u^5+4.434685*u^4-2.071190*u^3-0.147981*u^2+0.221157*u+c(n); a(1) = -a(n);
if n > 5
    a(n-1) = -3.582633*u^5+5.682633*u^4-1.752461*u^3-0.293762*u^2+0.042981*u+c(n-1); a(2) = -a(n-1);
    phi = (mt'*mt-2*mt(n)^2-2*mt(n-1)^2)/(1-2*a(n)^2-2*a(n-1)^2); a(3:n-2) = mt(3:n-2)/sqrt(phi);
end
W = (a'*x)^2/sum((x-mean(x)).^2);
end
