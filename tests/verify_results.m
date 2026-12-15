function ok = verify_results(results_dir, reference_dir)
% VERIFY_RESULTS  Check reproduced results against the numbers reported in the paper.
%
%   ok = verify_results(results_dir)
%   ok = verify_results(results_dir, reference_dir)
%
% results_dir    folder written by thalamus_morphometry_analysis
% reference_dir  (optional) folder with reference result tables (results/ of this
%                repository); all numeric columns are compared with relative tolerance 1e-4
%                (absorbs optimiser differences between MATLAB releases)
%
% Prints one line per check and returns true if all checks pass.

rd = @(f) readtable(fullfile(results_dir,f),'TextType','string');
chk = cell(0,4);   % {check, paper, reproduced, pass}
add = @(c,name,paper,repro,pass) [c; {name, string(paper), string(repro), pass}];

%% Data
D = readtable(fullfile(fileparts(fileparts(mfilename('fullpath'))),'data','thalamus_morphometric_features.csv'),'TextType','string');
chk = add(chk,'observations (subject x section x nucleus x hemisphere)',4830,height(D),height(D)==4830);
chk = add(chk,'nuclei',29,numel(unique(D.nucleus)),numel(unique(D.nucleus))==29);
chk = add(chk,'subjects',10,numel(unique(D.subject)),numel(unique(D.subject))==10);

%% Table 4: omnibus LMM per feature (F, partial eta^2, residual W, transform)
t4 = {'intensity_mean_mean','log',247.7,0.605,0.993; 'total_cell_area_fraction','sqrt',105.8,0.393,0.974;
      'cell_density_per_mm2','log',79.9,0.330,0.992;  'log_area_sd','log',76.4,0.320,0.994;
      'intensity_std_mean','log',75.2,0.316,0.985;    'nn_dist_mean_um','inverse',69.6,0.300,0.994;
      'eccentricity_mean','log',60.8,0.274,0.979;     'area_skew','sqrt',59.5,0.269,0.988;
      'clark_evans_R','inverse',57.3,0.260,0.932;     'solidity_mean','log',48.2,0.231,0.963;
      'area_median_um2','log',44.9,0.216,0.993;       'feret_max_mean_um','log',44.3,0.214,0.994;
      'voronoi_area_cv','log',36.2,0.182,0.995;       'circularity_mean','log',32.4,0.167,0.989};
O = rd('omnibus_results.csv');
for i = 1:size(t4,1)
    r = O(O.feature==t4{i,1},:);
    pv = sprintf('%s F=%.1f eta2=%.3f W=%.3f', t4{i,2:5});
    rv = sprintf('%s F=%.1f eta2=%.3f W=%.3f', r.transform, r.F, r.partial_eta2, r.resid_shapiro_W);
    chk = add(chk,['Table 4: ' t4{i,1}], pv, rv, strcmp(pv,rv));
end
chk = add(chk,'Table 4: df1 = 28 for all features',28,strjoin(string(unique(O.df1)),','),all(O.df1==28));
d2 = round([min(O.df2_satt) max(O.df2_satt)],-1);
chk = add(chk,'Table 4: df2 range (rounded to tens)','4490-4580',sprintf('%d-%d',d2),isequal(d2,[4490 4580]));
chk = add(chk,'Table 4: largest FDR p < 1e-155','< 1e-155',sprintf('%.2g',max(O.p_omnibus_fdr)),max(O.p_omnibus_fdr)<1e-155);

%% Global PERMANOVA on subject x nucleus aggregates
G = rd('global_multivariate_all_nuclei.csv');
rv = sprintf('n=%d pseudo-F=%.1f p=%.4f', G.n_obs, G.pseudoF_location, G.p_permanova);
chk = add(chk,'Global PERMANOVA','n=290 pseudo-F=9.1 p=0.0002',rv,strcmp(rv,'n=290 pseudo-F=9.1 p=0.0002'));

%% Figure 2: pairwise multivariate tests
P = rd('pairwise_multivariate.csv');
nsig = sum(P.p_fdr<0.05);
chk = add(chk,'Figure 2: pairs tested',406,height(P),height(P)==406);
chk = add(chk,'Figure 2: pairs different (FDR p < 0.05)',357,nsig,nsig==357);
chk = add(chk,'Figure 2: pairs not different',49,height(P)-nsig,height(P)-nsig==49);
for c = {'AM','CL',0.045,0.051; 'VLa','VPi',0.048,0.054}'
    r = pick(P,c{1},c{2}); pv = sprintf('p=%.3f FDR p=%.3f',c{3:4}); rv = sprintf('p=%.3f FDR p=%.3f',r.p,r.p_fdr);
    chk = add(chk,['Figure 2: nominal only ' c{1} '-' c{2}],pv,rv,strcmp(pv,rv));
end
for c = {'VLP','VPL',0.20; 'AV','AM',0.09; 'VM','VLa',0.07; 'VPL','VPM',0.37}'
    r = pick(P,c{1},c{2}); pv = sprintf('FDR p=%.2f',c{3}); rv = sprintf('FDR p=%.2f',r.p_fdr);
    chk = add(chk,['Results: multivariate ' c{1} '-' c{2}],pv,rv,strcmp(pv,rv));
end

%% Per-feature pairwise contrasts of the non-distinct pairs
PW = rd('pairwise_comparisons.csv');
nsigf = @(a,b) sum(pick(PW,a,b).p_fdr_within_feature<0.05);
for c = {'VPL','VPM',7; 'VM','VLa',5; 'AV','AM',8; 'VLP','VPL',3}'
    k = nsigf(c{1},c{2});
    chk = add(chk,['Results: features differing ' c{1} '-' c{2}],c{3},k,k==c{3});
end
ns = P(P.p_fdr>=0.05,:); kmin = min(arrayfun(@(j) nsigf(ns.nucleusA(j),ns.nucleusB(j)),1:height(ns)));
chk = add(chk,'Results: every non-distinct pair differs in >= 2 features','>= 2',kmin,kmin>=2);
r = pick(PW,'VLP','VPL'); r = r(ismember(r.feature,["cell_density_per_mm2","nn_dist_mean_um"]),:);
rv = sprintf('p=%.3f/%.3f FDR p=%.3f/%.3f',r.p,r.p_fdr_within_feature);
chk = add(chk,'Results: VLP-VPL density / nn distance','p=0.045/0.049 FDR p=0.055/0.060',rv,strcmp(rv,'p=0.045/0.049 FDR p=0.055/0.060'));

%% Optional: full comparison with reference tables
if nargin > 1 && ~isempty(reference_dir) && isfolder(reference_dir)
    files = dir(fullfile(reference_dir,'*.csv'));
    for k = 1:numel(files)
        fn = files(k).name; if ~isfile(fullfile(results_dir,fn)); continue; end
        A = readtable(fullfile(results_dir,fn)); B = readtable(fullfile(reference_dir,fn));
        num = varfun(@isnumeric,A,'OutputFormat','uniform');
        same = isequal(size(A),size(B));
        if same
            a = A{:,num}; b = B{:,num};
            same = isequaln(A(:,~num),B(:,~num)) && all(abs(a-b) <= 1e-4*max(abs(b),1) | (isnan(a)&isnan(b)), 'all');
        end
        chk = add(chk,['Reference table: ' fn],'identical','',same);
    end
end

%% Report
ok = all([chk{:,4}]);
fprintf('\n%-62s %-34s %-34s %s\n','Check','Paper','Reproduced','');
for i = 1:size(chk,1)
    s = 'PASS'; if ~chk{i,4}; s = 'FAIL'; end
    fprintf('%-62s %-34s %-34s %s\n', chk{i,1}, chk{i,2}, chk{i,3}, s);
end
fprintf('\n%d of %d checks passed.\n', sum([chk{:,4}]), size(chk,1));
end

function r = pick(T, a, b)
% rows of a pair table for the nucleus pair a-b (either order)
r = T((T.nucleusA==a & T.nucleusB==b) | (T.nucleusA==b & T.nucleusB==a),:);
end
