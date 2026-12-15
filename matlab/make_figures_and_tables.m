function make_figures_and_tables(results_dir, fig_dir)
% MAKE_FIGURES_AND_TABLES  Plots and tables of the paper from the result tables.
%
%   make_figures_and_tables(results_dir, fig_dir)
%
% Writes to results_dir
%   table4_omnibus.csv                  Table 4 (omnibus LMM per feature)
% Writes to fig_dir
%   figure2_pairwise_multivariate.png   Figure 2 (pairwise multivariate tests, 406 pairs)
%   pairwise_feature_counts.png         number of features differing per nucleus pair
%   pairwise_per_feature/<feature>.png  -log10(FDR p) of the pairwise contrasts, per feature
% Only the plots are generated; final layout and typesetting are left to the user.

if ~exist(fig_dir,'dir'); mkdir(fig_dir); end
pf_dir = fullfile(fig_dir,'pairwise_per_feature'); if ~exist(pf_dir,'dir'); mkdir(pf_dir); end

anat = ["AD","AM","AV","LD","MD","MV","LP","PuA","PuI","PuL","PuM", ...
        "VA","VAmc","VIM","VLP","VLa","VM","VPL","VPM","VPMpc","VPi", ...
        "CeM","CL","CM","ILvp","Pf","sPf","Rt","ZI"];
groups = {'Anterior',4; 'Medial',2; 'Posterior',5; 'Lateral',10; 'Intralaminar',5; '',1; 'Prethalamus',2};
n = numel(anat);

%% Figure 2: pairwise multivariate PERMANOVA
P = readtable(fullfile(results_dir,'pairwise_multivariate.csv'),'TextType','string');
code = 2*(P.p_fdr<0.05) + (P.p_fdr>=0.05 & P.p<0.05);   % 2 different, 1 nominal only, 0 not different
cmap = [0.933 0.400 0.467; 0.800 0.733 0.267; 0.267 0.467 0.667];
f = pair_matrix_plot(to_matrix(P,code,anat), anat, groups, cmap, [-0.5 2.5]);
h = gobjects(3,1); for k = 1:3; h(k) = patch(NaN,NaN,cmap(4-k,:),'EdgeColor','none'); end
legend(h,{'different (FDR p < 0.05)','nominal only (p < 0.05)','not different'},'Location','eastoutside','Box','off');
exportgraphics(f, fullfile(fig_dir,'figure2_pairwise_multivariate.png'),'Resolution',300); close(f);
fprintf('Figure 2: %d of %d pairs different (FDR p < 0.05).\n', sum(code==2), height(P));

%% Table 4: omnibus LMM statistics per feature
O = readtable(fullfile(results_dir,'omnibus_results.csv'),'TextType','string');
O = sortrows(O,'F','descend');
mu = char(956);   % Greek mu, as in the paper
T4 = table(replace(O.feature,"_um","_"+mu+"m"), O.group, O.transform, ...
           round(O.F,1), round(O.partial_eta2,3), round(O.resid_shapiro_W,3), O.df1, round(O.df2_satt), O.p_omnibus_fdr, ...
           'VariableNames',{'Feature','Group','Transform','F','partial_eta2','resid_W','df1','df2','p_FDR'});
writetable(T4, fullfile(results_dir,'table4_omnibus.csv'),'Encoding','UTF-8');

%% Pairwise contrasts per feature
PW = readtable(fullfile(results_dir,'pairwise_comparisons.csv'),'TextType','string');
feats = O.feature;
for i = 1:numel(feats)
    Pi = PW(PW.feature==feats(i),:);
    f = pair_matrix_plot(to_matrix(Pi,-log10(max(Pi.p_fdr_within_feature,1e-300)),anat), anat, groups, parula(256), []);
    cb = colorbar; cb.Label.String = '-log_{10}(FDR p)';
    t = title(feats(i),'Interpreter','none'); t.Units = 'normalized'; t.Position(2) = 1.06;
    exportgraphics(f, fullfile(pf_dir, feats(i)+".png"),'Resolution',200); close(f);
end

%% Number of significantly differing features per pair (FDR within feature)
G = groupsummary(table(PW.nucleusA,PW.nucleusB,PW.p_fdr_within_feature<0.05,'VariableNames',{'nucleusA','nucleusB','sig'}), ...
                 {'nucleusA','nucleusB'},'sum','sig');
f = pair_matrix_plot(to_matrix(G,G.sum_sig,anat), anat, groups, parula(15), [-0.5 14.5]);
cb = colorbar; cb.Label.String = 'features differing (FDR p < 0.05)'; cb.Ticks = 0:2:14;
exportgraphics(f, fullfile(fig_dir,'pairwise_feature_counts.png'),'Resolution',300); close(f);
fprintf('Figures and tables written to %s\n', fig_dir);
end

%% ---------------------------------------------------------------------------
function M = to_matrix(P, v, anat)
% symmetric nucleus x nucleus matrix from a pair table
n = numel(anat); M = nan(n);
[~,ia] = ismember(P.nucleusA,anat); [~,ib] = ismember(P.nucleusB,anat);
M(sub2ind([n n],ia,ib)) = v; M(sub2ind([n n],ib,ia)) = v;
end

function f = pair_matrix_plot(M, anat, groups, cmap, cl)
% nucleus x nucleus matrix in anatomical order with group separators and labels
n = numel(anat);
f = figure('Visible','off','Color','w','Position',[100 100 900 820]);
imagesc(M,'AlphaData',~isnan(M)); axis image; colormap(gca,cmap); if ~isempty(cl); clim(cl); end
set(gca,'PositionConstraint','innerposition','Position',[0.08 0.07 0.70 0.80]);   % room for group labels
set(gca,'XTick',1:n,'XTickLabel',anat,'XTickLabelRotation',90,'YTick',1:n,'YTickLabel',anat, ...
        'TickLength',[0 0],'FontSize',8,'TickLabelInterpreter','none');
hold on; x0 = 0.5;
for g = 1:size(groups,1)
    w = groups{g,2};
    if g < size(groups,1); xline(x0+w,'w','LineWidth',1.5); yline(x0+w,'w','LineWidth',1.5); end
    if ~isempty(groups{g,1})
        line([x0+0.2 x0+w-0.2],[-0.2 -0.2],'Color','k','LineWidth',1.2,'Clipping','off');
        text(x0+w/2,-0.6,groups{g,1},'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',9);
    end
    x0 = x0+w;
end
end
