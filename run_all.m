% RUN_ALL  Reproduce the statistics, Table 4 and Figure 2 of the paper.
%
% Run from any folder:   run('path/to/julich-brain-thalamus-morphometry/run_all.m')
% Output:                output/results  (result tables, Table 4)
%                        output/figures  (Figure 2 and additional plots)
% Finally, all numbers reported in the paper are checked (PASS/FAIL list) and the
% result tables are compared with the reference tables in results/.
%
% Runtime on a desktop PC: about 7 min. For a quick functional test set nperm = 99
% (the permutation-based p-values then differ from the paper).

nperm = 4999;

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'matlab'), fullfile(root,'tests'));
out = fullfile(root,'output');
t0 = tic;
thalamus_morphometry_analysis(fullfile(root,'data','thalamus_morphometric_features.csv'), ...
                              fullfile(out,'results'), nperm);
make_figures_and_tables(fullfile(out,'results'), fullfile(out,'figures'));
verify_results(fullfile(out,'results'), fullfile(root,'results'));
fprintf('Total runtime: %.1f min\n', toc(t0)/60);
