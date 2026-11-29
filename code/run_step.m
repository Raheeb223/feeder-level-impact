% RUN_STEP  One step of run_all (after the Simulink/PQ phase) in a fresh MATLAB session.
%   Called by code/run_steps.ps1, which passes the step in the environment variable JEV_STEP
%   and its number in JEV_ID; a marker file logs/steps_done/<id>.ok records success.
%   Used when a single run_all session crashes (MATLAB heap corruption, 0xc0000374, seen
%   on a 16 GB machine at varying places, mostly at parallel-pool shutdown).
root = fileparts(fileparts(mfilename('fullpath'))); cd(root);
addpath(fullfile(root, 'code'), fullfile(root, 'code', 'simulink'));
step = getenv('JEV_STEP'); id = getenv('JEV_ID');
if ~exist(fullfile(root, 'logs', 'steps_done'), 'dir'), mkdir(fullfile(root, 'logs', 'steps_done')); end
diary(fullfile(root, 'logs', 'run_steps.log')); diary on;
fprintf('\n=== step %s: %s (%s)\n', id, step, char(datetime('now')));
t0 = tic;
eval(step);
fid = fopen(fullfile(root, 'logs', 'steps_done', [id '.ok']), 'w'); fprintf(fid, '%.2f\n', toc(t0)/60); fclose(fid);
fprintf('=== step %s done in %.1f min\n', id, toc(t0)/60);
diary off;
% pool shutdown last: MATLAB has crashed there after the results were saved
p = gcp('nocreate'); if ~isempty(p), delete(p); end
