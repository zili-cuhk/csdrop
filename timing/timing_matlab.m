% TIMING_MATLAB  MATLAB part of the computing-time study, run by timing/run_timing.sh in timing/work/.
% It calls the same entry points with the same options as the cluster jobs
% (lsf/rerun/propAB.lsf, liu.lsf, and path1.lsf), restricted to the two
% scenarios of work/scenarios.csv: task 1 is A15 (p = 10) and task 2 is A21 (p = 40).
addpath(genpath('matlab'));
reps = str2double(getenv('REPS'));
if isnan(reps), reps = 5; end
doGrid = ~strcmp(getenv('GRID'), '0');
gP = [0 0.025 0.05 0.075 0.10 0.125 0.25 0.5];
gE = [0 0.25 0.5 1];
fid = fopen('matlab_version.txt', 'w');
fprintf(fid, 'MATLAB %s, computational threads %d\n', version, maxNumCompThreads);
fclose(fid);
fprintf('MATLAB %s, computational threads %d\n', version, maxNumCompThreads);
for task = 1:2
    t0 = tic;
    run_prop_fits(task, @fit_prop_adapter, 'exp', 'A', ...
        'fits', {'PROP_T05', 'PROP_T00', 'LIU2026'}, ...
        'gammaE', gE, 'gPgrid', gP, 'chunk', reps);
    fprintf('task %d: CopCR, CR-GSELO, and MPL finished in %.0f s\n', task, toc(t0));
    t0 = tic;
    run_liu_fits(task, 'exps', {'A'}, 'fits', {'FULL', 'ORACLE'}, ...
        'crit', 'EBIC1.00', 'chunk', reps);
    fprintf('task %d: Full and Oracle finished in %.0f s\n', task, toc(t0));
    if doGrid
        t0 = tic;
        run_path_fits(task, 'exp', 'A', 'gE', gE, 'gPgrid', gP, 'chunk', reps);
        fprintf('task %d: association grid finished in %.0f s\n', task, toc(t0));
    end
end
