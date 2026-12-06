function run_tuning_pilot(task, varargin)
%RUN_TUNING_PILOT Pilot study of the tuning of Algorithm 1 on replications that the
%formal simulation does not use (replications 1001-1100 by default, so other seeds).
%For each replication it fits copCR (true copula and tau) and CR-GSELO (tau = 0) with the
%sparsity grid extended to gamma_P = 0.5, once with 2 and once with 4 starts per
%penalized fit, and writes every retained candidate (gamma_P, theta) with its supports,
%size and refit log-likelihood to results/pilot/pilot_<sid>_<first rep>.csv. The
%default algorithm is the subset gamma_P <= 0.125 with 2 starts, so tuning rules can be
%compared offline on the same fits (R/pilot_eval.R). Needs the candidate supports
%res.candS of csm_select (lsf/pilot.lsf adds them to the scratch copy).
%   run_tuning_pilot(task)   task = (cell - 1) * 10 + chunk, chunks of 10 replications
ip = inputParser;
addParameter(ip, 'root', '.');
addParameter(ip, 'sids', {'A15', 'A18', 'A20', 'A21', 'A23', 'A24'});
addParameter(ip, 'reps', 1001:1100);
addParameter(ip, 'chunk', 10);
addParameter(ip, 'nstarts', [2 4]);
addParameter(ip, 'gPgrid', [0 0.025 0.05 0.075 0.10 0.125 0.25 0.5]);
parse(ip, varargin{:});
root = ip.Results.root;
sids = string(ip.Results.sids);
reps = ip.Results.reps;
chunk = ip.Results.chunk;
nch = ceil(numel(reps) / chunk);
s = ceil(task / nch);
if s > numel(sids), error('task %d exceeds %d', task, numel(sids) * nch); end
k = task - (s - 1) * nch;
myreps = reps((k - 1) * chunk + 1 : min(k * chunk, numel(reps)));
sid = sids(s);

o = detectImportOptions(fullfile(root, 'scenarios.csv'), 'Delimiter', ',');
o = setvartype(o, 'string');
S = readtable(fullfile(root, 'scenarios.csv'), o);
sc = S(S.sid == sid, :);
fits = {'cop', char(sc.family), str2double(sc.tau); 'ind', 'frank', 0};

outdir = fullfile(root, 'results', 'pilot');
if ~exist(outdir, 'dir'), mkdir(outdir); end
rows = {};
for r = myreps
    dat = sim_read_dataset(root, sid, r);
    cuts = sim_cuts("auto", sc.baseline, dat.Y, dat.status);
    M = numel(cuts) - 1;
    n = numel(dat.Y);
    p = size(dat.Z, 2);
    for f = 1:size(fits, 1)
        for ns = ip.Results.nstarts
            opt = csm_options('eta', 0.05, 'gE', [0 0.25 0.5 1], 'n_starts', ns);
            opt.gP_grid = ip.Results.gPgrid;
            t0 = tic;
            try
                res = csm_select(dat.Y, dat.status, dat.Z, cuts, 2, fits{f, 2}, fits{f, 3}, opt);
                st = string(res.status);
            catch ME
                st = "error: " + string(regexprep(ME.message, '[,"\r\n]', ' '));
            end
            secs = toc(t0);
            if st ~= "ok"
                rows(end + 1, :) = {sid, r, fits{f, 1}, ns, NaN, NaN, "", NaN, NaN, NaN, ...
                    n, M, p, "", "", "", st, secs}; %#ok<AGROW>
                continue
            end
            C = res.cand;
            for j = 1:height(C)
                Sj = res.candS{j};
                rows(end + 1, :) = {sid, r, fits{f, 1}, ns, C.gP(j), C.theta(j), string(C.src{j}), ...
                    C.Qpen(j), C.qR(j), C.ell(j), n, M, p, ...
                    idx(Sj(1, :)), idx(Sj(2, :)), idx(Sj(3, :)), st, secs}; %#ok<AGROW>
            end
        end
    end
end
T = cell2table(rows, 'VariableNames', {'sid', 'rep', 'fit', 'nstarts', 'gP', 'theta', 'src', ...
    'Qpen', 'qR', 'ell', 'n', 'M', 'p', 's1', 's2', 's3', 'status', 'seconds'});
writetable(T, fullfile(outdir, sprintf('pilot_%s_%04d.csv', sid, myreps(1))));
fprintf('%s reps %d-%d done\n', sid, myreps(1), myreps(end));
end

function s = idx(v)
i = find(v);
if isempty(i), s = ""; else, s = strjoin(string(i), ";"); end
end
