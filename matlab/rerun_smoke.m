function rerun_smoke(group)
%RERUN_SMOKE One replication of every MATLAB simulation driver of the full rerun.
%Run by lsf/rerun/smoke.lsf from a scratch copy of the
%repository, so the outputs go to results/ of that copy. Each step is timed and
%reported as SMOKE PASS or SMOKE FAIL, and a failure does not stop the later steps.
%
%   rerun_smoke('core')   csm_selftest and replication 1 of A15, B03, S07, P01
%                         and V01 with every fit, the Wald refits, and
%                         Experiments C to H (about 20 minutes)
%
%   With chunk 1, task (k - 1) * 500 + r is replication r of the k-th selected cell.
if nargin < 1, group = 'core'; end
gP = [0 0.025 0.05 0.075 0.10 0.125 0.25 0.5];
switch group
    case 'core'
        steps = {
            'csm_selftest',          @() assert(csm_selftest(), 'csm_selftest reported a failure')
            'prop A15, all fits',    @() run_prop_fits(7001, @fit_prop_adapter, 'chunk', 1)
            'prop B03',              @() run_prop_fits(13001, @fit_prop_adapter, 'chunk', 1)
            'prop S07',              @() run_prop_fits(19001, @fit_prop_adapter, 'chunk', 1)
            'prop P01',              @() run_prop_fits(1, @fit_prop_adapter, 'exp', 'P', 'chunk', 1)
            'prop_gamma P01',        @() run_prop_fits(1, @fit_prop_adapter, 'exp', 'P', ...
                                         'gammaE', [0 0.25 0.5 1], 'gammaCC', true, 'gPgrid', gP, ...
                                         'outdir', 'prop_gamma', 'chunk', 1)
            'prop V01',              @() run_prop_fits(1, @fit_prop_adapter, 'exp', 'V', 'chunk', 1)
            'liu A15',               @() run_liu_fits(7001, 'exps', {'A', 'S'}, 'chunk', 1)
            'liu P01',               @() run_liu_fits(1, 'exps', {'P'}, 'fits', {'PROP', 'WI', 'ORACLE'}, 'chunk', 1)
            'path A15 (Exp C)',      @() run_path_fits(7001, 'exp', 'A', 'chunk', 1)
            'pathB B03 (Exp D)',     @() run_pathB_fits(1001, 'chunk', 1)
            'expD n = 600 (Exp E)',  @() run_expD_fits(1, 'reps', 1)
            'expF A15, B = 12',      @() run_expF_fits(201, 'B', 12)
            'expG A15, B = 12',      @() run_expF_fits(1, 'tag', 'expG', 'tauGrid', [0.4 0.45 0.5], 'taus', 0.5, 'B', 12)
            'expH A15',              @() run_expF_fits(201, 'tag', 'expH', 'B', 0, 'tauGrid', 0:0.025:0.5)
            };
    otherwise
        error('group must be ''core''');
end
nfail = 0;
for k = 1:size(steps, 1)
    f = steps{k, 2};
    t0 = tic;
    try
        f();
        fprintf('SMOKE PASS  %-22s %8.1f s\n', steps{k, 1}, toc(t0));
    catch ME
        nfail = nfail + 1;
        fprintf('SMOKE FAIL  %-22s %8.1f s  %s\n', steps{k, 1}, toc(t0), ME.message);
    end
end
fprintf('SMOKE MATLAB  %d of %d steps failed\n', nfail, size(steps, 1));
end
