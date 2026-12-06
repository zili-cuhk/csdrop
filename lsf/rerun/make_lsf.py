"""Write lsf/rerun/<name>.lsf for every array of lsf/rerun/arrays.txt.
Usage (from the repository root): python3 lsf/rerun/make_lsf.py
"""
import csv, os, sys

root = sys.argv[1] if len(sys.argv) > 1 else '.'
rows = list(csv.DictReader(open(os.path.join(root, 'lsf/rerun/arrays.txt')), delimiter='|'))

HEAD = """#!/bin/bash
# {note}
# Part of the full rerun: submitted by "bash lsf/rerun.sh submit {group}", which creates
# logs/{name}/ and sets the dependencies. Task = LSF index + {offset}.
#BSUB -J {name}[1-{tasks}]
#BSUB -q {queue}
#BSUB -W {wall}
#BSUB -n 1
#BSUB -M {mem}
#BSUB -R "rusage[mem={mem}]"
#BSUB -o logs/{name}/%J.%I.out
#BSUB -e logs/{name}/%J.%I.err
TASK=$((LSB_JOBINDEX + {offset}))
"""

MATLAB = """module load matlab/R2025b
MARK=logs/{name}/done.$TASK
rm -f "$MARK"
matlab -nodisplay -nosplash -singleCompThread -batch "addpath(genpath('matlab')); {call}; fclose(fopen('$MARK','w'));" &
PID=$!
while kill -0 $PID 2>/dev/null; do
  if [ -f "$MARK" ]; then sleep 30; kill -9 $PID 2>/dev/null; break; fi
  sleep 20
done
if [ -f "$MARK" ]; then rm -f "$MARK"; echo "task $TASK finished"; else echo "task $TASK failed"; exit 1; fi
"""

def args(*parts):
    return ', '.join(p for p in parts if p)

def cellstr(lst):
    return '{' + ','.join("'%s'" % x for x in lst.split(',')) + '}'

for r in rows:
    k, extra = r['kind'], r['extra']
    body = HEAD.format(**r)
    if k == 'gen':
        body += '. lsf/rerun/r_env.sh %s || exit 1\nRscript R/generate.R --task "$TASK" %s\n' % (r['rversion'], extra)
    elif k == 'comp':
        body += '. lsf/rerun/r_env.sh %s || exit 1\nRscript R/run_comparators.R --task "$TASK" %s --methods %s\n' % (r['rversion'], extra, r['fits'])
    elif k == 'calcheck':
        body += '. lsf/rerun/r_env.sh %s || exit 1\nRscript R/rerun_calcheck.R\n' % r['rversion']
    else:
        if k == 'prop':
            fits = '' if r['fits'] == 'all' else "'fits', " + cellstr(r['fits'])
            call = 'run_prop_fits($TASK, @fit_prop_adapter, %s)' % args(extra, fits, "'chunk', %s" % r['chunk'])
        elif k == 'liu':
            call = 'run_liu_fits($TASK, %s)' % args(extra, "'chunk', %s" % r['chunk'])
        elif k == 'path':
            call = 'run_path_fits($TASK, %s)' % args(extra, "'chunk', %s" % r['chunk'])
        elif k == 'pathB':
            call = "run_pathB_fits($TASK, 'chunk', %s)" % r['chunk']
        elif k == 'expD':
            call = 'run_expD_fits(%s)' % args('$TASK', extra)
        elif k == 'expF':
            call = 'run_expF_fits(%s)' % args('$TASK', extra)
        else:
            raise SystemExit('unknown kind ' + k)
        body += MATLAB.format(name=r['name'], call=call)
    with open(os.path.join(root, 'lsf/rerun', r['name'] + '.lsf'), 'w') as f:
        f.write(body)
print(len(rows), 'scripts written')
