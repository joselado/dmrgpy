Phase 5 of docs/adaptive_broadening_plan.md on Triton: the production sizes
(impurity_didv at keep 2000 and 4000, stm_spectrum at keep 400 and 2000 at
its own defaults and at keep 2000 at Lambda 2, nz 8; the references at
nz 32 and 64). Each line of groups.txt is one array task, grouped to about
2 hours by the walls of the small runs on D22 (keep 1000 and 400) scaled
as keep^2, and each case of a line runs in its own process, so a task that
runs out of time can be submitted again and skips what is done.

Set CLUSTER to the login of the cluster (user@host) and RUN_ROOT to the
run folder on its scratch disk; both stay out of git. Stage the tree
(from this checkout, at the commit named in the report):

  ssh $CLUSTER "mkdir -p $RUN_ROOT/tree $RUN_ROOT/logs"
  git archive COMMIT | ssh $CLUSTER "tar -x -C $RUN_ROOT/tree"

Then log in (ssh $CLUSTER) and check the imports on
the login node, with no calculation (a few seconds), price the queue and
submit, from the run folder (logs/ is relative to it):

  module load scicomp-python-env
  cd $RUN_ROOT
  (cd tree && PYTHONPATH=src python3 -W ignore docs/adaptive_broadening/phase5.py list --full | wc -l)   # prints 122
  sbatch --test-only tree/docs/adaptive_broadening/triton/phase5.sbatch
  sbatch tree/docs/adaptive_broadening/triton/phase5.sbatch

When the job has ended, bring the results home (one npz per case, about
10 MB in all) and read them:

  rsync -a $CLUSTER:$RUN_ROOT/out/ OUT/
  PYTHONPATH=src python3 docs/adaptive_broadening/phase5.py table --out OUT
