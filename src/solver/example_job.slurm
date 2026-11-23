#!/bin/bash -l
#SBATCH --job-name=paired_scalars
#SBATCH --account=YOUR_ACCOUNT            # EDIT
#SBATCH --partition=YOUR_GPU_PARTITION    # EDIT
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=11:55:00
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.out
#
# One job of a resumable run of src/solver/run_paired_scalars.py.
#
# The driver saves its complete state at every block of samples and shortly before the time limit, so submitting
# this script again continues the run; a finished run exits at once. A run longer than one job is a chain:
#     first=$(sbatch --parsable example_job.slurm)
#     sbatch --dependency=afterany:$first example_job.slurm
# Edit the lines marked EDIT. As written, the job makes one new velocity realization carrying the nine pairs at
# kh = 2 (Re_tau = 180, grid 192 x 216 x 160, 60 + 40 + 80 h/u_tau). In the study such a run used about 27 GiB of
# GPU memory in single precision (34 GiB with --precision double) and about 12 hours.

REPO=$SLURM_SUBMIT_DIR                    # EDIT: path of this repository
OUT=$REPO/runs                            # EDIT: where the runs are written
TAG=realization_1                         # EDIT: name of the run
CASE="--experiment pairs --seed 1"        # EDIT: what to simulate (see the examples below)
LIMIT=41400                               # seconds given to the driver: the time limit above minus a margin

module load PyTorch                       # EDIT: a Python with PyTorch (CUDA build), NumPy and SciPy
export OMP_NUM_THREADS=2

DRIVER=$REPO/src/solver/run_paired_scalars.py
RESULT=$OUT/$TAG/result.json
echo "JOB_START $(date -Is) job=$SLURM_JOB_ID"
nvidia-smi --query-gpu=name,memory.total --format=csv || true

if [ -f "$RESULT" ] && python3 -c "import json,sys; sys.exit(0 if json.load(open('$RESULT'))['run_complete'] else 1)"; then
  echo ALREADY_COMPLETE; exit 0
fi
if [ -f "$RESULT" ] && python3 -c "import json,sys; sys.exit(0 if 'fault' in json.load(open('$RESULT')) else 1)"; then
  echo "PREVIOUS_FAULT: read $RESULT before submitting again"; exit 7
fi
# On a fresh start only: a short run of the same configuration, to see the memory and the time per step.
if [ ! -f "$OUT/$TAG/state.ckpt" ] && [ ! -f "$RESULT" ]; then
  python3 $DRIVER --mode short --tag ${TAG}_short --output-dir $OUT --seconds 3000 $CASE || { echo SHORT_RUN_FAILED; exit 4; }
fi
python3 $DRIVER --mode production --tag $TAG --output-dir $OUT --seconds $LIMIT --save-margin 900 $CASE
echo "DRIVER_EXIT $?  $(date -Is)"

# Other cases (replace CASE and TAG). CKPT is the fields.ckpt of a finished run and SHA its SHA-256.
#
#   the heated wall at twelve wavenumbers, continuing the velocity field of a finished run (40 + 80 h/u_tau):
#     CASE="--experiment wall_wavenumbers --seed 1 --restart-from $CKPT --restart-sha $SHA"
#
#   the wavenumber sweep, likewise:
#     CASE="--experiment wavenumber_sweep --seed 6 --restart-from $CKPT --restart-sha $SHA"
#
#   the nine pairs restarted on a finer grid with their scalar fields (10 + 30 h/u_tau), a grid check; this grid
#   needed about 57 GiB of GPU memory:
#     CASE="--experiment pairs --seed 1 --nx 256 --ny 288 --nz 192 --restart-from $CKPT --restart-sha $SHA \
#           --transfer-scalars --scalar-time 10 --average-time 30"
#
#   the same restart on the default grid (leave out --nx --ny --nz) with half the time step, or in double
#   precision: add  --dt 0.0005  or  --precision double
