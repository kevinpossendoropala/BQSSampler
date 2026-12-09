#!/usr/bin/env bash
# Submit the physics checks to SLURM (written for Delta, works on any SLURM cluster).
#
#   tests/physics/delta_submit.sh --account ACCOUNT --bin BUILD_DIR --work DIR \
#       [--threads N] [--time HH:MM:SS] [--partition P] [--python PYTHON] \
#       [run_check.py arguments: check names, --all, --capped]
#
# BUILD_DIR is a -DBQSSAMPLER_TESTING=ON build. Its programs are copied into DIR first,
# so a rebuild does not change a waiting job. The report is DIR/report.md, the job log
# DIR/slurm-<id>.out. PYTHON needs numpy, scipy and PyYAML (default: python3 on the PATH).
set -euo pipefail

account="" bin="" work="" threads=4 time="01:00:00" partition="cpu" python=python3
args=()
while [ $# -gt 0 ]; do
  case "$1" in
    --account) account=$2; shift 2 ;;
    --bin) bin=$2; shift 2 ;;
    --work) work=$2; shift 2 ;;
    --threads) threads=$2; shift 2 ;;
    --time) time=$2; shift 2 ;;
    --partition) partition=$2; shift 2 ;;
    --python) python=$2; shift 2 ;;
    *) args+=("$1"); shift ;;
  esac
done
if [ -z "$account" ] || [ -z "$bin" ] || [ -z "$work" ]; then
  sed -n '2,10p' "$0"
  exit 2
fi

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
mkdir -p "$work/bin/tests"
cp "$bin/particlizer" "$work/bin/"
cp "$bin/tests/ana" "$bin/tests/build_df_coeff" "$work/bin/tests/"
work=$(cd "$work" && pwd)

sbatch --account="$account" --partition="$partition" --nodes=1 --ntasks=1 \
  --cpus-per-task="$threads" --mem=$((2 * threads))G --time="$time" \
  --job-name=bqs-physics --output="$work/slurm-%j.out" <<EOF
#!/bin/bash
ulimit -c 0
"$python" "$here/run_check.py" --bin "$work/bin" --work "$work" --threads $threads \
  --report "$work/report.md" ${args[*]}
EOF
