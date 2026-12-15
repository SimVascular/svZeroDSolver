#!/usr/bin/env bash
set -euo pipefail
run_dir="${1:?Supply a prepared run directory}"
: "${SVMP_BIN:?Set SVMP_BIN to your compatible svMultiPhysics executable}"
solver_path="$(command -v "$SVMP_BIN")"
solver_path="$(cd "$(dirname "$solver_path")" && pwd)/$(basename "$solver_path")"
mpi_launcher="${MPIEXEC:-mpiexec}"
mpi_ranks="${MPI_RANKS:-24}"
[[ "$mpi_ranks" =~ ^[1-9][0-9]*$ ]] || { echo 'MPI_RANKS must be positive' >&2; exit 2; }
cd "$run_dir"
test -s solver.xml
test -s preparation.json
test ! -e solver.stdout || { echo 'Refusing to overwrite an existing run' >&2; exit 2; }
backend="$(python3 -c 'import json; print(json.load(open("preparation.json"))["backend"])')"
if [[ "$backend" == genbc ]]; then
  test -x genbc/genBC.exe || { echo 'Prepare with --genbc-exe before running' >&2; exit 2; }
else
  library="$(sed -n '2p' svZeroD_interface.dat)"
  test -f "$library"
  export LD_LIBRARY_PATH="$(dirname "$library"):${LD_LIBRARY_PATH:-}"
  export DYLD_LIBRARY_PATH="$(dirname "$library"):${DYLD_LIBRARY_PATH:-}"
fi
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
"$mpi_launcher" -n "$mpi_ranks" "$solver_path" solver.xml > solver.stdout 2> solver.stderr
touch COMPLETED
