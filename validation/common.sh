# Functions shared by the validation scripts (use: source ../common.sh)

export LC_ALL=C

VALIDATION_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# Executable: SIMMSUS_EXE in the environment, or the one in src/
SIMMSUS_EXE="${SIMMSUS_EXE:-${VALIDATION_DIR}/../src/simmsus.ex}"
# SERIAL, OPENMP or OPENACC (the executable must have been compiled for it)
MODE="${MODE:-OPENMP}"
# Number of simulations that run at the same time
JOBS="${JOBS:-1}"
started=()

die () { echo "ERROR: $*" >&2; exit 1; }

# set_parameter <simconfig.dat> <name of the entry> <value>
# Changes the value of one entry, e.g.  set_parameter simconfig.dat "LAMBDA" 2
# Real and integer entries are written in the format expected by SIMMSUS.
set_parameter () {
  local file="$1" name="$2" value="$3"
  awk -v name="$name" -v value="$value" '
    {
      p = index($0, ": ")
      key = substr($0, 2, p - 2); sub(/[ .]*$/, "", key)
      if (p > 0 && key == name) {
        old = substr($0, p + 2); gsub(/[ \r]/, "", old)
        if      (old ~ /^[+-]?[0-9.]+[eE]/) new = sprintf("%.4E", value)
        else if (old ~ /^[0-9]+$/)          new = sprintf("%05d", value)
        else                                new = value
        print substr($0, 1, p + 1) new; found++; next
      }
      print
    }
    END { exit (found == 1 ? 0 : 1) }' "$file" > "$file.tmp" \
    || { rm -f "$file.tmp"; die "entry \"$name\" not found in $file"; }
  mv "$file.tmp" "$file"
}

# run_case <folder>: starts SIMMSUS in a folder that has a simconfig.dat, as soon
# as fewer than JOBS simulations are running. A case that has already finished
# is not repeated. Call wait_cases after the last one.
run_case () {
  local dir="$1"
  [[ -x "$SIMMSUS_EXE" ]] || die "executable not found: $SIMMSUS_EXE (compile SIMMSUS or set SIMMSUS_EXE)"
  if [[ -f "$dir/finished" ]]; then
    echo "  $dir: already done"
    return
  fi
  while (( $(jobs -rp | wc -l) >= JOBS )); do wait -n || true; done
  started+=("$dir")
  echo "  $dir: started at $(date +%H:%M:%S)"
  local exe; exe="$(cd "$(dirname "$SIMMSUS_EXE")" && pwd)/$(basename "$SIMMSUS_EXE")"
  { (cd "$dir" && "$exe" > simmsus.log 2>&1) || die "SIMMSUS failed, see $dir/simmsus.log"
    touch "$dir/finished"; } &
}

wait_cases () {
  wait
  local dir
  for dir in "${started[@]}"; do
    [[ -f "$dir/finished" ]] || die "some simulations failed, see the messages above"
  done
}

# Mean and standard error of column 1 of the standard input
mean_and_error () {
  awk '{ s += $1; q += $1*$1; n++ }
       END { if (n == 0) exit 1
             m = s/n; v = (n > 1 ? (q - n*m*m)/(n - 1) : 0); if (v < 0) v = 0
             printf "%.6f %.6f\n", m, sqrt(v/n) }'
}
