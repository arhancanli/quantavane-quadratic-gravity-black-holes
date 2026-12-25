#!/bin/bash
# usage: ./ci.sh small NAME | limit NAME | verdict RESULTS... (needs the files of all jobs in the folder all)
# Every job prints exactly one line that begins with RESULT and ends with exit code 1 if anything is open. A green mark alone proves nothing.
cd "$(dirname "$0")" || exit 1
mkdir -p out; open="";
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
show() { sed -e 's/^RESULT/ended:/' "$1" | cut -c1-330 | tail -n "${LINES_SHOWN:-45}"; }
judge() { local title=$1 file=$2 code=$3 sec=$4; echo "    exit code $code, $sec s"; if [ "$code" -ne 0 ] || [ "$(grep -c '^RESULT' "$file")" -ne 1 ]; then open="$open; $title (exit code $code)"; fi; }
run() { # title, seconds, file for the output, command
  local title=$1 sec=$2 file=$3 t0=$SECONDS code; shift 3; echo "### $title"
  if [ -n "$DEADLINE" ] && [ $((DEADLINE - SECONDS)) -lt "$sec" ]; then sec=$((DEADLINE - SECONDS)); [ "$sec" -lt 1 ] && sec=1; fi
  timeout "$sec" "$@" > "$file" 2>&1; code=$?; show "$file"; judge "$title" "$file" "$code" $((SECONDS - t0)); }
mustnot() { # title, command: has to end with exit code 1 and a RESULT line with FAILED
  local title=$1 code; shift; echo "### control: $title"; timeout 7200 "$@" > out/control.txt 2>&1; code=$?
  if [ "$code" -eq 1 ] && grep -q '^RESULT.*FAILED' out/control.txt; then echo "    rejected, as it must be"; else echo "    NOT REJECTED (exit code $code)"; tail -n 2 out/control.txt | cut -c1-200; open="$open; control $title"; fi; }
finish() { if [ -z "$open" ]; then echo "RESULT $1 PASSED"; exit 0; fi; echo "RESULT $1 OPEN: ${open#; }"; exit 1; }
cxx() { c++ "$3" -ffp-contract=off -std=c++17 -o "out/$1" "$1.cpp" 2> out/compile.txt || { tail -n 20 out/compile.txt; open="$open; compilation of $1.cpp"; finish "$2"; }; }
poly() { run "polynomials" 60 out/poly.txt bash -c 'python3 mkpoly.py && echo RESULT written'; }
case "$1" in
  small) # entry.py, order_wide.py, rise.cpp; the files small_*.txt are read by the last job
    case "$2" in
      entry) run "entry" 3600 out/small_entry.txt python3 entry.py ;;
      order) run "order" 7200 out/small_order.txt python3 order_wide.py ;;
      rise*) poly; cxx rise "small $2" -O2
        if [ "$2" = rise ]; then run "controls" 600 out/small_control.txt out/rise control; run "start at q = 1" 7200 out/small_q1.txt out/rise q1; run "start at R = 0.16" 7200 out/small_r16.txt out/rise r16
        else run "start at the horizon" 16000 "out/small_horizon_${2#rise}.txt" out/rise horizon "${2#rise}" 4; fi ;;
      *) open="$open; unknown name" ;;
    esac
    finish "small $2" ;;
  limit) # early.py, identities, constants, throat.py, tube_order.py, outer2.cpp, zone3.cpp; the files limit_*.txt and zone_*.txt are read by the last job
    case "$2" in
      exit) run "exit near the horizon" 600 out/limit_exit.txt python3 early.py; run "identities, one solution" 600 out/limit_id1.txt python3 check_id.py; run "identities, two solutions" 600 out/limit_id2.txt python3 identities2.py
        mustnot "wrong identity" python3 identities2.py control; run "constants" 60 out/limit_constants.txt python3 constants.py ;;
      tube) run "tube and cone" 7200 out/limit_tube.txt python3 throat.py 1e-4 2e-4 0.018 0.03 20 16
        mustnot "tube too narrow" python3 throat.py 2e-5 4e-5 0.018 0.03 10 8; mustnot "cone too narrow" python3 throat.py 1e-4 2e-4 0.002 0.003 10 8
        if [ -z "$open" ]; then echo "RESULT controls rejected" > out/limit_tcontrol.txt; fi ;;
      torder) run "order in the tube" 14000 out/limit_torder.txt python3 tube_order.py 16 48 ;;
      up) poly; cxx outer2 "limit $2" -O2; run "start at q = 1 in the tube" 14000 out/limit_up.txt out/outer2 up ;;
      zone) poly; cxx zone3 "limit $2" -O2; n=0      # 116 cells in 19 parts, under a second to some seconds each
        for k in "low 8" "mid 4" "high 7"; do set -- limit zone $k; for ((p = 0; p < $4; p++)); do out/zone3 "$3" "$p" "$4" > "out/zone_$3_$p.txt" 2>&1 || open="$open; $3, part $p of $4"; n=$((n + 1)); done; done; echo "### start at R = 0.16: $n parts"
        run "controls: a box that has to be closed, and three that must stay open" 600 out/z1.log out/zone3 control; run "one solution" 600 out/z2.log out/zone3 point 0.6455
        run "the same solution with an own integration" 600 out/z3.log python3 point.py out/z2.log 0.6455; run "the same with a changed equation, must be rejected" 600 out/z4.log python3 point.py out/z2.log 0.6455 control
        grep -h '^RESULT' out/z1.log out/z2.log out/z3.log out/z4.log > out/test.txt
        run "controls of the comparison" 60 out/z5.log python3 complete_zone.py control; run "comparison of the 116 cells" 60 out/limit_zone.txt python3 complete_zone.py out ;;
      *) open="$open; unknown name" ;;
    esac
    finish "limit $2" ;;
  verdict)
    shift; for r in "$@"; do echo "job result: $r"; [ "$r" = success ] || open="$open; $r"; done; [ $# -eq 2 ] || open="$open; number of results"
    run "controls of the comparison" 60 out/complete0.txt python3 complete_small.py control; run "comparison" 60 out/complete.txt python3 complete_small.py all
    finish "small radii" ;;
  *) echo "RESULT unknown job"; exit 1 ;;
esac
