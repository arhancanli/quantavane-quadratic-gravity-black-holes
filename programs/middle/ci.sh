#!/bin/bash
# usage: ./ci.sh test | cell N | few RESULTS... | containment | first PART PARTS | second PART PARTS | verdict RESULTS... | join
# Every job prints exactly one line that begins with RESULT and ends with exit code 1 if anything is open. A green mark alone proves nothing.
cd "$(dirname "$0")" || exit 1
mkdir -p out; open=""; RANGE=11.1111111111:25      # rho = 1/(m r_h)^2 from below 1/0.09 to 1/0.04, that is 0.2 <= m r_h <= 0.3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BATCH=120
show() { sed -e 's/^RESULT/ended:/' "$1" | cut -c1-330 | tail -n "${LINES_SHOWN:-45}"; }
judge() { local title=$1 file=$2 code=$3 sec=$4; echo "    exit code $code, $sec s"; if [ "$code" -ne 0 ] || [ "$(grep -c '^RESULT' "$file")" -ne 1 ]; then open="$open; $title (exit code $code)"; fi; }
run() { # title, seconds, file for the output, command
  local title=$1 sec=$2 file=$3 t0=$SECONDS code; shift 3; echo "### $title"
  timeout "$sec" "$@" > "$file" 2>&1; code=$?; show "$file"; judge "$title" "$file" "$code" $((SECONDS - t0)); }
start() { local sec=$1 file=$2; shift 2; rm -f "$file.code"; ( t0=$SECONDS; timeout "$sec" "$@" > "$file" 2>&1; echo "$? $((SECONDS - t0))" > "$file.code" ) & }      # in the background
collect() { local title=$1 file=$2 code sec; read -r code sec < "$file.code"; echo "### $title"; show "$file"; judge "$title" "$file" "$code" "$sec"; }
finish() { if [ -z "$open" ]; then echo "RESULT $1 PASSED"; exit 0; fi; echo "RESULT $1 OPEN: ${open#; }"; exit 1; }
results() { local n=$1 r; shift; for r in "$@"; do echo "job result: $r"; [ "$r" = success ] || open="$open; $r"; done; [ $# -eq "$n" ] || open="$open; number of results"; }
case "$(uname -m)" in x86_64) ARCH="-march=x86-64-v3";; *) ARCH="";; esac                 # fused multiply-add as one instruction; without it the same result, only slower
compile() { c++ -O3 -ffp-contract=off $ARCH -std=c++17 "$@" 2> out/compile.txt || { tail -n 20 out/compile.txt; open="$open; compilation"; }; }
case "$1" in
  test) # the controls of both programs and of the comparison
    run "the programs of the two runs differ in one number only" 60 out/same.txt python3 same.py
    run "controls of the comparison, one run" 120 out/complete0.txt python3 complete.py control
    run "controls of the comparison, two runs" 120 out/join0.txt python3 complete_all.py control
    run "identities, exact" 300 out/identities.txt python3 identities.py
    compile -o out/first first.cpp; run "controls of the first program" 600 out/control1.txt out/first control
    compile -o out/arithmetic arithmetic.cpp; out/arithmetic > out/random.txt || open="$open; random elements"
    run "arithmetic of both programs against exact rational numbers" 300 out/arithmetic.txt python3 arithmetic.py out/random.txt
    run "controls of the second program" 900 out/control2.txt python3 second.py control
    echo "### control: with the old limit 12 a box of the cell 24.07 24.08 stays undecided"          # stopped at the first such box
    compile -DDEPTH=12 -o out/first12 first.cpp; timeout 600 out/first12 cell 24.07 24.08 2>&1 | grep -m 1 'UNDECIDED' > out/old.txt; cat out/old.txt
    grep -q 'UNDECIDED rho \[24.07000000,24.08000000\] v \[-1.89' out/old.txt && echo "    as it must be" || open="$open; the old limit did not reproduce the open box"
    finish test ;;
  cell) # one base cell [N/100, (N+1)/100] with both programs
    N=$2; [[ "$N" =~ ^[0-9]{4}$ ]] || { echo "RESULT cell OPEN: number"; exit 1; }
    a="${N:0:2}.${N:2:2}"; X=$((N + 1)); b="${X:0:2}.${X:2:2}"; compile -o out/first first.cpp
    run "first program, base cell $a $b" 900 "out/first_$N.txt" out/first cell "$a" "$b"
    grep '^CELL' "out/first_$N.txt" > out/pieces.txt
    run "second program, base cell $a $b" 1700 "out/second_$N.txt" python3 second.py cells out/pieces.txt "$a:$b"
    finish "base cell $a $b" ;;
  few) # the base cells of cells_few.txt; their files are in the folder few
    shift; results 2 "$@"; run "these base cells with both programs" 60 out/some.txt python3 complete_all.py some few cells_few.txt
    finish "controls and base cells $(tr '\n' ' ' < cells_few.txt | sed 's/ *$//')" ;;
  containment) # every step of the enclosures of some boxes against a reference solution of 60 digits; the strips are those of strips.txt
    compile -o first first.cpp
    run "enclosures of the first program" 1500 out/containment1.txt python3 containment.py first
    run "enclosures of the second program" 7200 out/containment2.txt python3 containment.py second
    finish containment ;;
  first)
    compile -o out/first first.cpp; LINES_SHOWN=70 run "first program, part $2 of $3" 16500 "out/cells_$2.txt" out/first all "$2" "$3"
    finish "first $2" ;;
  second)
    cat cells/cells_*.txt 2> /dev/null | grep '^CELL' > out/cells.txt; echo "cells found: $(wc -l < out/cells.txt)"
    for p in "$2" $(($2 + $3)) $(($2 + 2 * $3)); do start 16500 "out/second_$p.txt" python3 second.py cells out/cells.txt "$RANGE" "$p" $((3 * $3)); done; wait      # three parts at the same time
    for p in "$2" $(($2 + $3)) $(($2 + 2 * $3)); do collect "second program, part $p of $((3 * $3))" "out/second_$p.txt"; done
    finish "second $2" ;;
  verdict) # all 1389 base cells, from one run
    shift; results 4 "$@"; run "controls of the comparison" 60 out/complete0.txt python3 complete.py control; run "comparison of the lists of cells" 60 out/complete.txt python3 complete.py all
    finish "middle" ;;
  join) # the two runs of December 2026: the files of the first one in the folder all86, those of the supplementary one in all87
    run "controls of the comparison" 120 out/join0.txt python3 complete_all.py control
    run "0.2 <= m r_h <= 0.3 with both programs, two runs together" 60 out/join.txt python3 complete_all.py join all86 all87 cells.txt
    finish "0.2 <= m r_h <= 0.3, two runs together" ;;
  *) echo "RESULT unknown job"; exit 1 ;;
esac
