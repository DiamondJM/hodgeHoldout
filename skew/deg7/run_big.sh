#!/bin/bash
# one-reflection-skew, degree 7, character (0,0): Groebner basis of the 44 quadrics in 26 variables over F_32003.
# Meant for a machine with about 128 GB.  Needs msolve and python3 (Linux or macOS).
#   nohup bash run_big.sh > run.log 2>&1 &      then send back the contents of summary.txt
# Options (environment): T = threads (default: all), L = msolve linear algebra (2 exact sparse, default;
# 44 probabilistic sparse, lighter), FILE = input (default full_32003.ms).
T=${T:-$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)}; L=${L:-2}; FILE=${FILE:-full_32003.ms}; OUT=${FILE%.ms}.out
date > summary.txt; echo "threads $T, linear algebra $L, input $FILE, $(msolve -V 2>/dev/null | head -1)" >> summary.txt
if /usr/bin/time -v true > /dev/null 2>&1; then          # GNU time (Linux)
  /usr/bin/time -v msolve -f "$FILE" -o "$OUT" -g 1 -t "$T" -l "$L" -v 2 > msolve.log 2> time.log; rc=$?
elif /usr/bin/time -l true > /dev/null 2>&1; then        # BSD time (macOS)
  /usr/bin/time -l msolve -f "$FILE" -o "$OUT" -g 1 -t "$T" -l "$L" -v 2 > msolve.log 2> time.log; rc=$?
else
  { time msolve -f "$FILE" -o "$OUT" -g 1 -t "$T" -l "$L" -v 2 > msolve.log; } 2> time.log; rc=$?
fi
{ echo "msolve exit code: $rc"; date
  echo "--- F4 rounds (degree, pairs selected, pairs, matrix)"; grep -E "^ +[0-9]+ +[0-9]+ +[0-9]+ +[0-9]+ x" msolve.log | cut -c1-120
  echo "--- time and memory"; grep -E "Maximum resident|maximum resident|Elapsed|real|user" time.log
  echo "--- result"; if [ -s "$OUT" ]; then python3 gbinfo.py "$OUT"; else echo "no output file (killed or out of memory?)"; tail -n 3 msolve.log | cut -c1-200; fi
} >> summary.txt 2>&1
cat summary.txt
