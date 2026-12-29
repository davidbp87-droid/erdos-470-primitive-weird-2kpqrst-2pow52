#!/bin/bash
set -e
cd "$(dirname "$0")"
gcc -O2 -o /tmp/census470_bb2 code/census.c -lm
nice -n 10 /tmp/census470_bb2 68719476736 /tmp/t36.txt 1 40 0 2000000000 0 > /tmp/t36.log
grep -q '^44257207676 2 11 37 59 523 881 8$' /tmp/t36.txt
grep -q 'cand=578201' /tmp/t36.log
nice -n 10 /tmp/census470_bb2 274877906944 /tmp/t38.txt 1 40 0 2000000000 68719476736 > /tmp/t38.log
nice -n 10 python3 code/reenumerate.py 274877906944 68719476736 > /tmp/re38.log
C1=$(grep -o 'cand=[0-9]*' /tmp/t38.log | tail -1)
C2=$(grep -o 'cand=[0-9]*' /tmp/re38.log | tail -1)
[ "$C1" = "$C2" ] || { echo "candidate mismatch $C1 $C2"; exit 1; }
grep -q 'unresolved=0' /tmp/re38.log
python3 code/verify.py data/terms_2pow52.txt
echo "run.sh PASS (2^36 anchor, interval re-enumeration $C1, verify)"
