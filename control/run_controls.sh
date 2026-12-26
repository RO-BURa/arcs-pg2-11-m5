#!/bin/sh
# Positive controls: a known (56,6)-arc planted with 300 decoy patterns per direction (three seeds),
# plus runs where some directions use their FULL domain of all excess vectors.
# Each run must report exactly one solution, equal to the planted arc.
set -e
cd "$(dirname "$0")"
A=${A:-../bin/arcsA}; B=${B:-../bin/arcsB}
check() { # $1 = impl, $2 = output file
  python3 - "$1" "$2" <<'EOF'
import sys
impl, out = sys.argv[1], sys.argv[2]
txt = open(out).read()
sols = [l for l in txt.splitlines() if l.startswith('SOLUTION')]
exp = sorted(tuple(map(int, t.strip('()').split(','))) for t in open(f'ctrl_{impl}_expected.txt').read().split())
got = []
for l in sols:
    body = l.split(':', 1)[1].split()
    if impl == 'A': got.append(sorted(tuple(map(int, t.strip('()').split(','))) for t in body))
    else: got.append(sorted((int(i) // 11, int(i) % 11) for i in body))
ok = len(got) == 1 and got[0] == exp
print(f"  impl {impl}: solutions={len(got)} planted arc recovered={ok}")
if not ok: sys.exit(1)
EOF
}
for seed in 1 2 3; do
  ARGS=$(python3 make_ctrl.py $seed | sed -n 's/args: //p')
  echo "seed $seed, K directions: $ARGS"
  CTRL=ctrl_A.txt $A $ARGS > out_A.txt 2>/dev/null; check A out_A.txt
  CTRL=ctrl_B.txt $B $ARGS > out_B.txt 2>/dev/null; check B out_B.txt
done
python3 make_ctrl.py 1 > /dev/null
for full in 1,3,4,7,8,10 0,2,5 6,9,11; do
  echo "seed 1, full domains for directions $full"
  FULL=$full CTRL=ctrl_A.txt $A 1 3 4 7 8 10 > out_A.txt 2>/dev/null; check A out_A.txt
  FULL=$full CTRL=ctrl_B.txt $B 1 3 4 7 8 10 > out_B.txt 2>/dev/null; check B out_B.txt
done
rm -f out_A.txt out_B.txt
