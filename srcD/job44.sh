#!/bin/sh
# one job: subcase args in $1 (comma separated), T in $2
args=$(echo "$1" | tr ',' ' '); T=$2; tag=$(echo "$1" | tr ',' '_')_T$T
out=${OUTDIR:-logs/run44}/$tag.txt
[ -f "$out.done" ] && exit 0
FLAG=1 BND=2 NARC=44 T1LO=$T T1HI=$((T+1)) ${ARCSD:-bin/arcsD} $args > "$out" 2> "$out.err" && grep -q "solutions:" "$out" && touch "$out.done"
