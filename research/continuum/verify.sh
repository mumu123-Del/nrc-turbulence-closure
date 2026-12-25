#!/bin/bash
# Recompute every interval certificate from the final source. Exit 0 only if all are certified.
cd "$(dirname "$0")"
g++ -O3 -march=native -ffp-contract=off -o cover cover.cpp || exit 1
python3 -c '
import json
for r in json.load(open("results/coverage.json"))["intervals"]:
    print("%.17g %.17g %d %d %d" % (r["A0"], r["h"], r["N"], r["P"], r["M"]))
' > /tmp/todo.txt
xargs -P "${JOBS:-4}" -n 5 sh -c './cover --amp $0 --h $1 --N $2 --P $3 --M $4' < /tmp/todo.txt > results/reverify.jsonl
n=$(wc -l < /tmp/todo.txt); ok=$(grep -c '"ok":true' results/reverify.jsonl)
echo "re-verified $ok / $n intervals"
[ "$n" = "$ok" ]
