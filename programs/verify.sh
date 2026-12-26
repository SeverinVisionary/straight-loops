#!/bin/bash
# verify.sh [WORKDIR]    Repeats every computation of the paper in about ten minutes.  Needs g++ and Python 3 (standard library only).
cd "$(dirname "$0")" || exit 1; W=${1:-$(mktemp -d)}; mkdir -p "$W"; W=$(cd "$W" && pwd); export LC_ALL=C PYTHONDONTWRITEBYTECODE=1; set -o pipefail
stop() { echo "STOP: $1"; exit 1; }
expect() { grep -qF -- "$2" "$1" || stop "not in the output: $2"; }
echo "-- the four solids: search"
for x in "cube 252 15" "octa 153 11" "icosa 597 13" "dodeca 1607 25"; do
  read -r s all n <<< "$x"
  python3 search/loops.py $s > "$W/$s.txt" || stop "$s"
  sed 's/ time .*//' "$W/$s.txt"; expect "$W/$s.txt" "loops $all up to symmetry $n time"
  python3 search/loops.py $s all > "$W/$s.all.txt" || stop "$s, all corners"; expect "$W/$s.all.txt" "loops $all up to symmetry $n time"
  python3 search/certificate.py $s "$W/$s.json" || stop "certificate for $s"
done
echo "-- the four solids: second program"
python3 second/check.py "$W"/{cube,octa,icosa,dodeca}.json | tee "$W/second.txt" || stop "second program"
for t in "loops 252 up to symmetry 15 OK" "loops 153 up to symmetry 11 OK" "loops 597 up to symmetry 13 OK" "loops 1607 up to symmetry 25 OK"; do expect "$W/second.txt" "$t"; done
echo "-- the icosahedron: comparison with the list of eleven"
python3 icosahedron/compare.py | tee "$W/icosahedron.txt" || stop "comparison"; expect "$W/icosahedron.txt" "found again 11 of 13"
echo "-- boxes 1 x 1 x h, all h from 1/8 to 8: search"
rm -f "$W"/heights_?.jsonl
heights() { python3 search/heights.py "$1" "$2" "$W/heights_$3.jsonl"; }
(heights 1/8 1/7 a && heights 1/7 1/6 b && heights 1/6 1/5 c) & p1=$!
(heights 1/5 1/4 d && heights 1/4 1/2 e && heights 1/2 1 f && heights 1 2 g) & p2=$!
(heights 2 4 h && heights 4 6 i) & p3=$!
heights 6 8 j || stop "heights 6 to 8"
wait $p1 || stop "heights 1/8 to 1/5"; wait $p2 || stop "heights 1/5 to 2"; wait $p3 || stop "heights 2 to 6"
python3 search/height_table.py "$W"/heights_?.jsonl | tee "$W/heights.txt" || stop "table"
diff <(sed 's/ copies.*//' "$W/heights.txt") <(sed 's/ copies.*//' results/heights.txt) || stop "the table differs from results/heights.txt"
python3 tests/long_boxes.py 9/4 5/2 3 7/2 4 21/5 5 17/2 12 31/2 || stop "the table of the proof for long boxes"
echo "-- the same boxes: second program"
for i in 0 1 2 3; do python3 second/check_heights.py $i 4 "$W"/heights_?.jsonl > "$W/second_$i.txt" & q[i]=$!; done
for i in 0 1 2 3; do wait ${q[i]} || stop "second program, part $i"; cat "$W/second_$i.txt"; done
echo "-- third program: count from the definition"
g++ -O2 -std=c++17 -o "$W/count" count/count.cpp || stop "compile"
for x in "cube 8 252 15" "octa 14 153 11" "icosa 12 597 13" "dodeca 14 1607 25"; do
  read -r s len all n <<< "$x"; "$W/count" $s $len | tee "$W/count_$s.txt"; expect "$W/count_$s.txt" "loops $all up to symmetry $n longest"
done
python3 count/compare.py "$W/count" || stop "third program, boxes"
echo "-- tests"
for s in octa icosa; do python3 tests/damaged.py "$W/$s.json" || stop "a damaged file was accepted"; done
echo "ALL OK"
