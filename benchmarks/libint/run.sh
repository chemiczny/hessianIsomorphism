#!/usr/bin/env bash
# Build and run the (pp|ps) Hessian benchmark: automateusz / hessopt / libint.
# Every variant is checked against libint (all 78 second-derivative components) before timing.
#
# usage: benchmarks/libint/run.sh AUTOMATEUSZ_GTO_D2_DIR LIBINT_PREFIX [OUT_DIR]
#   AUTOMATEUSZ_GTO_D2_DIR  clone of https://github.com/chemiczny/automateusz_gto_d2
#   LIBINT_PREFIX           conda env with libint (full), libint-devel, libint-cxx-devel, eigen, boost-cpp
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
AUTO=$(cd "$1" && pwd)
LIBINT=$2
OUT=${3:-$REPO/benchmarks/build/libint}
PY=${PYTHON:-$REPO/.venv/bin/python}

"$PY" "$HERE/generate.py" --automateusz "$AUTO" --out "$OUT"

INC="-I$LIBINT/include -I$LIBINT/include/eigen3 -I$HERE"
LNK="-L$LIBINT/lib -Wl,-rpath,$LIBINT/lib -lint2"
cd "$OUT"
g++ -O2 -std=c++17 -c "$HERE/bench.cpp" $INC -o bench.o
g++ -O2 -std=c++17 -c "$HERE/bench_merged.cpp" $INC -o bench_merged.o
g++ -O2 -std=c++17 "$HERE/check.cpp" -c $INC -o check.o
g++ -O2 -std=c++17 "$HERE/boys_cost.cpp" $INC $LNK -o boys_cost

declare -A FLAGS=([O0fm]="-O0 -ffast-math" [O2]="-O2" [O3fm]="-O3 -ffast-math")
for k in O0fm O2 O3fm; do
    for v in orig hessopt hessopt_dfs; do
        d=obj_${v}_$k; mkdir -p $d
        ls src/$v/*.cpp src/derived/*.cpp | xargs -P "$(nproc)" -I{} \
            sh -c "g++ ${FLAGS[$k]} -c {} -I$AUTO/include -o $d/\$(basename {} .cpp).o"
        g++ bench.o $d/*.o $LNK -o $d/bench
    done
    for v in merged_orig merged_hessopt merged_hessopt_dfs; do
        d=obj_${v}_$k; mkdir -p $d
        g++ ${FLAGS[$k]} -c src/merged/$v.cpp -o $d/merged.o
        # derived blocks are not used by the merged variant, but bench_merged links the per-block
        # declarations from common.hpp, so link the (unused) orig objects of this flag set
        g++ bench_merged.o $d/merged.o obj_orig_$k/*.o $LNK -o $d/bench
    done
done
g++ check.o obj_orig_O2/*.o $LNK -o check_conventions

row() { "$@" | "$PY" -c "import json,sys; d=json.load(sys.stdin); print(f\"{d['us']:8.2f} us   failures {d['failures']}/{d['compared']}   max_rel {d['max_rel']}\")"; }
echo; ./check_conventions; ./boys_cost; echo
echo "libint                              : $(row obj_orig_O2/bench libint)"
for k in O0fm O2 O3fm; do
    echo "[$k] automateusz, 10 blocks         : $(row obj_orig_$k/bench ten)"
    echo "[$k] automateusz, 6 blocks + invar. : $(row obj_orig_$k/bench six)"
    echo "[$k] hessopt, 6 blocks + invar.     : $(row obj_hessopt_$k/bench six)"
    echo "[$k] hessopt DFS, 6 blocks + invar. : $(row obj_hessopt_dfs_$k/bench six)"
    echo "[$k] automateusz merged (6 blocks)  : $(row obj_merged_orig_$k/bench merged)"
    echo "[$k] hessopt merged (one graph)     : $(row obj_merged_hessopt_$k/bench merged)"
    echo "[$k] hessopt DFS merged (one graph) : $(row obj_merged_hessopt_dfs_$k/bench merged)"
done
echo "libint (again)                      : $(row obj_orig_O2/bench libint)"
