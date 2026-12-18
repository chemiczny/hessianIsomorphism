#!/usr/bin/env bash
# Build and run the ERI gradient benchmark of one primitive quartet: niedoida (split / glued) / hessopt / libint.
# Every variant is checked against libint (all 12 gradient components x all elements) before timing.
#
# usage: benchmarks/libint_gradient/run.sh QUARTET NIEDOIDA_GTO_D1_SRC LIBINT_PREFIX [OUT_DIR]
#   QUARTET              ppps or pppp (see QUARTETS in generate.py)
#   NIEDOIDA_GTO_D1_SRC  gto_d1_kit/src of a niedoida checkout (https://github.com/niedoida/niedoida)
#   LIBINT_PREFIX        conda env with libint (full), libint-devel, libint-cxx-devel, eigen, boost-cpp
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
QUARTET=$1
NIEDOIDA=$(cd "$2" && pwd)
LIBINT=$3
OUT=${4:-$REPO/benchmarks/build/libint_gradient/$QUARTET}
PY=${PYTHON:-$REPO/.venv/bin/python}

"$PY" "$HERE/generate.py" --quartet "$QUARTET" --niedoida-src "$NIEDOIDA" --out "$OUT"

INC="-I$LIBINT/include -I$LIBINT/include/eigen3 -I$OUT"
LNK="-L$LIBINT/lib -Wl,-rpath,$LIBINT/lib -lint2"
cd "$OUT"
g++ -O2 -std=c++17 -c "$HERE/bench.cpp" $INC -o bench.o

declare -A FLAGS=([O0fm]="-O0 -ffast-math" [O2]="-O2" [O3fm]="-O3 -ffast-math")
for k in O0fm O2 O3fm; do
    for v in split glued hessopt hessopt_dfs; do
        d=obj_${v}_$k; mkdir -p $d
        ls src/$v/*.cpp | xargs -P "$(nproc)" -I{} \
            sh -c "g++ ${FLAGS[$k]} -Isrc/split/include -c {} -o $d/\$(basename {} .cpp).o"
        g++ bench.o $d/*.o $LNK -o $d/bench
    done
    for v in merged_glued merged_hessopt merged_hessopt_dfs; do
        d=obj_${v}_$k; mkdir -p $d
        g++ ${FLAGS[$k]} -c src/merged/$v.cpp -o $d/merged.o
        # the per-function symbols are referenced by bench.o; link the glued objects (unused in this mode)
        g++ bench.o $d/merged.o obj_glued_$k/*.o $LNK -o $d/bench
    done
done

row() { "$@" | "$PY" -c "import json,sys; d=json.load(sys.stdin); print(f\"{d['us']:8.3f} us   failures {d['failures']}/{d['compared']}   max_rel {d['max_rel']}\")"; }
echo "libint                                : $(row obj_glued_O2/bench libint)"
for k in O0fm O2 O3fm; do
    echo "[$k] niedoida split, 4 centers        : $(row obj_split_$k/bench four)"
    echo "[$k] niedoida split, 3 + invariance   : $(row obj_split_$k/bench three)"
    echo "[$k] niedoida glued, 4 centers        : $(row obj_glued_$k/bench four)"
    echo "[$k] niedoida glued, 3 + invariance   : $(row obj_glued_$k/bench three)"
    echo "[$k] hessopt, 3 + invariance          : $(row obj_hessopt_$k/bench three)"
    echo "[$k] hessopt DFS, 3 + invariance      : $(row obj_hessopt_dfs_$k/bench three)"
    echo "[$k] glued, 3 calls as one function   : $(row obj_merged_glued_$k/bench merged)"
    echo "[$k] hessopt, 3 calls as one graph    : $(row obj_merged_hessopt_$k/bench merged)"
    echo "[$k] hessopt DFS, 3 calls as one graph: $(row obj_merged_hessopt_dfs_$k/bench merged)"
done
echo "libint (again)                        : $(row obj_glued_O2/bench libint)"
