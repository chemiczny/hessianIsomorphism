# Optimized d_ee gradient kernels for niedoida

These scripts read niedoida's two-electron gradient kernels (`gto_d1_kit/src/d_ee_*.cpp`), optimize them with
hessopt and write them back. Only the kernels change: names, arguments and dispatchers stay the same.

In niedoida every kernel `eri_gradient_<ls>_<centre>` is split into four stages (`_ints`, `_vr`, `_et`, `_hr`) that
pass arrays to each other. The stages are glued into one function, optimized as one graph, and cut again only where
the result is too large to compile well.

```bash
KIT=.../niedoida/gto_d1_kit; W=work; S=scripts/niedoida_gradients
python $S/glue.py $KIT/src $W/glued                       # one function per kernel (53)
python $S/check_glue.py $KIT $W/glued $W/chk              # equal to niedoida's at random points
python $S/optimize.py $W/glued $W/graphs 6                # hessopt, 6 processes; about 1 h, (dd|dd) alone 51 min
python $S/split.py $W/graphs $W/split 8000                # C++, at most 8000 operations per function
python $S/bench_kernels.py $KIT $W/bench eri_gradient_1110_1,... new=$W/split    # run and compile time
python $S/accuracy.py $KIT $W/glued $W/bench new $W/acc eri_gradient_1110_1,...  # errors against __float128
python $S/install.py $W/split $KIT clang-format           # replace the files in niedoida
```

`bench_kernels.py`, `accuracy.py` and `check_glue.py` need the original kit, so run them before `install.py` or on
another checkout. `bench_libint.cpp` times the whole gradient of a quartet (4 centres) against libint; see its header.

- hessopt runs with `reciprocal_keys`, `resubstitution` and the DFS statement order.
- `eri_gradient_2120_4` is skipped. niedoida's `_et` stage of this kernel never stores its results, so the kernel is
  wrong; niedoida does not call it but takes minus the sum of the derivatives with respect to A, B and C. That sum is
  also faster than an optimized kernel of its own (4.7 against 5.4 us).
- The limit of 8000 operations: at 4000 the split kernels are up to 15% slower, and without a split g++ needs too much
  time and memory for the largest ones. Every part has its own file, because g++ would inline a static function that
  is called once.
