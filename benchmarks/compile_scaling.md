# Compiling large hessopt output at -O2/-O3 (notes, 2026-12-17)

Status: open problem, paused. We have to solve it before comparing higher angular momenta with libint: niedoida
compiles d2 at `-O0`, but libint is built with full optimization.

Setup: i7-7700HQ, 16 GB RAM, g++ 13.3. Inputs come from `automateusz_cpp_backup_low_level_optimized_ey`, run through
the standard procedure with `division_reduction_node_limit = None`. The output is one function in the default
(topological) statement order. Times are µs per call (64 points, 0 failures everywhere). The original is compiled at
`-O0 -ffast-math`.

## One function: compile time explodes at -O2/-O3

| input | statements | `-O0 -ffast-math` | `-O2` | `-O3 -ffast-math` | µs `-O0` / `-O2` / `-O3` (original) |
|---|---|---|---|---|---|
| ppps_AA | 1.7k | 1 s, 0.06 GB | 3 s, 0.13 GB | 3 s, 0.10 GB | 1.61 / 1.47 / 1.21 (6.4) |
| pppp_AA | 4.6k | 1 s, 0.10 GB | 13 s, 0.29 GB | 12 s, 0.26 GB | 4.55 / 3.69 / 3.28 (16) |
| sdpd_AA | 6.3k | 2 s, 0.13 GB | 30 s, 0.54 GB | 32 s, 0.53 GB | 7.25 / 6.39 / 6.13 (27) |
| dppp_AA | 9.9k | 3 s, 0.18 GB | 69 s, 1.06 GB | 73 s, 1.05 GB | 11.5 / 10.2 / 9.9 (39) |
| ddsd_AB | 30k | 9 s, 0.48 GB | 898 s, 8.5 GB | 1197 s, 8.3 GB | 40.5 / 34.0 / 48.9 (122) |
| dpdd_AC | 75k | 38 s, 1.1 GB | out of memory after 21 min (> 11 GB) | not run | 170 / – / – (750) |

- **Scaling.** `-O0` scales linearly. `-O2`/`-O3` grow much faster than linearly: 3× more statements
  (dppp → ddsd) cost 13× the time and 8× the memory.
- **Where the time goes.** `-ftime-report` for ddsd at `-O2`:
  - LRA hard reg assignment: 422 s
  - integrated RA: 190 s
  - combiner: 150 s

  At `-O3`, load CSE after reload adds another 228 s. About 96% of the memory sits under "callgraph functions
  expansion", i.e. the RTL backend working on the one huge function. No single phase is to blame, so turning off one
  pass with a flag will not fix it.
- **-O3 can lose.** On ddsd, `-O3 -ffast-math` is slower than `-O0`.
- **Size threshold.** Up to ~10k statements per function, `-O2`/`-O3` costs about a minute and 1 GB.

## Naive split into functions: compiles, but runs much slower

Prototype (not merged): the body is cut, in DFS statement order, into consecutive chunks of N statements, each a
`static __attribute__((noinline))` function. A value used in a later chunk goes through a stack buffer, stored once
and loaded by every chunk that reads it. Buffer slots are reused after their last reader.

| input, variant | flags | compile | g++ RAM | µs |
|---|---|---|---|---|
| ddsd_AB, one function | `-O0` / `-O2` | 9 s / 898 s | 0.5 / 8.5 GB | 40.5 / 34.0 |
| ddsd_AB, N=2000 (16 parts) | `-O0` / `-O2` | 6 s / 155 s | 0.4 / 0.8 GB | 65.4 / 55.1 |
| ddsd_AB, N=500 (61 parts) | `-O2` / `-O3 -ffast-math` | 79 s / 91 s | 0.4 GB | 56.9 / 53.8 |
| dpdd_AC, one function | `-O0` | 38 s | 1.1 GB | 170 |
| dpdd_AC, N=500 (151 parts) | `-O2` / `-O3 -ffast-math` | 176 s / 189 s | 0.65 GB | 366 / 288 |
| dpdd_AC, N=2000 (38 parts) | `-O2` | 444 s | 1.1 GB | 292 |

- Compile memory is solved, and compile time becomes roughly linear. At ~2.5 ms per statement that is still minutes
  for dddd unless the parts go to separate files compiled in parallel.
- Run time gets 1.5–2× worse, even compared with the unsplit function at `-O0`. The buffer traffic is about one load
  per statement (dpdd: 75k loads, 15k-slot buffer ≈ 120 KB, larger than L1). Shared subexpressions are read all over
  the function, and DFS order does not keep them local.
- With topological instead of DFS order, the split needs about 2× the buffer slots and 1.5× the loads.

## Ideas not tried yet

- Fast experiment loop: use one medium file (ddsd_AB), write parts to separate `.cpp` files and compile them in
  parallel. Each part needs < 0.5 GB.
- Measure how much of the slowdown the buffer loads alone explain (`-O0`, split vs unsplit).
- Partition the graph instead of the statement list:
  - group outputs by the inputs they share;
  - minimize the values that cross parts;
  - compute the most widely shared values once, in a small common part;
  - recompute cheap nodes inside a part instead of loading them.
- Keep one function and lower optimization only where it hurts, e.g. `-O1` or `-O2` with some RTL passes off.
  The profile above suggests this will not be enough on its own.
