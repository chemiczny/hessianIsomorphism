# Benchmarks

`benchmark.py` compares the original automateusz function with the graph-optimized one. It checks
correctness at random points and measures run time and compile time for several sets of compiler
flags.

```bash
# from the repo root, with inputs extracted (see CLAUDE.md, "Input data")
.venv/bin/python benchmarks/benchmark.py \
    testData/automateusz_cpp_backup_low_level_optimized_ey/d2_ee_ppps_AA.ey.cpp \
    testData/kineticGradients/d_kinetic5.ey.cpp \
    --json results.json
```

Options:

- `--scenario 'label:reference flags:optimized flags'` (repeatable) replaces the default scenarios.
- `--freeze a,b,c` sets the variables to atomize. The default is the standard d2 set
  `xAB..zCD, xP..zQ, p, q`; names that a file doesn't use are ignored.
- `--points N` sets the number of random points for the correctness check (default 1024).
- `--workdir DIR` sets where generated C++ and binaries go (default `benchmarks/build/`, gitignored).

The script exits with a non-zero status if any output differs by more than a relative 1e-8, or by
more than 1e-10 × (largest output) for near-zero values.

## How it measures

- The reference function (copied verbatim from the input), the optimized function and the driver
  are compiled as **separate translation units**. This stops the compiler from inlining the
  functions into the loop or constant-propagating the inputs.
- Inputs are 1024 pre-generated random points. Exponents and contraction coefficients come from
  [0.2, 3]; coordinates from [-2, 2]; Boys-function values (`bs`) from [0.05, 1.5].
- Time per call is the median of 7 repetitions. Each repetition is auto-calibrated to about 0.2 s.
- The reported operation counts are character counts in the function body (`*`, `/`, `+`, `-`,
  `std::pow`, …). They are approximate, but comparable between the two versions.

## Default scenarios and why

How niedoida (https://github.com/niedoida/niedoida, branch `dev`) builds these kits:

| Kit | How niedoida compiles it | Scenario |
|---|---|---|
| `gto_d2_kit` | every source starts with `#pragma GCC optimize("O0")`, plus global `-ffast-math` | `d2-production`: `-O0 -ffast-math` |
| `gto_d1_kit` | Release (`-O3`) plus global `-ffast-math`, no pragmas | `d1-production`: `-O3 -ffast-math` |
| — | reference point without fast-math | `O2` |

The `O0` pragma in d2 is most likely there because of compile time and memory. For `pppp_AA`
(700 KB), the original takes 32 s and 0.7 GB to compile at `-O2`, and the optimized version takes
16 s and 0.35 GB.

## Results (2026-12-16, i7-7700HQ, g++ 13.3)

| Input | ops `*` / `/` / `pow` ref → opt | d2-production | O2 | d1-production |
|---|---|---|---|---|
| `d2_ee_ppps_AA` (optimized set) | 6884/679/119 → 4012/9/18 | **3.3×** | 2.7× | 1.4× |
| `d2_ee_pppp_AA` (optimized set) | 17289/1363/167 → 10190/12/20 | **2.9×** | 2.7× | 1.5–2× |
| `d_kinetic5` | 400/113/7 → 415/4/6 | 1.2× | 1.5× | **0.95×** |
| `d_ne_pp_A0` | 215/98/7 → 304/3/4 | 1.5× | 1.6× | **1.07×** |
| `d_overlap5` | 160/29/2 → 164/3/2 | 1.1× | 1.3× | **1.09×** |
| `d_ee_ppps_A4` (old flat d1 form, no longer used in niedoida) | 626/459/3 → 928/8/2 | 1.5× | 1.8× | 1.5× |

The bold column is the configuration niedoida actually uses for that file. All runs: 0 failures.

Conclusions:

- **d2 Hessians: about 3× faster** in the real build configuration.
- **d1 gradients (kinetic, ne, overlap): no gain** at `-O3 -ffast-math`. The compiler already does
  the equivalent work on such small functions. The optimizer also *increases* the number of
  multiplications there while removing divisions.
