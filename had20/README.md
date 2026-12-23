# Exhaustive GECP growth search for Hadamard matrices (Cryer's conjecture)

`gecp4.c` enumerates every complete-pivoting path (the full tie tree) of a Hadamard matrix of order n <= 24.
It reports, for every elimination level, the exact set of attainable pivot values, plus the global maximum pivot.
One run per equivalence class covers the whole class, because sign changes don't change pivot sizes and every
row/column ordering is a path in the tie tree.

## Build

    clang -O3 -mcpu=native -o gecp4 gecp4.c     # macOS (uses libdispatch for threads)

Linux needs libdispatch (`libdispatch-dev`, link with `-ldispatch -lBlocksRuntime`, compile with `-fblocks`), or a port
of the three `dispatch_apply` loops to OpenMP. The `rss_now()` helper is macOS-specific (mach); on Linux read
`/proc/self/statm` instead.

## Run

    ./gecp4 matrix.txt [M0=6] [maxlevel=n] [rss_limit_GB=12] [set_budget_GB=4]

- `matrix.txt`: n lines of n `+`/`-` characters separated by spaces.
- `M0`: blocks of order <= M0 (at most 7) are merged by an exact canonical form under signed row and column permutations.
  6 is a good default; 7 merges more but canonicalization costs more CPU.
- `rss_limit_GB`: hard stop (exit 7) if resident memory exceeds this.
- `set_budget_GB`: cap on the next-level dedup set. If it's exceeded, the upper half of the key range is dropped and
  recomputed in a further pass over the current level. RAM stays bounded, at the cost of extra CPU.

Optional environment variables:

- `GECP_SPILL_DIR=dir`: write each finished level to `dir/states_kNN.{bytes,idx}` and mmap it back (evictable),
  keeping only the newest checkpoint.
- `GECP_RESUME=k` (with `GECP_SPILL_DIR`): resume from the checkpoint holding states with k rows/cols eliminated.

## Method

- After eliminating rows R and columns C, the Schur complement is S = n * D^{-T}, where D = H[R^c, C^c] (because H^{-1} = H^T/n).
  So the next pivot is n * max|minor_ij(D)| / |det D|, and the rest of the search depends only on D.
- det and adjugate are computed exactly modulo p = 2^61-1 with a symmetric lift (exact while n^(n/2) < p/2, i.e. n <= 24).
- States = (R, C) as colex ranks, deduplicated on insertion into range-partitioned open-addressing sets with 32-bit offsets.
  Finished levels are stored as delta+varint compressed sorted blocks (~2 bytes/state).
- Once the remaining block order is <= M0, each state is replaced by the canonical form of D. At order 20 this collapses
  ~19M states into 2-3 classes.

## Validation done

- Order 8 and 12 (Paley): the unique known pivot patterns.
- Order 16 (Sylvester): max pivot 16.
- Order 20, all three classes (Paley I q=19; Paley II q=9 ~ Williamson; double-circulant ~ Tonchev): per-level pivot-value
  sets identical at all 20 levels to Zenodo record 10.5281/zenodo.20959387; max pivot 20. Peak RSS ~0.5 GB, ~2 min each on an M1.
- Order 12 forced into ~190 passes per level by a tiny set budget, and checkpoint/resume runs: identical state counts.

## Files

- `construct.py`: Paley I/II and Williamson constructions. `twocirc.py`: double-circulant search (finds the Tonchev class).
- `compare.py`: compare a run log with the Zenodo per-class CSV.
- `gecp_tree.c`: the original simple version (stores all tie edges; ~16 bytes/edge peak).

## Order-24 sweep (../had24/)

- Inputs: Brendan McKay's class representatives (https://users.cecs.anu.edu.au/~bdm/data/hadamard.html), had20.txt (3) and
  had24.txt (60), converted with `convert_mckay.py` (each verified to be Hadamard).
- `../had24/sweep.sh`: runs McKay's 3 order-20 classes (pipeline check against Zenodo), then all 60 order-24 classes.
  It is resumable (skips finished classes, resumes unfinished ones from the newest level checkpoint) and retries with a
  1 GB set budget if the 10 GB RSS stop triggers. Progress is in `../had24/sweep_status.txt`.
- `../had24/summarize.py`: per-class max pivot, max non-final pivot, state counts, time and peak RAM; per-level unions
  over classes; duplicate-fingerprint check; identifies which class the earlier Paley q=23 run belongs to.

## Speed (2026-12-17)

- `eval_fast`: in-place Gauss-Jordan inversion mod p (m^3 instead of 1.5 m^3 modular multiplications), extended-Euclid
  inverses instead of Fermat powers, and no inversion for pivots +-1. Between 2x and 5x faster than the old `eval_mat`,
  with identical output on 1.5M random submatrices (`../bench/bench.c`).
- `canon_fast`: for blocks of order m <= 6, sign-normalize the first row and column and memoize the canonical form in a
  table indexed by the (m-1)^2-bit core (128 MB for m = 6, filled lazily).
- End to end: identical logs on orders 12, 16 and all three order-20 classes, 2x to 3.4x faster.
- Older versions: `gecp4_maxvals2048.c` (fixed 2048-entry pivot-value table; crashed on order-24 class 02) and
  `gecp4_v2_slow_eval.c` (hash-set pivot values, old evaluation).
