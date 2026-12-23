# Checks of Andia's Hadamard counterexamples

Exact-arithmetic checks, written separately from the author's own scripts, of the two counterexamples in
https://github.com/matias-ma/hadamard_cp (paper: https://zenodo.org/records/23871097).

- `check4096.c`: reads the published order-4096 matrix, checks that it is Hadamard, and eliminates in exact integer
  arithmetic, checking that every pivot is a largest entry of the active block. Result: growth factor 4608 = 9n/8, reached at
  step 4089 (`check4096.log`). macOS only (libdispatch); about 20 s on 8 cores.
- `check64.py`: reads the row and column orders from `order64/verify_paper.py` (as text, without running it), builds the
  permuted Sylvester matrix and eliminates with exact fractions. Result: p_60 = 64 = n (`check64.log`).

The matrix (16 MB) is not copied here. Version checked: commit 1379b7fe3337ab84d3c20ecb5c978408f5b9db96,
`order4096/matrix.npy` SHA-256 3bde6b6832b314cbb8d0c92cf0e8ee651ef4e7a657caf4e3a4de051a97b3d99d.

    git clone https://github.com/matias-ma/hadamard_cp
    git -C hadamard_cp checkout 1379b7fe3337ab84d3c20ecb5c978408f5b9db96
    clang -O3 -mcpu=native -o check4096 check4096.c
    ./check4096 hadamard_cp/order4096/matrix.npy
    python3 check64.py hadamard_cp/order64/verify_paper.py
