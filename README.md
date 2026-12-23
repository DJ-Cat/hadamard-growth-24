# NumProg_Experiment: Cryer's growth conjecture for Hadamard matrices

Exhaustive search over every complete-pivoting (GECP) path of Hadamard matrices, used to check that the growth factor
equals n. Orders 20 and 24.

- `had20/`: the search program `gecp4.c` (details in `had20/README.md`), matrix constructions, the order-20 validation
  against Zenodo record 10.5281/zenodo.20959387, and older program versions (`gecp_tree.c`, `gecp2.c`, `gecp3.c`,
  `gecp4_maxvals2048.c`).
- `had24/`: the 60 order-24 class representatives (`h24_XX.txt`), the resumable sweep `sweep.sh`, `summarize.py`, and
  the per-class logs `run_h24_XX.log`.
- `had24_dl/`, `zenodo_dl/`: raw downloaded data (McKay's class lists; the Zenodo per-class CSVs).
- `bench/`: microbenchmark comparing the old and new exact determinant/adjugate routines.
- `andia_check/`: exact checks of Andia's counterexamples of orders 64 and 4096, with logs.
- `writeup/`: short LaTeX write-up of the order-24 result (`cryer_h24.tex`, compiled `cryer_h24.pdf`).

Build:

    clang -O3 -mcpu=native -o had20/gecp4 had20/gecp4.c

Run the sweep (resumable; checkpoints go to `had24/spill_*`, a few hundred MB per class while it runs):

    caffeinate -i had24/sweep.sh
    python3 had24/summarize.py
