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

## Data credits

Two third-party datasets are included. Both are licensed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), not under this repository's MIT license.

- **Hadamard matrices of orders 20 and 24:** Brendan McKay,
  [Combinatorial Data: Hadamard matrices](https://users.cecs.anu.edu.au/~bdm/data/hadamard.html). The original files are
  `had24_dl/had20.txt` and `had24_dl/had24.txt`. The files `had20/mckay20_XX.txt` and `had24/h24_XX.txt` are the same
  matrices converted from hexadecimal to `+`/`-` format, one matrix per file.
- **Order-20 pivot values:** Fernando Sánchez Lasheras, *Exact GECP pivot values by elimination level for Hadamard
  matrices of order 20*, Zenodo (2026), [doi:10.5281/zenodo.20959387](https://doi.org/10.5281/zenodo.20959387).
  Unmodified copies are in `zenodo_dl/`.

The counterexamples checked in `andia_check/` are by Matias Andia
([paper](https://zenodo.org/records/23871097), [code](https://github.com/matias-ma/hadamard_cp)). None of those files are
included here.

## License

The code and write-up are released under the [MIT License](LICENSE). The third-party data above keeps its own license.
