# Calculation log

1. Read the task statement, V3 checker, record, metadata and verifier fixtures. The comparison uses the floor to four decimal places. A strict improvement earns L3.
2. Solved the nine equilibrium equations together with both baryon potentials fixed at 930 MeV and the uds squared sound speed fixed at one. `scratch/search.py` uses 55-digit arithmetic and the starting vector `(5.54, 42.7, 1.136, .647, .628, .666, -9, 930, .463, .824, 198, 930)`.
3. Rounded the crossing parameters to the nearest 12-place decimals. Lowered α by one last-place unit. Scanned offsets −4 through 1 in a and −4 through 25 in C_ud, solving both phases afresh. Chose offsets −2 and +19 to put the two energies on opposite sides of 930 while preserving a strict causal margin. The retained generator replays this selection directly.
4. Checked the candidate in scratch, then ran the unmodified official `check.py` on `submission`. Result: valid, A, L3, 1.1359, improves_record true. The two verdict files are byte-identical.
5. Independently enclosed both roots and the crossing with decimal intervals. Increased the larger crossing box to scale 10⁻⁴ while retaining positive inverse coefficients. `trace/verification.txt` lists the uds, ud and larger-box contraction bounds, the three inverse coefficient lower bounds, then the smaller-box contraction bound.
6. Reproduced the witness and crossing files from the generator. Compared standard-library verification output byte for byte under `-B`, `-BO`, and `-BOO`.
