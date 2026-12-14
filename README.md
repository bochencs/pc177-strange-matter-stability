# PC-177 · A strict QMDD stability witness

At zero external pressure in the specified flavor-dependent model with κ = 0, the parameter triple

**(a, C_ud, α) = (5.538202835795, 42.702253677574, 1.135972469670)**

gives neutral weak-equilibrium branches with **e⁰_uds < 930 MeV < e⁰_ud** and **0 < c²_s,uds/c² < 1**. The official result is **Grade A, L3, score 1.1359**, nine reporting units above the 1.1350 baseline in `records.json`. L3 is the highest milestone defined in `check.py`.

| Strict margin | Certified lower bound |
|---|---:|
| 930 MeV − e⁰_uds | 1.33 × 10⁻¹¹ MeV |
| e⁰_ud − 930 MeV | 1.47 × 10⁻¹¹ MeV |
| 1 − c²_s,uds/c² | 2.22 × 10⁻¹³ |

The official display rounds the upper sound-speed endpoint outward to 1 at twelve decimal places. The comparison precedes rounding. `verify.py` independently resolves the gap and proves a **local** supremum between 1.13597246967078125482871493 and 1.13597246967078125482871494. The submitted α is the largest multiple of 10⁻¹² below that crossing. `Proof.md` specifies the neighborhood in the joint space of parameters and equilibria. This result concerns the fixed model, not global closure or the physical QCD ground state.

## Reproduction

From the package root, using Python 3:

```sh
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 LEAN_NUM_THREADS=3
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
python3 -BO verify.py
python3 -BOO verify.py
```

Only `submission/witness.json` is submitted. With `mpmath` 1.3.0 installed and `VERIFIER` pointing to the official `tests/verifier` directory:

```sh
python3 -B "$VERIFIER/check.py" submission | cmp - check_output.txt
python3 -B scratch/search.py | cmp - submission/witness.json
python3 -B scratch/search.py --corner | cmp - trace/corner.json
```

`trace/checker_verdict.json` and `check_output.txt` contain the same unmodified verdict. `trace/verification.txt` records the separate standard-library calculation.
