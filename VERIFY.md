# How to check the results

[Homepage](README.md) · [Illustrated guide](ONE_PAGER.md) · [Full proof](part0_intro.md) · [History and credit](HISTORY.md)

## Choose a check

| Goal | Start here |
|---|---|
| Inspect the statements that Lean checked | [Result 4](lean/Theorem4.lean#L61) · [Result 5](lean/Statement.lean#L63) · [all fifteen](lean/README.md#what-is-proved) |
| See the automatic checks | [Lean](https://github.com/muhuuh/fejes-toth-angle-sums/actions/workflows/lean.yml) · [programs](https://github.com/muhuuh/fejes-toth-angle-sums/actions/workflows/programs.yml) · [what they do](#automatic-checks-on-github) |
| Read the recorded results | [Lean](verification/lean.txt) · [programs](verification/programs.txt) |
| Repeat the Lean check (results 4 and 5) | [Results 4 and 5 in Lean](#results-4-and-5-in-lean) |
| Repeat the computer part of result 1 | [Part 1](#part-1-the-average-angle-in-dimensions-4-to-52), about 4 minutes |
| Repeat the computer part of result 3 | [Part 3](#part-3-nine-ten-and-eleven-lines-in-dimension-four), about 10 seconds |
| See what comes next | [Still to do](#still-to-do) |

## What you need

Three of the five results in the overview need no computer: result 2 (all large N, given result 1) and results 4 and 5 are written proofs in parts 2 and 4. Results 4 and 5 are also proved in Lean. This page is about the programs for part 1 and part 3 and about the Lean files.

You need Python 3 with numpy, for the tests also mpmath, and for part 1 a C++ compiler for x86-64 (clang or gcc). We used Python 3.13 and clang 22.1.4 on Windows 11. The internet is not needed. All commands are meant for a shell such as bash or Git Bash.

`SHA256SUMS.txt` lists the checksums of all program and data files: `sha256sum -c SHA256SUMS.txt`.

To check the archived version, download and extract `fejes-toth-angle-sums-1.0.0.zip` from Zenodo ([DOI 10.5281/zenodo.25591957](https://doi.org/10.5281/zenodo.25591957)). Use the extracted folder `fejes-toth-angle-sums-1.0.0` in place of a clone. The archive includes checksums for all files.

## Part 1: the average angle in dimensions 4 to 52

```
cd programs1
python positivity_exact.py
python positivity_exact_2.py
sh program_1/build.sh clang
python program_1/prove.py data/X4.json  4 16 16
python program_1/prove.py data/X8.json  4  8 32
python program_1/prove.py data/Y8.json  4 16 16
python program_1/prove.py data/Y52.json 4  8 16
```

This is the complete computer part of the proof. It takes about 4 minutes with 4 threads. `build.sh` must end with the word `compiled`. Instead of `clang` you can give another compiler or a full path. We used the clang that comes with Lean 4.33.1 (in the folder `.elan/toolchains/`, subfolder `bin`). The first two programs end with `ALL CONDITIONS HOLD`, the last four with `PROVED (all parts closed)`.

| step | shows | arithmetic |
|---|---|---|
| `positivity_exact.py`, `positivity_exact_2.py` | the kernels have nonnegative energy, for each d from 4 to 52 | fractions |
| `program_1` | the inequality for three lines, for four sets of constants | intervals in double precision, every operation widened outward |
| `program_2` | the same inequality, written separately, with other coordinates and other criteria | the same |

The second program needs longer, because its main chart has 143 million boxes. The folder `records/` contains its results. `programs1/README.md` says how to check the records, how to compute a sample of them again (one minute), and how to compute all of them again.

## Part 3: nine, ten and eleven lines in dimension four

```
cd programs3
python check_certificates.py
```

This is the only place of part 3 where the proof uses a program. It takes about 10 seconds. It reads two lists of inequalities with rational multipliers and a refutation, and checks them with fractions. It does not search for anything. Both lines of the output must end with `CORRECT`:

```
certificate A: 33 items, 24 renamings, 792 checked combinations, largest denominator 4, 102 logic clauses, refutation with 53 steps: CORRECT
certificate B: 446 items, 6 renamings, 2676 checked combinations, largest denominator 10, 136 logic clauses, refutation with 3322 steps: CORRECT
```

To trust this step, compare the functions `row` and `logic` of the program (about 80 lines) with the table and the list in section 3.9 of [part 3](part3b_nine_to_eleven.md#39-five-pairwise-acute-lines-two-certificates). Do not start Python with the option `-O`, because the program uses `assert`.

`second_checker.py` (3 seconds) is a second checker. Its author had read the first one and took only the order of numbers and clauses from it. With the word `solve` (5 seconds) it does not use the refutations in the files and finds the contradiction by itself. `compare_and_damage.py` (15 minutes) compares the two checkers and damages the certificates at random. `six_roots.py` (1 second) repeats a classification of graphs that part 3 does by hand. `test_rows.py 3000 1` (3 minutes, needs numpy) tests the inequalities on random sets of lines. All of these are controls and not a part of the proof.

## Parts 2 and 4: no computer

`programs4/check4.py` (two minutes) and `programs4/splitting.py` (a few minutes) are numerical tests of the statements in part 4 with controls that must fail. They are not part of the proof.

## Results 4 and 5 in Lean

The folder [lean/](lean/README.md) contains Lean 4 proofs of Theorem 4 (`Theorem4.lean`) and of Theorem 5 and its corollaries (`Final.lean`). Each of the two files needs only Mathlib (Lean 4.33.1, Mathlib v4.33.1).

```
cd lean
lake exe cache get
lake build
```

`python verify.py` in the same folder does more. It builds all files, checks that every theorem has exactly the type of the statement with its name, checks the axioms, and lets `leanchecker` check the compiled files again.

Then read `lean/Statement.lean` (about 140 lines, only definitions and statements) and compare it with section 4.8 of [part 4](part4_near_best_sets.md), and compare the first 100 lines of `lean/Theorem4.lean` with sections 4.0, 4.1 and 4.6. `Final.lean` starts with the same text as `Statement.lean`. Both files print the axioms at the end: `propext`, `Classical.choice`, `Quot.sound`. The program `leanchecker`, which comes with Lean, checks both compiled files again with the kernel alone. On our laptop we compiled the files directly with `lean` and an existing copy of Mathlib. The `lake` commands above run on GitHub, see the next section.

## Automatic checks on GitHub

- [Lean check](https://github.com/muhuuh/fejes-toth-angle-sums/actions/workflows/lean.yml): downloads Mathlib with its prebuilt files on a fresh Linux machine and runs `lean/verify.py`. It runs again whenever the Lean files change.
- [Program check](https://github.com/muhuuh/fejes-toth-angle-sums/actions/workflows/programs.yml): runs both positivity checks, the first box program for all four sets of constants, the local regions and a sample of the main chart with the second program, and both certificate checkers. This is Linux with clang from Ubuntu, so another compiler and another C library than on our laptop.

## Still to do

- A Lean proof of results 1 to 3.
- A review by a mathematician.
- The main chart of the second program of part 1 was computed completely once. The published records can be checked for completeness, and a sample can be recomputed in a minute. A complete new run should take a little less than one hour with 8 processes.
