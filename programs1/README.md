# Programs for Part 1 (the bound for measures, dimensions 4 to 52)

"The text" is `part1_measure.md`. The programs prove Proposition 1.8 (positivity, exact arithmetic) and Claims 1.13, 1.14, 1.15, 1.18, 1.21 (boxes, interval arithmetic). Nothing else in the text depends on a computer.

| file | content |
|---|---|
| `data/X4.json, X8.json, Y8.json, Y52.json` | the four sets of constants, as fractions (keys: section 1.4 of the text) |
| `positivity_exact.py`, `positivity_exact_2.py` | two separate exact checks of (E1) to (E5) and of the positivity, d = 4 to 52 |
| `program_1/` | first box program: `interval_jets.h` (intervals, derivatives), `kernels.h` (the function R), `main_chart.cpp` (main chart, crossing region), `local_regions.cpp` (isosceles triples, tube, frame), `prove.py` (driver) |
| `program_2/` | second box program, written separately: `intervals_and_jets.h`, `boxes.cpp`, `prove.py` (driver) |
| `records/main_chart_*.csv.gz` | results of the second program for all 28,672 root boxes of the main chart, one line per root box |
| `check_formulas.py`, `test_library_functions.py` | tests: text against programs, C library against 40 digits. Not a part of the proof |
| `logs/` | output of all commands below |
| `SHA256SUMS.txt` | hashes of all files (`sha256sum -c SHA256SUMS.txt`) |

Names in the programs: `E0` is E in the text, `sg` is the sign epsilon, `br` is b_c, `A2, A3, M, O` and `N2, N3, NM, t2, t3, tM, eta, m` are as in the text.

## Needed

Python 3 with numpy and mpmath, and a C++ compiler for x86-64 (clang or gcc). We used Python 3.13 and clang 22.1.4 on Windows 11. `build.sh` must end with the word `compiled`. Instead of `clang` you can give another compiler or a full path. We used the clang that comes with Lean 4.33.1 (in the folder `.elan/toolchains/`, subfolder `bin`). The sources include no header files.

## Commands (run in this folder)

    python positivity_exact.py                                  # 10 s    ALL CONDITIONS HOLD for d = 4..52
    python positivity_exact_2.py                                #  3 s    ALL CONDITIONS HOLD for d = 4..52

    sh program_1/build.sh clang
    python program_1/prove.py data/X4.json  4 16 16             # 30 s    PROVED (all parts closed)
    python program_1/prove.py data/X8.json  4  8 32             # 60 s
    python program_1/prove.py data/Y8.json  4 16 16             # 40 s
    python program_1/prove.py data/Y52.json 4  8 16             # 45 s

    sh program_2/build.sh clang
    python program_2/prove.py data/X4.json local 4              # 15 to 110 s per set    ALL LOCAL PARTS CLOSED
    python program_2/prove.py data/X4.json verify records/main_chart_X4.csv.gz           # MAIN CHART CLOSED
    python program_2/prove.py data/X4.json sample 40 4 records/main_chart_X4.csv.gz      # recomputes every 40th line, 12 s
    python program_2/prove.py data/X4.json main 8 new_record.csv                         # all of it, about 8 minutes with 8 processes

    python check_formulas.py
    python test_library_functions.py

The numbers after the file name in `program_1/prove.py` are the number of threads and the numbers lambda and 1/a_0 of section 1.9. The commands of the second program are the same for X8, Y8, Y52. The complete main charts of X8, Y8, Y52 have 1.8, 1.2 and 1.7 times as many boxes as that of X4.
