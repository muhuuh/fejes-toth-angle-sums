# Programs for Part 3 (nine, ten and eleven lines in dimension four)

The proof is in `part3_nine_to_eleven.md` and `part3b_nine_to_eleven.md`. The proof uses a program at one place only: the two certificates of Section 3.9.

## Files

| file | needed for the proof | content |
|---|---|---|
| `check_certificates.py` | yes | exact check of both certificates, fractions only, no search |
| `certificate_A.json` | yes | five pairwise acute lines, a longest line beats a pair (Proposition 3.21) |
| `certificate_B.json` | yes | five pairwise acute lines, a longest line beats no pair (Proposition 3.22) |
| `six_roots.py` | no | cross-check of the list of graphs in Section 3.10 |
| `second_checker.py` | no | second checker for both certificates, written later by another agent; with `solve` it does not use the refutations in the files |
| `compare_and_damage.py` | no | compares the two checkers name by name, and damages the certificates at random |
| `test_rows.py` | no | floating-point test of the inequalities on random sets |

## How to run

Python 3 is enough; only `test_rows.py` needs numpy. Run them in this folder.

    python check_certificates.py        (9 seconds)
    python six_roots.py                 (1 second)
    python second_checker.py           (3 seconds)
    python second_checker.py solve     (5 seconds)
    python compare_and_damage.py       (15 minutes)
    python test_rows.py 3000 1          (3 minutes)

Do not use the option `-O`: the checker uses `assert`.

## Expected output

    certificate A: 33 items, 24 renamings, 792 checked combinations, largest denominator 4, 102 logic clauses, refutation with 53 steps: CORRECT
    certificate B: 446 items, 6 renamings, 2676 checked combinations, largest denominator 10, 136 logic clauses, refutation with 3322 steps: CORRECT

The two lines of `second_checker.py`:

    second checker, certificate A: 33 items, 24 renamings, 894 clauses, 53 steps: CORRECT
    second checker, certificate B: 446 items, 6 renamings, 2812 clauses, 3322 steps: CORRECT

and of `second_checker.py solve`:

    solver, certificate A: 894 clauses, refutation of the file not used: CONTRADICTION FOUND after 79 conflicts
    solver, certificate B: 2812 clauses, refutation of the file not used: CONTRADICTION FOUND after 4204 conflicts

`compare_and_damage.py` ends each of its parts with `result: AS EXPECTED`. In the damage test both checkers refuse 157 of 160 changes of A and 79 of 80 changes of B; the other 4 only write the same inequality in another way.

The last line of `six_roots.py`:

    graphs with 6 vertices: 156, not 3-colorable: 37, closed by (a) 6, (b) 18, (c) 2, (d) 11, open 0

The last line of `test_rows.py 3000 1`:

    rows below -1e-9: 0, false logic clauses: 0, smallest best slack of the claims: A 1.43e-01, B 1.09e-01

## Format of the certificates

* `items`: each item is a list of pairs `[multiplier, inequality]`. An inequality is a name with line numbers, for example `path 14 23`. Its meaning is written in the function `row` of the checker and in the table of Section 3.9.
* The numbers in an inequality (digits are line numbers, S and T are sets of lines, the letters are those of the table):
  * `L<1`, `single`: S
  * `H<t`, `Y<t`, `H>YY`, `H<YY`, `long1`, `long2`, `long3`: pr
  * `Lup`, `Eup`: S, r
  * `sum>1`, `sum<1`: p, T
  * `S1`: p, rs
  * `merge`: kl, ij
  * `C2`: pq, rs and two bits, for {r,q} and {s,q}: 0 = not beaten by p, 1 = X-sum above 1
  * `glue`: xy, vl and two bits. First bit: 0 = x does not beat {v,y}, 1 = y does not beat {l,x}. Second bit: 0 = y does not beat {v,x}, 1 = x does not beat {l,y}
  * `path`: xy, vl
  * `triple`: p, T and three bits for the pairs 12, 13, 23 of T, 1 = beaten
  * `XH`: pq, T
  * `part`: the classes
* The switches: `b0:12` (line 0 beats {1,2}), `x0:12` (X-sum of a pair above 1), `y0:123` (X-sum of a triple above 1), `m12:0123`, `s0123`, `o0:1`, see the list in Section 3.9. The logic clauses are numbered in the order in which the function `logic` writes them.
* `refutation`: each step is a pair `[clause, hints]`. A clause is a list of switches with a sign, for example `-b0:34` = "line 0 does not beat {3,4}". The hints are numbers of earlier clauses. Numbering: first the logic clauses, then the clauses of the items (item by item, for every renaming), then the earlier steps. The last step is the empty clause.

## SHA-256

    78727879d8c442d593a89ffd3d3589c2b97a24747116d2cbdd2443f1cf9e2ce5  check_certificates.py
    e5e5fde62adab495c655569caf522be0497b1d0f095f86a45360b117c41ecce9  certificate_A.json
    0548d5ed289f969b90818968fe08b1ca5ddb521829459204df1bde6fb641f867  certificate_B.json
    4f98aa49dddf80a514e8bf0280327b7aefbd17f9c211cada4b604985a10b89c3  six_roots.py
    8651dbf0012699cb19c8dcfec3a78dc166ac473b411873c7993ef423b6fc9fcc  test_rows.py
    dc02ebf47badac64616f9207a33f3ab05a3896a420f8076a4ebc13d457ca22c9  second_checker.py
    1214afc0c077424c88e62da88c7cc9cdfc5e7875d3cf4794331aee1b6b444252  compare_and_damage.py
