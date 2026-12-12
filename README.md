# Proofs of 36 OEIS conjectures on "exactly once" adjacency arrays

This repository proves the empirical recurrences that R. H. Hardin recorded in 2016 for a family of
OEIS tables. Every entry below was marked "Empirical" in the OEIS, with no proof, as of
December 12, 2026. Each proof is rigorous: it combines a short transfer-matrix argument with an
exact integer computation that anyone can rerun.

## The family

For integers m >= 1, a target t, and an n X k array with entries in {0, ..., m}, a *violation* is a
pair of horizontally or vertically adjacent cells whose entries sum to t. The tables count arrays
with **exactly one** violation, or with **at most one** violation.

| Table | Entries | Target | Count | Columns proved |
|---|---|---|---|---|
| A268628 | 0..2 | 2 | at most once | A268622 to A268626 (k = 2..6) |
| A268639 | 0..2 | 2 | exactly once | A268633 to A268637 (k = 2..6) |
| A268750 | 0..1 | 2 | at most once | A268744 to A268749 (k = 2..7) |
| A269097 | 0..3 | 3 | exactly once | A269091 to A269095 (k = 2..6) |
| A269109 | 0..3 | 3 | at most once | A269103 to A269107 (k = 2..6) |
| A269767 | 0..5 | 5 | exactly once | A269760 to A269764 (k = 1..5) |
| A269902 | 0..6 | 6 | exactly once | A269895 to A269899 (k = 1..5) |

That makes 36 column sequences, with recurrences of order 2 up to order 14. The full per-sequence log
is in `results.txt`. Two conjectures remain unproved: A268627 and A268638, the k = 7 columns of A268628
and A268639 (order 26). They are verified numerically only; see "Open" below.

## Theorem 1 (closed forms for every m, columns 1 and 2)

Let the entries be 0..m with target t = m, where m >= 2. Write E_k(n) for the exactly-once count and
A_k(n) for the at-most-once count, and let L = m^2 - m + 1.

* Column 1: E_1(n) = (n-1)(m+1) m^(n-2), and A_1(n) = (m+1) m^(n-1) + E_1(n).
* Column 2: for n >= 2,
  E_2(n) = m(m^2 - 1) L^(n-3) (4L + (n-2)(3m^2 - 3m + 2)),
  and A_2(n) = m(m+1) L^(n-1) + E_2(n).

In particular, E_2 satisfies a(n) = 2L a(n-1) - L^2 a(n-2). This proves Hardin's recurrences and
Colin Barker's conjectured closed forms. For example, m = 2 gives 8*3^(n-2)*(2n-1) (A268633), and
m = 6 gives 840*31^(n-3)*(23n-15) (A269896).

**Proof.** Column 1: a sequence has exactly one violation at a chosen position i (n - 1 choices).
That forces x_{i+1} = m - x_i, and every other step has m allowed values out of m + 1.

Column 2: call a row (a, b) *good* if a + b != m. There are m(m+1) good rows and m + 1 bad rows.
* From a good row, the number of good rows that follow with no vertical violation is L. Of the m^2
  pairs (c, d) with c != m - a and d != m - b, we must remove those with c + d = m. Those have
  c not in {m - a, b}, and m - a != b because the row is good, which leaves m - 1 of them.
* By the same kind of count, from a good row: m - 1 bad successors with no vertical violation, and
  2(m - 1) good successors with exactly one vertical violation.
* From a bad row: m^2 - m good successors with no vertical violation.

None of these counts depends on the particular row. So the triple (good, clean), (bad last row),
(good, one violation) evolves by an explicit 3 x 3 recursion, and solving it gives the formulas.
These formulas are also checked against brute-force enumeration in this repository. QED

## Theorem 2 (all listed column recurrences up to k = 6)

All 36 recurrences in the table above hold exactly as stated, including the "for n > N" offsets.

**Method (transfer matrix plus an exact certificate).**

1. *Model.* The state is (last row r, number of violations so far v, which is 0 or 1). The state
   vector x_n satisfies x_{n+1} = T x_n for an explicit integer matrix T. The count a(n) is a
   linear functional f of x_n. The model is checked against every OEIS term computed along the way.
2. *Symmetry reduction.* Permute the values by any bijection that preserves the relation
   "a + b = t", and/or reverse the rows. Such a map sends violations to violations, so x_n is
   invariant and the dynamics pass to the orbits. This reduces the dimension to D (from 6 up to
   1148).
3. *Certificate.* Let R(E) be the conjectured recurrence operator and y_n = R(E) x_n, a vector.
   - **Vector identity:** if y_{N+1} = 0 exactly, then y_n = T^(n-N-1) y_{N+1} = 0 for all n > N,
     so the recurrence holds for all n > N.
   - **Observability (fallback):** t(n) = f . y_n is annihilated by the characteristic polynomial
     of the reduced matrix, which has degree D (Cayley–Hamilton). So if t(n) = 0 for D consecutive
     values n = N+1, ..., N+D, then t(n) = 0 for all n > N.
4. All arithmetic is exact (Python big integers). An independent first pass, `verify.py`, checks
   the unreduced vector identity modulo enough primes that the Chinese remainder theorem makes it
   exact.

Running `python3 verify2.py` reproduces `results.txt` in under a minute on a laptop.

## Open

* A268627 and A268638 (k = 7, order 26). The vector identity fails, so the observability check
  needs about 1150 exact terms of a 574-dimensional system. That is feasible with a faster
  implementation (C/FLINT) but was not run here.
* Columns k >= 6 or 7 of A269097, A269109, A269767 and A269902 have no conjectured recurrence in
  the OEIS. This method computes their exact recurrences directly.
* A general closed form for column 3 for every m. The data suggest the square of a quadratic,
  for example (x^2 - 5x + 2)^2 for m = 2 and (x^2 - 165x + 774)^2 for m = 6.

## Files

* `verify2.py`: exact, symmetry-reduced verifier (the main proof script)
* `verify.py`: independent unreduced check, modulo primes with a CRT bound
* `family.json`: OEIS data and conjectures used (from the oeis/oeisdata export of Dec 12, 2026)
* `results.txt`: verifier output for every sequence

Data: The OEIS Foundation, CC BY-SA 4.0.
