# Two conjectures of Erdős, Lacampagne and Selfridge on binomial coefficients: one is false, one is true

In *Estimates of the least prime factor of a binomial coefficient* (Math. Comp. 61 (1993),
215–224) P. Erdős, C. B. Lacampagne and J. L. Selfridge study the least prime factor p of the
binomial coefficient C(N, k) for N ≥ 2k. Two of the conjectures in that paper can be settled: 

1. **False.** They conjectured that only four binomial coefficients have p > N/k and p > 17.
   There are at least seven: C(57074, 22050) and C(57075, 22050) have least prime factor 23, and
   C(57077, 22052) has least prime factor 19.
2. **True.** They conjectured that the number of integers in (N − k, N] with a prime factor
   greater than k can fall short of π(2k) − π(k) by an arbitrarily large amount. This follows
   from the Maynard–Tao theorem.

The conjecture in the abstract of the paper, p ≤ max(N/k, 29), is not affected: the new examples
have p = 19 and 23, and no counterexample to it was found.

`python check_lpf.py` and `python check_deficit.py` re-check every number below with the Python
standard library. The statements of the two conjectures were taken from secondary sources, not
from the paper itself: see [What was checked and what was not](#what-was-checked-and-what-was-not).

Paper link: https://www.jstor.org/stable/a1f9a679-32e6-3c0c-b213-4a5bd8e0c029?googleloggedin=true&seq=2
*26 November 2026.*

## 1. Exceptional binomial coefficients with least prime factor above 17

### The conjecture

ELS call C(N, k) (with N ≥ 2k) *exceptional* if its least prime factor p is greater than N/k.
On page 222 they conjecture that the only exceptional binomial coefficients with p > 17 are

    C(62, 6) and C(959, 56) with p = 19,   C(474, 66) with p = 23,   C(284, 28) with p = 29.

The MathWorld article "Binomial Coefficient" gives the same statement with a reference to
R. K. Guy, *Unsolved Problems in Number Theory* (2nd ed., p. 84): every C(n, k) with n ≥ 2k has
least prime factor p ≤ n/k or p ≤ 17, with those four exceptions. It belongs to the circle of
questions of Erdős problem 1094. ELS report a computer search for exceptional coefficients with
p > 5 and k ≤ 12000. A. Meyerowitz, summarising the paper on MathOverflow in 2020, remarked that
this search "must not have been entirely exhaustive" and that he knew of no exceptions beyond
those in the paper.

### Three more exceptions

| N | k | N/k | least prime factor of C(N, k) |
|---|---|---|---|
| 57074 | 22050 | 2.588 | **23** |
| 57075 | 22050 | 2.588 | **23** |
| 57077 | 22052 | 2.588 | **19** |

By Kummer's theorem a prime q does not divide C(N, k) exactly when adding k and N − k in base q
produces no carry. For N = 57074, k = 22050, N − k = 35024 the digits are:

| base | k | N − k |
|---|---|---|
| 2 | 101011000100010 | 1000100011010000 |
| 3 | 1 0 1 0 0 2 0 2 0 0 | 1 2 1 0 0 0 1 0 1 2 |
| 5 | 1 2 0 1 2 0 0 | 2 1 1 0 0 4 4 |
| 7 | 1 2 1 2 0 0 | 2 0 4 0 5 3 |
| 11 | 1 5 6 2 6 | 2 4 3 5 0 |
| 13 | 10 0 6 2 | 1 2 12 3 2 |
| 17 | 4 8 5 1 | 7 2 3 4 |
| 19 | 3 4 1 10 | 5 2 0 7 |

In every base each pair of digits adds to less than the base, so none of 2, 3, 5, 7, 11, 13, 17,
19 divides C(57074, 22050); 23 does (23² divides it). The number has about 16,500 decimal
digits, and its residues modulo 2, 3, 5, 7, 11, 13, 17, 19, 23 are 1, 1, 4, 1, 5, 10, 4, 6, 0.

### What the search covered

`els.c` enumerates, for every k, the m = N − k that have no binary carry with k and tests the
odd primes in increasing order. It was run for every k < 2^20 = 1048576 and every N with
2k ≤ N < 200k (2.3·10^11 pairs without a binary carry).

- **Least prime factor > max(N/k, 17):** exactly seven pairs, the four of ELS and the three
  above.
- **Least prime factor > max(N/k, 13):** 55 pairs, listed in `exceptions_bound13.csv` (48 with
  p = 17, three with 19, three with 23, one with 29). ELS found twelve and remarked that
  p ≤ max(N/k, 13) might hold with those twelve exceptions. Our list contains their twelve, which
  are exactly its pairs with k ≤ 900, and eleven more with k ≤ 12000, all with p = 17; the first
  of these is C(23799, 3159). The largest k in the list is 430137. (In MathWorld's table of the
  twelve, C(13277, 900) should read C(14277, 900): C(13277, 900) is divisible by 3.)
- **Least prime factor > max(N/k, 29):** none. The conjecture in the abstract of the paper,
  p ≤ max(N/k, 29), has no counterexample in this range.
- **Selfridge's conjecture** that p ≤ N/k whenever N > 17.125·k: no counterexample in this range;
  the largest N/k among the 55 pairs is 17.125, at C(959, 56).

A heuristic that treats the digits of k and N − k in different bases as independent predicts
that pairs with p = 17 > N/k keep occurring (their number up to k ≤ K grows like a small power
of K), and that the pairs with p ≥ 19 are finite in number but thin out very slowly, so the
seven found here need not be all of them.

## 2. The deficit in the number of terms with a large prime factor

### The conjecture

For N ≥ 2k let f(N, k) be the number of integers in (N − k, N] that have a prime factor greater
than k (in the notation of the paper: the number of i with b_i > 1). For N = 2k these are the
primes in (k, 2k], so f(2k, k) = π(2k) − π(k). On page 223 ELS ask whether for every t there are
N and k with f(N, k) ≤ π(2k) − π(k) − t, and conjecture that there are examples with
arbitrarily large t (as transcribed for us; see the last section). We call
π(2k) − π(k) − f(N, k) the *deficit* of (N, k).

**Theorem.** For every integer t ≥ 1 there is an integer H ≥ 1 such that infinitely many k satisfy
f(2k + 2H, k) ≤ π(2k) − π(k) − t.

### Proof

*Step 1, an identity.* Let k > 2H and N = 2k + 2H, so that 2k ≤ N < 3k. An integer m in
(N − k, N] with a prime factor p > k is p or 2p, because 3p > 3k > N. So the integers counted by
f(N, k) are the primes in (k + 2H, 2k + 2H] and the numbers 2p with p a prime in (k, k + H]
(such a 2p exceeds 2k > N − k). Hence

    π(2k) − π(k) − f(N, k) = [π(k + 2H) − π(k + H)] − [π(2k + 2H) − π(2k)].        (1)

It is enough to find k with at least t primes in (k + H, k + 2H] and no prime in (2k, 2k + 2H].

*Step 2, the tool.* The theorem of Maynard and Tao, in the form stated by Banks, Freiberg and
Turnage-Butterbaugh: if r is large enough in terms of m, and the linear forms g·u + c_1, …,
g·u + c_r (g ≥ 1 fixed, the c_j distinct) are admissible, meaning that for every prime q some u
makes none of them divisible by q, then for infinitely many positive integers u at least m of
the numbers g·u + c_j are prime.

*Step 3, the construction.* Put m = max(2, t), take r as in Step 2, and let

    D = r!,   H = r·D,   a_j = H + j·D   (1 ≤ j ≤ r),

so that H < a_j ≤ 2H. Choose distinct primes q_1, …, q_{2H}, all greater than 4H, and let Q be
their product. By the Chinese remainder theorem there is an integer b with

    2b + i ≡ 0 (mod q_i)   for 1 ≤ i ≤ 2H.

Consider the forms L_j(u) = Q·u + b + a_j.

*Admissibility.* Let q be a prime.
- If q = q_i, then 2·L_j(u) ≡ 2a_j − i (mod q_i), and 0 < 2a_j − i < 4H < q_i, so q_i divides no
  L_j(u) at all.
- If q ≤ r, then q divides D and H but not Q, so every a_j ≡ 0 (mod q) and all the forms are
  ≡ Q·u + b (mod q): exactly one residue of u is excluded.
- Otherwise q > r and q does not divide Q; each form excludes one residue of u, at most r < q
  in all.

*Conclusion.* For infinitely many u at least t of the numbers k + a_j with k = Q·u + b are
prime; they lie in (k + H, k + 2H]. For the same k, q_i divides 2k + i for every 1 ≤ i ≤ 2H, and
for large u we have k > 2H and 2k + i > q_i, so (2k, 2k + 2H] contains no prime. By (1) the
deficit is at least t. ∎

**Remark (exact values).** For such a k let N run from 2k to 2k + 2H. Each step removes one
integer from the interval and adds one, so the deficit changes by at most 1; it starts at 0 and
ends at t or more, so it equals t for some N. Hence for every t there is an offset j ≤ 2H such
that the deficit of (2k + j, k) is exactly t for infinitely many k.

### Examples (`check_deficit.py`)

| N | k | π(2k) − π(k) | f(N, k) | deficit |
|---|---|---|---|---|
| 21 | 10 | 4 | 3 | 1 |
| 213 | 100 | 21 | 19 | 2 |
| 2300942868 | 1150471275 | – | – | 7 |
| 7621398 | 3810630 | 245214 | 245204 | 10 |

The third row is built on the prime gap of length 320 after 2300942549 (N = p′ − 1,
2k = p + 1): the seven primes in (N/2, N − k] are 1150471000 + 453, 519, 541, 547, 559, 573,
589, and (2k, N] contains no prime. The fourth row has H = 69: the ten primes in
(k + 69, k + 138] are k + 71, 77, 91, 97, 103, 109, 113, 127, 131, 137, and (2k, 2k + 138]
contains no prime.

The paper is reported to quote f(213, 100) as an example with t = 3. By direct count the deficit
of (213, 100) is 2: the primes 107, 109 and 113 are lost (neither they nor their doubles lie in
(113, 213]) and the prime 211 is gained. We could not consult the paper about this difference.

### What is new in part 2 and what is not

The method is not new; what we did not find written down is the conclusion for the 1993
question.

- Laishram and Shorey (2004) study the number of prime divisors of a product of k consecutive
  integers greater than k, which equals π(k) + f(N, k) when N ≤ k². Their paper is reported to
  contain the identity (1) and examples with small deficits.
- Balasubramanian, Laishram, Shorey and Thangadurai (2009) show, under Schinzel's hypothesis,
  that every deficit ℓ ≥ 1 occurs for infinitely many k, by forcing composites near 2k with the
  Chinese remainder theorem. The Maynard–Tao theorem (2013) removes the hypothesis, at the price
  of an unspecified bounded offset N − 2k.
- Tao (MathOverflow, 8 June 2014): from Maynard's theorem and an upper-bound sieve, for every d
  there are d + 1 consecutive primes p_i < … < p_{i+d} with no prime between 2p_i and 2p_{i+d}.

Not covered: the last paragraph of the 1993 paper is reported to suggest that all examples with
large t lie in a window 2k < N < 2k + c(t)·log k. The theorem produces examples inside such a
window and says nothing about examples outside it.

## What was checked and what was not

- **Part 1.** Every pair in `exceptions_bound13.csv` was checked three ways: Legendre's formula
  for the exponent of each prime, Kummer's carry count, and, for the 43 pairs with k ≤ 60000,
  the exact binomial coefficient reduced modulo each prime. The search program was checked
  against the known cases: it returns C(284, 28) as the only pair with p = 29 and reproduces the
  four pairs of ELS.
- **The wording of the conjectures.** We could not open the 1993 paper itself (the publisher's
  site asks for a human check). The statement of part 1 was read in secondary sources that
  agree with each other: the MathWorld articles "Binomial Coefficient" (which cites Guy, p. 84)
  and "Exceptional Binomial Coefficient"; the answer of A. Meyerowitz on MathOverflow (question
  368183, August 2020), which summarises the paper; the Erdős Problems page of problem 1094 (for
  the twelve exceptions); and the summary of the paper in the public repository plasma-ai/erdos,
  whose authors checked page 222 on the page images. The statement of part 2 is in that summary
  as well and was transcribed for us by GPT-6.2 ("We conjecture that there are examples with
  arbitrarily large t."); we know of no check of it against a page image, and one example
  quoted from that page does not match our count (see part 2).
- **Part 2.** The proof was found by GPT-6.2 (OpenAI) on 26 November 2026 and re-derived line by
  line by Claude (Anthropic). The abstract of Banks, Freiberg and Turnage-Butterbaugh
  (arXiv:1311.7003) states the Maynard–Tao theorem for admissible tuples of linear forms
  g·x + h_j, as used in Step 2. The examples were recomputed with a separate program. Tao's
  answer was read through the MathOverflow API. The papers of 2004 and 2009 were not opened by
  us; their descriptions follow GPT-6.2's report.
- **Prior reports.** For part 1 we searched the OEIS (for the pairs and for the subject), the
  web, arXiv, MathOverflow, GitHub (including the public projects on Erdős problem 1094) and the
  Erdős Problems page of problem 1094, on 26 November 2026, and found no mention of these pairs.
  For part 2 we also went through the works that cite the 2004 paper and the 1993 paper in
  OpenAlex and found no unconditional statement. Mathematical Reviews was not searched.

## Files

| File | Contents |
|---|---|
| `els.c` | the search (C, OpenMP): `./els K0 K1 [R] [NEAR] [threads] [BOUND]` |
| `exceptions_bound13.csv` | the 55 pairs with least prime factor > max(N/k, 13), k < 2^20, N < 200k |
| `check_lpf.py` | re-checks that list three ways |
| `check_deficit.py` | re-checks the examples of part 2 |
| `compare_search.py` | compares an output of `els` with the list |
| `search_log.txt` | output of the full run (k < 2^20, N < 200k) |
| `.github/workflows/check.yml` | runs the two checkers and repeats the search for k < 131072 |

To repeat the search:

    gcc -O2 -march=native -fopenmp -o els els.c
    ./els 2 131072 64 99 0 13 > search.txt        # k < 131072, N < 64k: under a minute
    python compare_search.py search.txt exceptions_bound13.csv 131072
    ./els 2 1048576 200 99 0 13                  # the full range: about an hour on 16 threads

## Provenance

The search and the checks were written and run on 26 November 2026 on one desktop PC by Claude
(Anthropic's AI model, in Claude Code), working for the owner of this repository. The proof of
part 2 was produced by OpenAI's GPT-6.2 (run through the Codex command line) when asked for a
named conjecture that could be settled, and was re-derived line by line by Claude. Corrections
are welcome: please open an issue.

## License

MIT, see [`LICENSE`](LICENSE).

## References

- P. Erdős, C. B. Lacampagne, J. L. Selfridge, Estimates of the least prime factor of a binomial
  coefficient, Math. Comp. 61 (1993), 215–224. https://doi.org/10.1090/S0025-5718-1993-1199990-6
- R. K. Guy, Unsolved Problems in Number Theory, 2nd ed., Springer, 1994, B31.
- E. W. Weisstein, "Binomial Coefficient", MathWorld. https://mathworld.wolfram.com/BinomialCoefficient.html
- Erdős problem 1094. https://www.erdosproblems.com/1094
- "Updates on a least prime factor conjecture by Erdos", MathOverflow question 368183.
  https://mathoverflow.net/questions/368183
- W. D. Banks, T. Freiberg, C. L. Turnage-Butterbaugh, Consecutive primes in tuples,
  Acta Arith. 167 (2015). https://arxiv.org/abs/1311.7003
- J. Maynard, Small gaps between primes, Ann. of Math. 181 (2015).
- T. Tao, answer to "An interaction between prime numbers", MathOverflow, 8 June 2014.
  https://mathoverflow.net/a/171374
- S. Laishram, T. N. Shorey, Number of prime divisors in a product of consecutive integers,
  Acta Arith. 113 (2004). https://doi.org/10.4064/aa113-4-3
- R. Balasubramanian, S. Laishram, T. N. Shorey, R. Thangadurai, The number of prime divisors of
  a product of consecutive integers, J. Comb. Number Theory 1 (2009).
- E. W. Weisstein, "Exceptional Binomial Coefficient", MathWorld.
  https://mathworld.wolfram.com/ExceptionalBinomialCoefficient.html
- X. Zhang, Infinitely many binomial coefficients of deficiency one, arXiv:2609.25042 (2026).
  This settles a different question of the same paper (on the deficiency of good binomial
  coefficients), not the two treated here.
