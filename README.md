# Erdős #409: c(n) exact for every n ≤ 10^10, least n with c(n) = k up to k = 76

**Status of #409:** open. c(n) is the number of iterations of n ↦ φ(n) + 1 needed to reach a prime (c(p) = 0 for p
prime, c(1) = 1). The problem asks for the order of magnitude of c(n). This repository is a finite, exact computation;
it does not settle the problem.

## Result

c(n) computed for **every n ≤ 10^10**.

- **Least n with c(n) = k (OEIS A039652), extended from k = 66 to k = 76.** The OEIS b-file stops at
  a(66) = 1,371,524,731; the Erdős Problem a Day write-up swept to 1.5·10^9 (examples with c = 67). New exact terms:

| k | least n with c(n) = k | #{n ≤ 10^10 : c(n) = k} |
|---|---|---|
| 67 | 2,419,627,423 | 877 |
| 68 | 4,344,514,319 | 505 |
| 69 | 5,348,016,473 | 610 |
| 70 | 5,749,570,997 | 806 |
| 71 | 5,752,049,959 | 360 |
| 72 | 6,568,270,073 | 129 |
| 73 | 6,568,719,991 | 62 |
| 74 | 7,505,372,977 | 48 |
| 75 | 7,966,126,381 | 14 |
| 76 | 8,406,894,137 | 2 |

- **max c(n) over n ≤ 10^10 is 76**, reached only by 8,406,894,137 and 8,676,618,737.
- Terms k = 0..66 reproduce the OEIS A039652 b-file exactly.
- Full histogram of c(n), n ≤ 10^10, in `results/c409_1e10.txt` (c = 0: 455,052,511 = π(10^10); c = 1: 1,654,840,535;
  c = 2: 1,308,601,309; c = 3: 1,105,017,768; …). FNV-1a-64 (offset basis 14695981039346656037) of the bytes
  c(1), …, c(10^10): fabc7d35f9a9dfa2.
- Earlier public witnesses with large c (e.g. davidbp87-droid/erdos-409-f71-witness, 24 Dec 2026: c(6,668,696,999) = 71)
  are consistent: that n has c = 71, and the least n with c = 71 is the smaller 5,752,049,959.

## Method

`src/c409.c`: segmented sieve for φ (segments of 2^22, OpenMP), then dynamic programming in increasing n:
c(n) = 0 if φ(n) = n − 1, else c(n) = 1 + c(φ(n) + 1), which is already known because φ(n) + 1 < n for composite n > 1.
One byte per n (10 GB), about 10 minutes on 4 cores. Compile: `gcc -O2 -fopenmp src/c409.c -o c409`; run `./c409 10000000000`.

## Checks

- `checks/chain409.py`: independent trial-division factorisation; iterates the map directly from each least n for
  k = 66..76 (and from 6,668,696,999); every chain length matches.
- `checks/reviewer/`: a second Claude instance wrote its own program blind, from the claim only (`cphi.c`: segmented
  sieve multiplying prime powers, sub-blocks, a deferred sequential pass), validated it byte for byte against a Python
  brute force (`brute.py`) up to 10^6 and against π(10^10), and ran it to 10^10 (129 s). Its output
  (`results/reviewer_cphi_1e10.txt`) agrees with ours on every least n for k = 0..76, on every histogram count, and on
  the two n with c = 76.

## Second session (independent recheck, 24 Dec 2026)

A separate Claude session, on another machine, wrote its own short program (φ by trial division, primality by trial
division, direct iteration) and recomputed c(n) for the eleven least n with k = 66..76 and for 8,676,618,737: it got
66, 67, …, 76 and 76. It also checked that the reviewer's least n and counts equal ours for every k = 0..76, and that
the OEIS b-file of A039652 still ends at a(66) = 1,371,524,731. It did not rerun the sweep to 10^10, so minimality
rests on the two full programs above.

## Credit

Problem: P. Erdős (erdosproblems.com/409; statement via Formal Conjectures, Apache-2.0). Sequence: OEIS A039652.
Computation: Claude (Anthropic, via Claude Code) for backlands420.
