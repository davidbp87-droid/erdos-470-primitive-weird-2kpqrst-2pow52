# Erdős #470 ($10) — complete census of primitive weird numbers of the form 2^k·p·q·r·s·t up to 2^52

Finite partial result only. Erdős #470 asks (i) whether an odd weird
number exists ($10 prize) and (ii) whether there are infinitely many
primitive weird numbers. Both remain open; nothing here is
prize-eligible. All numbers below are even.

## Claim

A weird number is abundant (σ(n) > 2n) but not semiperfect (no subset
of its distinct proper divisors sums to n); it is primitive if no
proper divisor is weird. Let Δ(n) = σ(n) − 2n.

`data/terms_2pow52.txt` lists, with factorisations and Δ values, ALL
primitive weird numbers of the form

    n = 2^k · p · q · r · s · t,   k ≥ 1,  p < q < r < s < t odd primes,

with n ≤ 2^52 = 4,503,599,627,370,496. There are exactly 13. This
extends the author's complete census to 2^49 (7 terms,
davidbp87-droid/erdos-470-primitive-weird-2kpqrst-2pow49) by the
interval (2^49, 2^52], which contains exactly 6 terms
(`data/terms_interval.txt`):

    1058434821357316 = 2^2·13·17·449·38839·68659    Δ=5368
    1648409091638276 = 2^2·11·23·269·4013·1508909   Δ=248
    1934937533023484 = 2^2·11·23·257·13313·558827   Δ=8
    3515641341732676 = 2^2·13·17·449·26821·330241   Δ=5848
    3889612023894844 = 2^2·13·17·449·26597·368447   Δ=5512
    4289395775422432 = 2^5·127·211·401·1861·6703    Δ=64

The last was already known (Amato–Hasler–Melfi–Parton, arXiv:1803.00324,
Table 2; it is the first term of this form above 2^49 in that table).
The other five were not located in OEIS (value searches 2026-12-29: no
results) or in the literature checked in NOVELTY.md. We claim
completeness of the census up to 2^52, not novelty of every term.
These are primitive weird numbers with six distinct prime factors and
squarefree odd part (a subform of OEIS A258885, whose b-file has only
3 terms, two of them outside this form).

## Method and completeness argument

`code/census.c` (written for this package) enumerates the interval
(2^49, 2^52] in 50 shards by k and p-range (log:
`data/census_interval_2pow52.log`), under `nice -n 10`:

1. If n is primitive weird, every proper divisor is deficient: a
   semiperfect or perfect proper divisor d would make n semiperfect
   (scale the subset by n/d), and a weird proper divisor contradicts
   primitivity. In particular m = n/t = 2^k·p·q·r·s is deficient.
2. The program loops over k ≥ 1 and odd primes p < q < r < s with m
   deficient (exact integer test σ(m) < 2m), subject only to necessary
   conditions for n ≤ 2^52 and σ(n) > 2n (size bounds n > 2^k p^5,
   n > 2^k p q^4, n > 2^k p q r^3, n ≥ m(s+2), and abundancy bounds
   using q, r, s, t ≥ previous prime + 2, applied with a 1−10^-9
   relative safety margin in long double so rounding can only add
   candidates, never remove one). For each (k,p,q,r,s), t ranges over
   primes with max(s, 2^49/m) < t ≤ 2^52/m and
   Δ(n) = σ(m) − t·def(m) > 0, i.e. t ≤ (σ(m)−1)/def(m) exactly,
   where def(m) = 2m − σ(m) > 0.
3. An abundant n is weird iff Δ(n) is not a subset sum of distinct
   divisors of n (standard complement argument). Candidates are
   certified semiperfect by exhibiting such a subset sum via greedy /
   randomized greedy (fixed seed; success is a proof, failure proves
   nothing). Every candidate not certified that way is decided by an
   exact bitset subset-sum test.
4. A weird candidate is output iff all maximal proper divisors
   n/2, n/p, n/q, n/r, n/s, n/t are deficient (exact σ values).
   Since σ(d)/d is monotone under divisibility, all proper divisors
   are then deficient, so n is primitive.

Interval run totals: 2,276,519,930 abundant candidates with deficient
m; 1,777,202,631 certified semiperfect by greedy, 499,317,293 by
randomized greedy, and the remaining 6 decided by the exact
subset-sum test (all 6 weird and primitive; none semiperfect, none
non-primitive). No candidates at all for k = 1, k ≥ 6, or k = 2 with
p ≥ 19 in the interval.

Combined with the author's census to 2^49 (7 terms; 672,279,907
candidates), the list of 13 is complete to 2^52.

## Verification

- `./run.sh` compiles `code/census.c`, re-runs the census at X = 2^36
  and checks it reproduces exactly the single known term of this form
  below 2^36 (44,257,207,676; candidate count 578,201), re-runs the
  interval (2^36, 2^38] in C and with the independent Python
  re-enumeration and checks the candidate counts agree with no
  unresolved candidates, then runs the independent verifier.
- `code/verify.py` is a second implementation: for every term in
  `data/terms_2pow52.txt` it rechecks primality (deterministic
  Miller–Rabin), the product, Δ, exact non-representability of Δ as a
  divisor subset sum (Python-integer bitset DP), and deficiency of
  every proper divisor by enumeration. Negative controls (Δ off by
  one, mutated prime, wrong-form and semiperfect inputs) are
  correctly rejected. Result: 13/13 terms OK, 4/4 controls rejected.
- `code/reenumerate.py` is a third, independent enumeration in Python
  (exact integer bounds only, no floating point), run on the interval
  (2^36, 2^38] by `run.sh`: candidate count agrees with the C census
  and there are no unresolved candidates there (no terms in that
  interval, consistent with the 2^49 census).
- SHA256SUMS included. To reproduce the interval census (single
  shard; the reported run split k/p ranges as in the log):
  `gcc -O2 -o census code/census.c -lm &&
   nice -n 10 ./census 4503599627370496 terms.txt 1 40 0 2000000000 562949953421312`
  (2,276,519,930 candidates; the program also accepts k/p range
  arguments for sharding, as used for the run reported here.)

## Novelty

See NOVELTY.md (checked 2026-12-29 before computing and again before
publishing): OEIS A258885/A002975/A258884 including b-files and
Links, Zenodo/DataCite, Erdős Problem a Day #470 submissions,
teorth/erdosproblems. Negative searches are not a priority proof.

## Authorship / disclosure

Signed: David Balsa <davidbp87@gmail.com>. Consent: yes.
AI disclosure: produced with Muse (Meta) Spark 1.3; David authorised
the work and did not personally check the mathematics/code.
No peer review.
