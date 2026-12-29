# Submission — Erdős #470 finite partial (not complete, not prize-eligible)

Claim: complete census of primitive weird numbers of the form
n = 2^k·p·q·r·s·t (k ≥ 1, p < q < r < s < t odd primes; six distinct
prime factors, squarefree odd part, a subform of OEIS A258885)
for n ≤ 2^52 = 4,503,599,627,370,496: exactly 13 terms, listed with
factorisations and Δ(n) = σ(n) − 2n in data/terms_2pow52.txt. This
extends the author's census to 2^49 (7 terms) by the interval
(2^49, 2^52], containing exactly 6 terms: 1058434821357316 (Δ=5368),
1648409091638276 (Δ=248), 1934937533023484 (Δ=8),
3515641341732676 (Δ=5848), 3889612023894844 (Δ=5512),
4289395775422432 (Δ=64, already in Amato et al. Table 2). The other
five were not located in OEIS (value searches 2026-12-29) or the
literature checked; completeness to 2^52 is claimed, not novelty of
every term. Erdős #470 (odd weird number, $10; infinitude of
primitive weird numbers) remains open; nothing here is prize-eligible.

Novelty checked 2026-12-29 before computing and before publishing
(OEIS A258885/A002975/A258884 incl. b-files/Links, Zenodo/DataCite,
Erdős Problem a Day #470, teorth): Dec-2026 #470 work concerns the
2^k·p·q form and odd-weird bounds, not this census. See NOVELTY.md.
Negative search, no priority proof.

Verification: exact enumeration/classification in code/census.c
(interval: 2,276,519,930 abundant candidates in 50 shards, greedy and
randomized-greedy semiperfect certificates, exact subset-sum test for
the remaining 6, all weird and primitive; log in
data/census_interval_2pow52.log); independent Python verifier
code/verify.py (13/13 terms, 4/4 negative controls rejected);
independent Python re-enumeration code/reenumerate.py on (2^36,2^38]
agreeing candidate-for-candidate with the C census; C census at 2^36
reproduces the single known term there (578,201 candidates);
./run.sh PASS from a clean copy; SHA256SUMS included.

Signed: David Balsa <davidbp87@gmail.com>
Consent to submit: yes.
AI disclosure: Muse (Meta) Spark 1.3 produced this work; David
authorised it and did not personally check it. No peer review.
