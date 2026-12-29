#!/usr/bin/env python3
"""Independent verifier (2nd implementation) for terms n=2^k*p*q*r*s*t.
Checks primality (deterministic Miller-Rabin), product, Delta>0,
Delta not a subset sum of distinct divisors (exact bitset), and every
proper divisor deficient (enumerated from factorisation) => primitive
weird. Negative controls included. Usage: verify.py terms.txt
"""
import sys
from itertools import combinations

def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, r = n-1, 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a % n == 0: continue
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(r-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def check(n, k, odd, Delta):
    assert k >= 1 and len(odd) == 5 and odd == sorted(set(odd))
    assert all(is_prime(p) and p % 2 for p in odd), "form/primality"
    prod = 1 << k
    for p in odd: prod *= p
    assert prod == n, "product"
    sig = (1 << (k+1)) - 1
    for p in odd: sig *= p+1
    assert sig - 2*n == Delta > 0, "Delta"
    divs = []
    for e in range(k+1):
        for r in range(6):
            for S in combinations(odd, r):
                d = 1 << e
                for p in S: d *= p
                divs.append(d)
    assert max(divs) == n and len(divs) == (k+1)*32
    bits, mask = 1, (1 << (Delta+1)) - 1
    for d in divs:
        if d <= Delta: bits = (bits | (bits << d)) & mask
    assert not (bits >> Delta) & 1, "semiperfect"
    for e in range(k+1):
        for r in range(6):
            for S in combinations(odd, r):
                if e == k and r == 5: continue
                d = 1 << e
                for p in S: d *= p
                sd = (1 << (e+1)) - 1
                for p in S: sd *= p+1
                assert sd < 2*d, "proper divisor not deficient"

def main():
    rows = []
    for line in open(sys.argv[1]):
        if line.startswith('#') or not line.split(): continue
        v = [int(x) for x in line.split()]
        rows.append(v); check(v[0], v[1], v[2:7], v[7])
    assert rows == sorted(rows) and len({r[0] for r in rows}) == len(rows)
    # negative controls: each must be rejected
    bad = []
    n,k,odd,D = rows[0][0],rows[0][1],rows[0][2:7],rows[0][7]
    bad.append((n,k,odd,D+1))                    # Delta off by one
    bad.append((n,k,odd[:-1]+[odd[-1]+2],D))     # mutated factor
    bad.append((70,1,[5,7,11,13,17],999))       # wrong form/product
    # semiperfect abundant of the right form: search small example 2*3*5*7*11*13
    m = 2*3*5*7*11*13; sig = 3*4*6*8*12*14
    if sig > 2*m: bad.append((m,1,[3,5,7,11,13],sig-2*m))
    rejected = 0
    for b in bad:
        try: check(*b)
        except AssertionError: rejected += 1
    assert rejected == len(bad), (rejected, len(bad))
    print(f"verify PASS terms={len(rows)} controls_rejected={rejected}/{len(bad)}")

if __name__ == "__main__": main()
