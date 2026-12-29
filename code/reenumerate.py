#!/usr/bin/env python3
"""Independent re-enumeration (Python, exact integer bounds only, no
floating point) of candidates n=2^k*p*q*r*s*t in (XLO,X], Erdos #470.
Greedy + randomized-greedy semiperfect certificates (numpy, own seed);
unresolved candidates printed (expected: exactly the weird terms).
Usage: reenumerate.py X XLO
"""
import sys
from bisect import bisect_right
import numpy as np
rng = np.random.default_rng(20261229)

def primes_upto(N):
    sieve = bytearray(b"\x01")*(N+1); sieve[0:2] = b"\x00\x00"
    for i in range(2, int(N**0.5)+1):
        if sieve[i]: sieve[i*i::i] = b"\x00"*len(sieve[i*i::i])
    return [i for i, v in enumerate(sieve) if v]

def main():
    X, XLO = int(sys.argv[1]), int(sys.argv[2])
    primes = primes_upto(2_000_000)
    cand = greedy_ok = 0; unresolved = []
    k = 1
    while (1 << k)*3*5*7*11*13 <= X:
        pow2 = 1 << k; A2 = (1 << (k+1)) - 1
        for pi, p in enumerate(primes):
            if p < 3: continue
            if pow2*p**5 > X: break
            if A2*(p+1)*(p+3)**4 <= 2*pow2*p*(p+2)**4: break
            for qi in range(pi+1, len(primes)):
                q = primes[qi]
                if pow2*p*q**4 > X: break
                if A2*(p+1)*(q+1)*(q+3)**3 <= 2*pow2*p*q*(q+2)**3: break
                for ri in range(qi+1, len(primes)):
                    r = primes[ri]
                    if pow2*p*q*r**3 > X: break
                    if A2*(p+1)*(q+1)*(r+1)*(r+3)**2 <= 2*pow2*p*q*r*(r+2)**2: break
                    for si in range(ri+1, len(primes)):
                        s = primes[si]; m = pow2*p*q*r*s
                        if m*(s+2) > X: break
                        if A2*(p+1)*(q+1)*(r+1)*(s+1)*(s+3) <= 2*m*(s+2): continue
                        sigm = A2*(p+1)*(q+1)*(r+1)*(s+1)
                        defm = 2*m - sigm
                        if defm <= 0: continue
                        tmax = min((sigm-1)//defm, X//m)
                        ti = bisect_right(primes, max(s, XLO//m))
                        while ti < len(primes) and primes[ti] <= tmax:
                            t = primes[ti]; ti += 1
                            n = m*t; Delta = sigm - t*defm; cand += 1
                            odd = [1]
                            for pr in (p,q,r,s,t): odd += [d*pr for d in odd]
                            divs = sorted((d*(1 << e) for d in odd
                                           for e in range(k+1)), reverse=True)
                            rem = Delta
                            for d in divs:
                                if d <= rem: rem -= d
                            if rem == 0: greedy_ok += 1; continue
                            take = rng.integers(0, 8, size=(len(divs), 512)) != 0
                            rems = np.full(512, Delta, dtype=np.int64)
                            for j, d in enumerate(divs):
                                can = take[j] & (d <= rems)
                                rems = rems - np.where(can, d, 0)
                            if (rems == 0).any(): greedy_ok += 1; continue
                            unresolved.append((n,k,p,q,r,s,t,Delta))
        print(f"k={k} cand={cand} unresolved={len(unresolved)}", flush=True)
        k += 1
    print(f"DONE X={X} XLO={XLO} cand={cand} greedy_ok={greedy_ok} unresolved={len(unresolved)}")
    for t in sorted(unresolved): print("UNRES", *t)

if __name__ == "__main__": main()
