#!/usr/bin/env python3
"""Least prime factor of binomial coefficients: check the list exceptions_bound13.csv
(pairs N, k with N >= 2k whose binomial coefficient C(N, k) has no prime factor <= max(N/k, 13)).

Three independent computations of the exponent of a prime p in C(N, k):
  * Legendre: v_p(N!) - v_p(k!) - v_p((N-k)!) with v_p(m!) = sum floor(m / p^i);
  * Kummer: the number of carries when k and N - k are added in base p;
  * for the pairs with k <= 60000: the binomial coefficient itself (math.comb) reduced mod p.
Python 3 standard library.   python check_lpf.py [file.csv]
"""
import csv
import sys
from math import comb

PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]


def vfact(m, p):
    s = 0
    while m:
        m //= p
        s += m
    return s


def v_legendre(N, k, p):
    return vfact(N, p) - vfact(k, p) - vfact(N - k, p)


def v_kummer(N, k, p):
    a, b, carry, c = k, N - k, 0, 0
    while a or b or carry:
        carry = 1 if a % p + b % p + carry >= p else 0
        c += carry
        a //= p
        b //= p
    return c


def lpf(N, k):
    for p in PRIMES:
        e1, e2 = v_legendre(N, k, p), v_kummer(N, k, p)
        assert e1 == e2, (N, k, p)
        if e1 > 0:
            return p
    raise ValueError("no prime factor up to 61")


if __name__ == "__main__":
    path = sys.argv[1] if len(sys.argv) > 1 else "exceptions_bound13.csv"
    rows = [(int(r["N"]), int(r["k"]), int(r["least_prime_factor"])) for r in csv.DictReader(open(path))]
    ok, exact = True, 0
    for N, k, l in rows:
        got = lpf(N, k)
        good = got == l and N >= 2 * k and l > 13 and l * k > N
        if k <= 60000:
            b = comb(N, k)
            good &= all(b % p != 0 for p in PRIMES if p < l) and b % l == 0
            exact += 1
        ok &= good
    print("%d pairs: least prime factor as listed, > 13 and > N/k, N >= 2k: %s (%d also checked with the exact binomial coefficient)"
          % (len(rows), ok, exact))
    big = sorted((l, N, k) for N, k, l in rows if l >= 19)
    print("least prime factor >= 19:", ", ".join("C(%d,%d): %d" % (N, k, l) for l, N, k in big))
    known = {(62, 6), (959, 56), (474, 66), (284, 28)}
    new = sorted((N, k, l) for N, k, l in rows if l > 17 and (N, k) not in known)
    print("exceptional with least prime factor > 17, not among the four of the 1993 paper:", new)
    ok &= new == [(57074, 22050, 23), (57075, 22050, 23), (57077, 22052, 19)]
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
