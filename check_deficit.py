#!/usr/bin/env python3
"""Check the examples in the note on the Erdos-Lacampagne-Selfridge deficit.  Python 3 standard library.

f(N, k) = number of integers in (N - k, N] that have a prime factor greater than k   (N >= 2k)
deficit(N, k) = pi(2k) - pi(k) - f(N, k)

f is computed from the definition: an integer m in (N - k, N] counts iff m / (its k-smooth part) > 1,
where the k-smooth part is removed by dividing out every prime <= k.  For the two large examples that
would need all primes up to 1.15e9, so there the equivalent description for N < 3k is used (m counts
iff m is prime, or m = 2p with p prime and p > k) with a deterministic Miller-Rabin test, after the
equivalence has been confirmed against the definition for all small cases.
"""
from math import isqrt


def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):      # deterministic below 3.18e23
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def f_definition(N, k):
    """straight from the definition (small k only)"""
    primes = [p for p in range(2, k + 1) if is_prime(p)]
    count = 0
    for m in range(N - k + 1, N + 1):
        x = m
        for p in primes:
            while x % p == 0:
                x //= p
        count += x > 1
    return count


def f_fast(N, k):
    """valid for 2k <= N < 3k: the counted integers are the primes in (N-k, N] and the numbers 2p, p prime, p > k"""
    assert 2 * k <= N < 3 * k
    return sum(1 for m in range(N - k + 1, N + 1) if is_prime(m) or (m % 2 == 0 and m // 2 > k and is_prime(m // 2)))


def pi_interval(a, b):
    return sum(1 for m in range(a + 1, b + 1) if is_prime(m))


def deficit_identity(N, k):
    """for 2k <= N < 3k: deficit = #primes in (N/2, N-k] - #primes in (2k, N]"""
    return pi_interval(N // 2, N - k) - pi_interval(2 * k, N)


def sieve(n):
    """bytearray s with s[m] = 1 iff m is prime, 0 <= m <= n"""
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return s


if __name__ == "__main__":
    ok = True
    # 1. the fast description agrees with the definition
    for k in range(2, 61):
        for N in range(2 * k, 3 * k):
            if f_definition(N, k) != f_fast(N, k):
                ok = False
    print("fast count = definition for all 2 <= k <= 60, 2k <= N < 3k:", ok)
    # 2. small examples
    for N, k in ((20, 10), (21, 10), (213, 100)):
        base = pi_interval(k, 2 * k)
        f = f_definition(N, k)
        print("N=%d k=%d: pi(2k)-pi(k)=%d, f=%d, deficit=%d (identity gives %d)" % (N, k, base, f, base - f, deficit_identity(N, k)))
        ok &= base - f == deficit_identity(N, k)
    # 3. the example of the note: k = 3810630, N = 2k + 138
    k, N = 3810630, 7621398
    H = (N - 2 * k) // 2
    lo = [m - k for m in range(k + H + 1, k + 2 * H + 1) if is_prime(m)]
    hi = [m for m in range(2 * k + 1, N + 1) if is_prime(m)]
    print("k=%d N=%d H=%d: primes at k + %s; primes in (2k, N]: %s; deficit = %d" % (k, N, H, lo, hi, len(lo) - len(hi)))
    ok &= len(lo) - len(hi) == 10 and deficit_identity(N, k) == 10
    s = sieve(N)                                    # the same example with a sieve instead of Miller-Rabin
    base = sum(s[k + 1:2 * k + 1])                  # pi(2k) - pi(k)
    f = sum(s[N - k + 1:N + 1]) + sum(s[k + 1:N // 2 + 1])   # primes in (N-k, N] and 2p with k < p <= N/2
    print("   with a sieve: pi(2k)-pi(k)=%d, f(N,k)=%d, deficit=%d" % (base, f, base - f))
    ok &= (base, f) == (245214, 245204)
    # 4. the prime gap of length 320 after 2300942549: N = p' - 1, 2k = p + 1
    p, p2 = 2300942549, 2300942869
    ok &= is_prime(p) and is_prime(p2) and not any(is_prime(m) for m in range(p + 1, p2))
    k, N = (p + 1) // 2, p2 - 1
    lo = [m for m in range(N // 2 + 1, N - k + 1) if is_prime(m)]
    print("gap 320: k=%d N=%d: primes in (N/2, N-k]: %s; primes in (2k, N]: %d; deficit = %d"
          % (k, N, [m - 1150471000 for m in lo], pi_interval(2 * k, N), deficit_identity(N, k)))
    ok &= deficit_identity(N, k) == 7
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
