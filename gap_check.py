#!/usr/bin/env python3
"""Exact integer check of the gap lemma used for C23b.

Du and Jiang (arXiv:2401.15381) give a Hadamard matrix of order 2^t q for every
odd q, with t(q) = 6*floor(log2(q)/40) + 10.  Taking Kronecker products with the
2x2 Hadamard matrix gives order 2^T q for every T >= t(q).

Gap lemma.  For n >= 6430 put T = ceil((3/23) log2 n + 9) and let m be the
smallest odd multiple of 2^T with m >= n.  Then q = m / 2^T satisfies
T >= t(q), so a Hadamard matrix of order m exists, and
    k = m - n < 2^(T+1) <= 2^11 * n^(3/23).

This script checks every claim with exact integers:
  * T is the least integer with 2^(23T - 207) >= n^3   (i.e. 23T >= 3 log2 n + 207)
  * q odd, m = 2^T q >= n, m - n < 2^(T+1)
  * T >= t(q), with floor(log2 q / 40) = (bit_length(q) - 1) // 40
  * k^23 < 2^253 * n^3                               (i.e. k < 2^11 n^(3/23))
for every n in [6430, N_ALL] and for many random huge n.
"""
import random, sys

def T_of(n):
    # least integer T with 23T - 207 >= 3 log2 n, i.e. 2^(23T-207) >= n^3
    n3 = n ** 3
    T = max(0, (3 * n.bit_length() + 207) // 23 - 3)
    while T > 0 and (23 * (T - 1) - 207 < 0 or (1 << (23 * (T - 1) - 207)) >= n3):
        T -= 1
    while 23 * T - 207 < 0 or (1 << (23 * T - 207)) < n3:
        T += 1
    return T

def t_dj(q):
    return 6 * ((q.bit_length() - 1) // 40) + 10

def check(n):
    T = T_of(n)
    step = 1 << T
    # smallest odd multiple of 2^T that is >= n
    c = -(-n // step)
    if c % 2 == 0:
        c += 1
    m = c * step
    q = c
    assert q % 2 == 1 and m >= n
    k = m - n
    assert k < (1 << (T + 1)), (n, T, k)
    assert T >= t_dj(q), (n, T, q, t_dj(q))
    assert k ** 23 < (1 << 253) * n ** 3, (n, k)
    return T, q, k

def main():
    N_ALL = int(sys.argv[1]) if len(sys.argv) > 1 else 2_000_000
    worst = 0.0
    for n in range(6430, N_ALL + 1):
        T, q, k = check(n)
    print(f"all n in [6430, {N_ALL}]: OK")
    rng = random.Random(23)
    count = 0
    for bits in list(range(13, 4001, 7)):
        for _ in range(20):
            n = rng.getrandbits(bits) | (1 << (bits - 1))
            if n < 6430:
                continue
            T, q, k = check(n)
            count += 1
    # boundary cases: n just above / below powers of 2 and around threshold jumps of T
    for e in range(13, 3000):
        for n in ((1 << e) - 1, 1 << e, (1 << e) + 1):
            check(n); count += 1
    print(f"{count} random and boundary n up to 2^4000: OK")
    # the proof only needs large n; for the record, also try 2 <= n < 6430
    bad = [n for n in range(2, 6430) if not ok_quiet(n)]
    print(f"2 <= n < 6430: lemma fails for {len(bad)} values")

def ok_quiet(n):
    try:
        check(n); return True
    except AssertionError:
        return False

if __name__ == "__main__":
    main()
