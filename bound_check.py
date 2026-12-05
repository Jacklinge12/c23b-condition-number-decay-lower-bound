#!/usr/bin/env python3
"""Numerical and exact checks of the bound chain in the C23b proof.

Notation (see PROOF.md).  n = target order, m = n + k a Hadamard order with
0 <= k < K n^(3/23), K = 2048 (gap lemma, gap_check.py).  For a sign vector tau
chosen by Hoeffding + union bound, the orthogonal matrix M_T satisfies
    max |M_ij| = u <= (1 + beta)/sqrt(m),   beta = sqrt(6 k ln n / m) + 2 k^2 / m.
Random rounding + matrix Bernstein (Tropp, Thm 6.1.1) then gives a +-1 matrix X with
    kappa(X) <= (1 + ue)/(1 - ue),
    ue <= u*( sqrt(2 v ln 2n) + (2/3) ln 2n ),   v = n - u^-2 <= 2 m beta,
       <= (1 + beta) * ( 2 sqrt(beta ln 2n) + (2/3) ln(2n)/sqrt(m) ).

This script
  1. checks the exponent arithmetic with exact fractions;
  2. derives an explicit constant C and threshold N1 with
         kappa(n) - 1 <= C * n^(-5/23) * (ln n)^(3/4)   for all n >= N1,
     using the monotone factorisation in PROOF.md (each factor is checked to be
     decreasing past its stated threshold);
  3. evaluates the unsimplified chain at many n in [N1, 10^400] with 260-digit
     arithmetic and checks it against C n^(-5/23) (ln n)^(3/4);
  4. evaluates the same chain for the original AJM rounding (T = I, u <= 1/(sqrt m - k))
     and prints the local decay exponents of both, which tend to 17/92 and 5/23.
"""
from fractions import Fraction as F
import mpmath as mp

mp.mp.dps = 260   # enough that beta ~ n^(-10/23) is resolved up to n = 10^414
K = mp.mpf(2048)

# ---------------------------------------------------------------- 1. exponents
g = F(3, 23)                       # gap exponent: k = O(n^g)
e_b1 = (g - 1) / 2                 # sqrt(k ln n / m)  ~ n^e_b1
e_b2 = 2 * g - 1                   # k^2 / m           ~ n^e_b2
e_ue = e_b1 / 2                    # sqrt(beta ln n)   ~ n^e_ue
e_ajm = F(1, 4) - g / 2            # AJM: alpha = 1/4 - g/2
assert e_b1 == F(-10, 23) and e_b2 == F(-17, 23) and e_b2 < e_b1
assert e_ue == F(-5, 23) and -e_ue == (1 - g) / 4
assert F(-1, 2) < e_ue             # the (2/3) ln(2n)/sqrt(m) term is of lower order
assert e_ajm == F(17, 92)
assert F(5, 23) - F(17, 92) == F(3, 92) > 0
assert F(5, 23) < F(1, 2)          # consistent with the listed upper bound 1/2 [Pat2026]
print("exponents: beta ~ n^-10/23 (second term n^-17/23), ue ~ n^-5/23 (ln n)^3/4;"
      " 5/23 - 17/92 = 3/92 > 0  OK")

# ------------------------------------------------- 2. explicit constant C, N1
# Write L = ln n.  With k < K n^(3/23) and m >= n:
#   beta <= b(n) = sqrt(6K) L^(1/2) n^(-10/23) * (1 + rho(n)),
#   rho(n) = 2K^2 n^(-7/23) / (sqrt(6K) L^(1/2))
#   ue   <= n^(-5/23) L^(3/4) * G(n),
#   G(n) = (1 + b) * [ 2 (6K)^(1/4) sqrt(1+rho) sqrt(1 + ln2/L)
#                       + (2/3) (1 + ln2/L) L^(1/4) n^(-13/46) ]
# Monotonicity: L^(1/2) n^(-10/23) decreases for L > 23/20; rho decreases;
# L^(1/4) n^(-13/46) decreases for L > 23/26; n^(-5/23) L^(3/4) decreases for
# L > 69/20.  So for n >= N1 >= e^(69/20) the bound ueB(n) = n^(-5/23) L^(3/4) G(n)
# is decreasing, and
#   kappa(n) - 1 <= 2 ue / (1 - ue) <= [2 G(N1) / (1 - ueB(N1))] n^(-5/23) L^(3/4).
def rho(n):
    L = mp.log(n)
    return 2 * K**2 * mp.power(n, mp.mpf(-7) / 23) / (mp.sqrt(6 * K) * mp.sqrt(L))

def bfun(n):
    L = mp.log(n)
    return mp.sqrt(6 * K) * mp.sqrt(L) * mp.power(n, mp.mpf(-10) / 23) * (1 + rho(n))

def G(n):
    L = mp.log(n)
    return (1 + bfun(n)) * (2 * mp.power(6 * K, mp.mpf(1) / 4) * mp.sqrt(1 + rho(n)) * mp.sqrt(1 + mp.log(2) / L)
                            + mp.mpf(2) / 3 * (1 + mp.log(2) / L) * mp.power(L, mp.mpf(1) / 4) * mp.power(n, mp.mpf(-13) / 46))

def ueB(n):
    return mp.power(n, mp.mpf(-5) / 23) * mp.power(mp.log(n), mp.mpf(3) / 4) * G(n)

# threshold for k < K n^(3/23) <= sqrt(n)/2  (so ||A|| <= 1/2):  n^(17/46) >= 2K
N0 = mp.ceil(mp.power(2 * K, mp.mpf(46) / 17))
# pick N1 = first power of 10 above N0 with ueB(N1) <= 1/2
N1 = mp.mpf(10) ** int(mp.ceil(mp.log10(N0)))
while ueB(N1) > mp.mpf(1) / 2:
    N1 *= 10
assert mp.log(N1) > mp.mpf(69) / 20 and N1 >= N0 and N1 >= 6430
C = 2 * G(N1) / (1 - ueB(N1))
print(f"N0 (k <= sqrt(n)/2) = {mp.nstr(N0, 6)};  N1 = 10^{int(mp.log10(N1))} with ueB(N1) = {mp.nstr(ueB(N1), 6)}")
print(f"explicit constant: kappa(n) - 1 <= {mp.nstr(C, 8)} * n^(-5/23) (ln n)^(3/4) for all n >= N1")

# numerical sanity check of the monotonicity claims on a fine log grid
prev = None
for j in range(0, 4001):
    n = N1 * mp.power(10, mp.mpf(j) / 10)
    val = ueB(n)
    assert prev is None or val < prev, n
    prev = val
print("ueB(n) strictly decreasing on a 0.1-decade grid from N1 to N1*10^400: OK")

# ------------------------------- 3. unsimplified chain against the explicit form
def digits_for(n):
    # beta ~ n^(-10/23) and k/(m beta) must be resolved: about 0.45*log10(n) + 60 digits
    return max(260, int(mp.log10(n) * mp.mpf(0.45)) + 60)

def chain_ours(n):
    with mp.workdps(digits_for(n)):
        return +_chain_ours(n)

def chain_ajm(n):
    with mp.workdps(digits_for(n)):
        return +_chain_ajm(n)

def _chain_ours(n):
    k = K * mp.power(n, mp.mpf(3) / 23)        # worst case of k
    m = n + k
    beta = mp.sqrt(6 * k * mp.log(n) / m) + 2 * k**2 / m
    u = (1 + beta) / mp.sqrt(m)
    # v = n - 1/u^2, rewritten without cancellation: n - m/(1+beta)^2
    v = (n * (2 * beta + beta**2) - k) / (1 + beta)**2
    assert v <= 2 * m * beta
    e = mp.sqrt(2 * v * mp.log(2 * n)) + mp.mpf(2) / 3 * mp.log(2 * n)
    ue = u * e
    assert ue <= (1 + beta) * (2 * mp.sqrt(beta * mp.log(2 * n)) + mp.mpf(2) / 3 * mp.log(2 * n) / mp.sqrt(m))
    assert k / mp.sqrt(m) <= mp.mpf(1) / 2
    return 2 * ue / (1 - ue)

def _chain_ajm(n):
    k = K * mp.power(n, mp.mpf(3) / 23)
    m = n + k
    u = 1 / (mp.sqrt(m) - k)
    # v = n - 1/u^2 = n - (sqrt(m) - k)^2, rewritten without cancellation
    v = 2 * k * mp.sqrt(m) - k - k**2
    e = mp.sqrt(2 * v * mp.log(2 * n)) + mp.mpf(2) / 3 * mp.log(2 * n)
    ue = u * e
    return 2 * ue / (1 - ue) if ue < 1 else mp.inf

worst = mp.mpf(0)
for j in range(0, 401):
    n = N1 * mp.power(10, mp.mpf(j))
    d = chain_ours(n)
    ratio = d / (mp.power(n, mp.mpf(-5) / 23) * mp.power(mp.log(n), mp.mpf(3) / 4))
    assert ratio <= C, (n, ratio)
    worst = max(worst, ratio)
print(f"unsimplified chain <= C n^(-5/23)(ln n)^(3/4) at 401 points up to 10^{int(mp.log10(N1))+400}"
      f" (largest ratio {mp.nstr(worst, 6)} <= C = {mp.nstr(C, 6)}): OK")

# ------------------------------------------------ 4. local decay exponents
print("\n   n        kappa-1 (ours)   kappa-1 (AJM T=I)  local exp ours  local exp AJM")
for p in (20, 40, 80, 160, 320, 640, 1280, 2560):
    n = mp.mpf(10) ** p
    a1, a2 = chain_ours(n), chain_ours(n * 10)
    b1, b2 = chain_ajm(n), chain_ajm(n * 10)
    s1 = -mp.log10(a2 / a1)
    s2 = -mp.log10(b2 / b1) if b1 != mp.inf and b2 != mp.inf else mp.nan
    print(f"10^{p:<5} {mp.nstr(a1, 6):>15} {mp.nstr(b1, 6):>18} {mp.nstr(s1, 6):>15} {mp.nstr(s2, 6):>14}")
# local exponent of n^-a (ln n)^c is a - c/ln n -> a; check the limits at n = 10^20000
n = mp.mpf(10) ** 20000
s1 = -mp.log10(chain_ours(n * 10) / chain_ours(n))
s2 = -mp.log10(chain_ajm(n * 10) / chain_ajm(n))
print(f"at n = 10^20000: local exponents {mp.nstr(s1, 8)} (5/23 = {mp.nstr(mp.mpf(5)/23, 8)}),"
      f" {mp.nstr(s2, 8)} (17/92 = {mp.nstr(mp.mpf(17)/92, 8)})")
assert abs(s1 - mp.mpf(5) / 23) < 2e-4 and abs(s2 - mp.mpf(17) / 92) < 2e-4
print("local exponents converge to 5/23 (ours) and 17/92 (AJM): OK")
