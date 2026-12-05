# C23b >= 5/23: full proof

Notation. For a real matrix Y: ||Y|| is the spectral norm, ||Y||_F the Frobenius norm,
||Y||_max = max |Y_ij|. kappa(Y) = sigma_max(Y)/sigma_min(Y), and
kappa(n) = min over Y in {+-1}^{n x n} of kappa(Y). C23b is the largest alpha such that
kappa(n) = 1 + f(n)/n^alpha for some subpolynomial f (Problem 11 of [AJM2025]).

## Theorem

There is an absolute constant C such that for all sufficiently large n

    kappa(n) <= 1 + C * n^(-5/23) * (ln n)^(3/4).

Explicitly, C = 85.32 works for every n >= 10^14 (`bound_check.py`).

Consequently kappa(n) = 1 + f(n)/n^(5/23) with 0 <= f(n) <= C (ln n)^(3/4) for large n
(f is finite for every n, since nonsingular +-1 matrices exist in every order), so f is
subpolynomial and **C23b >= 5/23 = 0.2173913...**, improving the listed 17/92 = 0.1847826...
[AJM2025]. Since 5/23 = (1 - 3/23)/4, the gain comes entirely from Step 3-4 below: the
Hadamard-gap input (exponent 3/23 from Du and Jiang) is the same as in [AJM2025].

The proof follows the scheme of [AJM2025, Section 2] (dilate a nearby Hadamard matrix to an
orthogonal n x n matrix with small entries, then round it randomly to +-1 and control the error
with matrix Bernstein). The new ingredient is a random diagonal sign "feedback" T in the
dilation (Steps 2-4), which lowers the largest entry of the orthogonal matrix from
1/(sqrt(m) - k) to (1 + O(sqrt(k ln n / m)))/sqrt(m).

## Step 1. Gap lemma (Hadamard orders near n)

Du and Jiang [DJ2024] prove: for every odd q there is a Hadamard matrix of order 2^t q,
t = t(q) = 6 floor(log2(q)/40) + 10. Kronecker products with the 2 x 2 Hadamard matrix give
order 2^T q for every T >= t(q).

**Lemma 1.** For n >= 2 let T = ceil((3/23) log2 n + 9) and let m be the smallest odd multiple
of 2^T with m >= n. Then a Hadamard matrix of order m exists, and k := m - n < 2^11 n^(3/23).

Proof. Write m = 2^T q with q odd. Odd multiples of 2^T are 2^(T+1) apart, so
k = m - n < 2^(T+1), and q <= n/2^T + 2. Since T >= 10 for n >= 2, if q < 2^40 then
t(q) = 10 <= T. Otherwise n/2^T >= 2^40 - 2 >= 2, so q <= 2n/2^T, log2 q <= log2 n - T + 1, and

    t(q) <= (3/20) log2 q + 10 <= (3/20)(log2 n - T + 1) + 10.

So T >= t(q) holds as soon as (23/20) T >= (3/20) log2 n + 203/20, i.e.
T >= (3/23) log2 n + 203/23, which is true because 203/23 < 9. Finally
2^(T+1) < 2^((3/23) log2 n + 11) = 2^11 n^(3/23). QED

`gap_check.py` re-checks every claim of Lemma 1 in exact integer arithmetic for all
2 <= n <= 10^7 and for 20,351 random and boundary values of n up to 2^4000.

From now on K = 2^11 = 2048, n is large, m = n + k is the order from Lemma 1, and we assume

    k < K n^(3/23) <= sqrt(n)/2 <= sqrt(m)/2,            (*)

which holds for n >= (2K)^(46/17), about 5.95 * 10^9. (If k = 0, H itself gives kappa = 1.)

## Step 2. Dilation with sign feedback

Let H be Hadamard of order m and write

    U = H / sqrt(m) = [ A  B ]      A: k x k,  B: k x n,  C: n x k,  D: n x n.
                      [ C  D ]

**Lemma 2.** Let T be a k x k orthogonal matrix with I - AT invertible. Then

    M_T := D + C T (I - A T)^(-1) B

is an orthogonal n x n matrix. (T = I is Lemma 3 of [AJM2025].)

Proof. Fix y in R^n and put z = (I - AT)^(-1) B y and x = T z. Then A x + B y = AT z + B y = z, so

    U (x; y) = (z; w),   w = C x + D y = C T z + D y = M_T y.

U is orthogonal, so ||x||^2 + ||y||^2 = ||z||^2 + ||w||^2; and ||x|| = ||T z|| = ||z||. Hence
||M_T y|| = ||y|| for all y, and the square matrix M_T is orthogonal. QED

Under (*), every entry of A is +-1/sqrt(m), so ||A|| <= ||A||_F = k/sqrt(m) <= 1/2; for
orthogonal T also ||AT|| <= 1/2, so I - AT is invertible and ||(I - AT)^(-1)|| <= 2.

## Step 3. The entries of M_T

Take T = diag(tau_1, ..., tau_k) with tau_l in {+1, -1}. Using (I - AT)^(-1) = I + AT (I - AT)^(-1),

    M_T = D + C T B + C T A T (I - AT)^(-1) B.

Index the rows and columns of D by i, j = 1..n (rows/columns k+i, k+j of H). Then

* D_ij = H_(k+i, k+j) / sqrt(m), so |D_ij| = 1/sqrt(m);
* (C T B)_ij = s_ij / m with s_ij = sum_(l=1..k) tau_l H_(k+i, l) H_(l, k+j);
* the last term is c_i^T (T A T (I - AT)^(-1)) b_j with c_i the i-th row of C and b_j the j-th
  column of B, both of norm sqrt(k/m), so its absolute value is at most
  (k/m) * ||A|| * 2 <= 2 k^2 / m^(3/2).

Therefore

    ||M_T||_max <= (1/sqrt(m)) * ( 1 + max_ij |s_ij| / sqrt(m) + 2 k^2 / m ).      (1)

With T = I every s_ij is a sum of k terms +-1 and can equal k (it does in Sylvester and Paley
matrices, see `check_scaling.py`), which is how [AJM2025, Lemma 4] gets 1/(sqrt(m) - k).

## Step 4. Choosing the signs

For fixed (i, j), s_ij = sum_l eps_l tau_l with fixed eps_l = +-1. If tau_1..tau_k are independent
uniform signs, Hoeffding's inequality gives P(|s_ij| >= t) <= 2 exp(-t^2 / (2k)). With
t^2 = 2k ln(4 n^2) the union bound over the n^2 pairs gives P(max |s_ij| >= t) <= 1/2, so some
sign vector tau has

    max_ij |s_ij| < sqrt(2k ln(4n^2)) <= sqrt(6 k ln n)       (n >= 4).

Fix this tau and put M = M_T, u = ||M||_max. By (1),

    u <= (1 + beta) / sqrt(m),      beta := sqrt(6 k ln n / m) + 2 k^2 / m.     (2)

## Step 5. Random rounding ([AJM2025], proof of Theorem 1)

M is orthogonal and |M_ij|/u <= 1. Let X have independent entries in {+1, -1} with
E X_ij = M_ij / u, and Z = X - M/u. Then Z = sum_ij Z_ij e_i e_j^T is a sum of independent,
mean-zero matrices with ||Z_ij e_i e_j^T|| = |Z_ij| <= 2 = L. Since Var X_ij = 1 - M_ij^2/u^2 and
every row and column of M has unit norm,

    E Z Z^T = E Z^T Z = (n - 1/u^2) I,   so  v := n - 1/u^2.

The rectangular matrix Bernstein inequality [Tropp2015, Thm 6.1.1] gives

    E ||Z|| <= sqrt(2 v ln(2n)) + (2/3) ln(2n) =: e,

so some outcome X has ||Z|| <= e. All singular values of M/u equal 1/u, so by Weyl's inequality

    kappa(n) <= kappa(X) <= (1 + u e) / (1 - u e)      whenever u e < 1.      (3)

## Step 6. Bounding u e

From (2), 1/u^2 >= m/(1 + beta)^2 >= m (1 - 2 beta), so v <= n - m + 2 m beta = 2 m beta - k <= 2 m beta.
Hence

    u e <= ((1 + beta)/sqrt(m)) * ( sqrt(4 m beta ln(2n)) + (2/3) ln(2n) )
        =  (1 + beta) * ( 2 sqrt(beta ln(2n)) + (2/3) ln(2n) / sqrt(m) ).       (4)

## Step 7. Exponents

With k < K n^(3/23) and m >= n,

    beta <= sqrt(6K) (ln n)^(1/2) n^(-10/23) + 2 K^2 n^(-17/23) = O(n^(-10/23) (ln n)^(1/2)),

so 2 sqrt(beta ln 2n) = O(n^(-5/23) (ln n)^(3/4)), while (2/3) ln(2n)/sqrt(m) = O(n^(-1/2) ln n)
is smaller. Thus u e = O(n^(-5/23) (ln n)^(3/4)) -> 0, and (3) gives

    kappa(n) - 1 <= 2 u e / (1 - u e) = O(n^(-5/23) (ln n)^(3/4)).    QED

Explicit constant (`bound_check.py`). Writing L = ln n,
u e <= n^(-5/23) L^(3/4) G(n) with

    G(n) = (1 + b) [ 2 (6K)^(1/4) sqrt(1 + rho) sqrt(1 + ln2/L) + (2/3)(1 + ln2/L) L^(1/4) n^(-13/46) ],
    b = sqrt(6K) L^(1/2) n^(-10/23) (1 + rho),   rho = 2K^2 n^(-7/23) / (sqrt(6K) L^(1/2)).

Each factor is decreasing in n once L > 69/20, so for n >= N1 = 10^14 (where the bound on u e is
0.343) we get kappa(n) - 1 <= [2 G(N1) / (1 - 0.343)] n^(-5/23) L^(3/4) = 85.32 n^(-5/23) L^(3/4).
The script also evaluates the unsimplified chain (2)-(3) with 260-digit arithmetic at 401 values
of n from 10^14 to 10^414 and checks it against this explicit form.

## Remarks

1. **Comparison with [AJM2025].** With T = I one only has u <= 1/(sqrt(m) - k), so v is about
   2k sqrt(m) and u e is about (k/sqrt(m))^(1/2) = n^(-(1/2 - 3/23)/2) = n^(-17/92). With random
   signs v is about 2 m beta, about sqrt(k m ln n), and u e is about (k/m)^(1/4) = n^(-5/23).
   `bound_check.py` prints the local decay exponents of both chains; they tend to 17/92 and 5/23.
2. **Limit of this method.** For any choice of T, sum_ij s_ij^2 = ||C~ T B~||_F^2 is about k m^2
   (C~, B~ the +-1 blocks of H), so max |s_ij| is at least about sqrt(k), u sqrt(m) - 1 is at least
   about sqrt(k/m), and the method cannot pass (1 - g)/4 when Hadamard gaps are O(n^g).
   Under the Hadamard conjecture (g = 0) it still gives 1/4, as in [AJM2025]; the improvement is
   to the unconditional bound only.
3. **Flat orthogonal matrices.** In the notation of [AJM2025], u(n) (the least ||M||_max over
   n x n orthogonal M) satisfies u(n) <= (1 + O(n^(-10/23) (ln n)^(1/2)))/sqrt(n), compared with
   (1 + O(n^(-17/46)))/sqrt(n) from 1/(sqrt(n) - n^(3/23)). (Jaming and Matolcsi [JM2015] had asked
   whether u(n) = (1 + o(1))/sqrt(n).)

## References

* [AJM2025] B. Alexeev, J. Jasper, D. G. Mixon, Asymptotically optimal approximate Hadamard
  matrices, arXiv:2511.14653 (v1, 18 Nov 2025). Lemma 3, Lemma 4, Lemma 5, proof of Theorem 1,
  Problem 11.
* [DJ2024] C. Du, Y. Jiang, Golay complementary sequences of arbitrary length and asymptotic
  existence of Hadamard matrices, arXiv:2401.15381 (2024).
* [Tropp2015] J. A. Tropp, An Introduction to Matrix Concentration Inequalities, Found. Trends
  Mach. Learn. 8 (2015), Theorem 6.1.1.
* [JM2015] P. Jaming, M. Matolcsi, On the existence of flat orthogonal matrices,
  arXiv:1505.03668 (2015).
* Hoeffding's inequality (W. Hoeffding, JASA 1963).
