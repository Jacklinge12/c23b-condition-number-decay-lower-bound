# C23b: decay exponent of kappa(n) - 1 for +-1 matrices, new lower bound 5/23

> **Status (review of 5 Dec 2026, coordinating session):** proof read line by line; [AJM2025] now has a v2 (18 Aug 2026), which still states 17/92. No better lower bound found. Not yet submitted anywhere.

## Problem

Tao's optimization-constants list, entry 23b ("Rate at which kappa(n) approaches 1"),
page `constants/23b.md` of github.com/teorth/optimizationproblems (read at commit f5ef660,
5 Dec 2026 16:43 UTC; the page last changed in c767b97).

    kappa(n) = min over A in {+-1}^(n x n) of sigma_max(A)/sigma_min(A),
    C23b     = largest alpha with kappa(n) = 1 + f(n)/n^alpha for some subpolynomial f

(Problem 11 of Alexeev, Jasper and Mixon, arXiv:2511.14653).

| | value | source |
|---|---|---|
| listed lower bound | 17/92 = 0.1847826... | [AJM2025], Theorem 1 and Problem 11 |
| listed upper bound | 1/2 | [Pat2026] (odd n) |
| **new lower bound** | **5/23 = 0.2173913...** | this folder, `PROOF.md` |

Precisely: kappa(n) <= 1 + 85.32 n^(-5/23) (ln n)^(3/4) for every n >= 10^14, so
f(n) = (kappa(n) - 1) n^(5/23) = O((ln n)^(3/4)) is subpolynomial and C23b >= 5/23.
This closes 3/92 of the gap: 17/92 <= C23b <= 1/2 becomes 5/23 <= C23b <= 1/2.

Checked 5 Dec 2026, 16:47 UTC: the repository at commit f5ef660 still lists 17/92, and
GitHub search shows 3 open pull requests (#531 on 71a, #554 on 22a, #555 on page checks),
none about 23b; the only pull request that mentions 23b is #226 (closed, the 1/2 upper bound).
No open issue mentions 23b. The arXiv page of [AJM2025] shows only v1, and a 2026 survey of
Hadamard constructions (arXiv:2610.27175, Section 5.5) still quotes alpha < 17/92.

## Method in one paragraph

[AJM2025] take a Hadamard matrix of order m = n + k (k = O(n^(3/23)) by Du and Jiang), turn
it into an orthogonal n x n matrix M = D + C (I - A)^(-1) B with entries at most 1/(sqrt(m) - k),
and round M/||M||_max randomly to +-1, controlling the error by matrix Bernstein. The new step is
a diagonal sign matrix T in the feedback: M_T = D + C T (I - A T)^(-1) B is still orthogonal
(Lemma 2 in `PROOF.md`), and its entries are D_ij + s_ij/m + O(k^2/m^(3/2)) where
s_ij = sum_l tau_l H(k+i, l) H(l, k+j). With T = I some s_ij equal k; with random signs
Hoeffding and a union bound give max |s_ij| <= sqrt(6 k ln n). That lowers
||M||_max sqrt(m) - 1 from about k/sqrt(m) to about sqrt(k ln n / m), the Bernstein variance
from about k sqrt(m) to about sqrt(k m ln n), and the final error from n^(-17/92) to
n^(-5/23) (ln n)^(3/4). The Hadamard conjecture would still give only 1/4 with this method.

## Files

| file | what it checks | runtime |
|---|---|---|
| `PROOF.md` | the full written proof (sha256 326a9295...b91a) | |
| `gap_check.py` | Lemma 1 (Hadamard order in [n, n + 2^11 n^(3/23))) in exact integers, all n <= 10^7 and 20,351 random/boundary n up to 2^4000 | 20 s |
| `check_construction.py` | Lemma 2 (orthogonality of M_T) and bound (1), numerically, Sylvester 2048 and Paley 2040, T = I vs random signs | 5 s |
| `exact_check.py` | Lemma 2 and bound (1) in exact rational arithmetic (Sylvester orders 64, 256, 1024) | 15 s |
| `check_scaling.py` | Step 3-4 at order 8192: T = I gives max |s_ij| = k, random signs stay under the Hoeffding level | 5 s |
| `bound_check.py` | Steps 6-7: exponent arithmetic in exact fractions; explicit constant 85.32 for n >= 10^14; 260-digit evaluation of the full chain at 401 n up to 10^414; local exponents tend to 5/23 (ours) and 17/92 (AJM chain) | 5 s |
| `end_to_end.py` | the whole construction at order 2048 (illustration only: the theorem needs n beyond about 10^14) | 1 min |
| `output_*.txt` | output of each script on 5 Dec 2026 (Python 3.13, numpy 2.5.3, mpmath 1.4.1) | |

The rows with k = 32 in `check_construction.py` lie outside condition (*) of the proof
(k <= sqrt(m)/2) and are there only for comparison. In `end_to_end.py`, at order 2048 with
k = 32 the median condition number of the rounded matrix drops from 5582 (T = I) to 11.1
(random signs).

Independent checks: every step of the written proof has a separate computer check (above);
the gap lemma is proved by hand and re-checked in exact integers; the final bound is derived
by hand in closed form and re-checked by evaluating the unsimplified chain at high precision.
I have not had a second person or a proof assistant read the proof.

## Credits and licences

* Framework (dilation of a Hadamard matrix, random rounding, matrix Bernstein, Problem 11):
  B. Alexeev, J. Jasper, D. G. Mixon, Asymptotically optimal approximate Hadamard matrices,
  arXiv:2511.14653 (2025). Cited, not copied; arXiv licence.
* Hadamard orders 2^t q: C. Du, Y. Jiang, arXiv:2401.15381 (2024).
* Matrix Bernstein: J. A. Tropp, An Introduction to Matrix Concentration Inequalities (2015), Thm 6.1.1.
* Hoeffding's inequality (1963). Flat orthogonal matrices: P. Jaming, M. Matolcsi, arXiv:1505.03668.
* New step (random sign feedback T), proof write-up and all scripts: Claude (Anthropic), worker 3
  of Jack's team, 5 Dec 2026. Scripts are new code, free to reuse with the repository's licence.
* Problem page: teorth/optimizationproblems (Terence Tao and contributors).

Nothing in this folder has been posted or submitted anywhere.
