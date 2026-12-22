"""Exact small-tree checks for Gaussian fluctuations at fixed levels of age-dependent recursive trees.

Use Python 3.9 or later, with no external packages. All probability calculations
use integers or fractions. These finite checks cannot establish any limit.
Run with python3 scripts/check_trees.py
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import accumulate, product
from math import factorial, lcm

N = 8
D = 3  # Test all pairs of levels 1, 2, 3 at each pair of times.
LEVELS = range(1, D + 1)
TIMES = range(1, N + 1)


def check_recursive(name, weight):
    # g is a common denominator for all attachment probabilities. Lower-case
    # a, upper-case A, Q and B are stored as g times their actual values.
    w = [0] + [weight(k) for k in TIMES]
    W = list(accumulate(w))
    g = lcm(*W[1:])
    a = [0] + [g*w[k] // W[k] for k in TIMES]
    A = [0] + list(accumulate(a))
    C = max(F(k*a[k], g) for k in range(1, N))
    # K=C(2+log C). Use a rational LOWER bound from the atanh series.
    # Proving the checks with this smaller number implies them with K.
    x = (C-1)/(C+1)
    K = C*(2 + 2*sum(x**(2*r+1)/(2*r+1) for r in range(8)))
    assert sum(F(a[r], g)**2 for r in range(1, N)) <= 2*C
    Q = {(j, i): g*w[j-i] // W[j-1] for j in TIMES for i in range(1, j)}
    B = {(i, m): sum(Q[j, i] for j in range(i+1, m+1))
         for m in TIMES for i in range(1, m+1)}
    for (i, m), b in B.items():
        assert b <= A[m] and abs(b - A[m] + A[i]) <= K*g
    for j in range(2, N+1):
        assert sum(Q[j, i] for i in range(1, j)) == g

    # Coefficients of the martingale expansion. Constants follow directly
    # from the induction in the lemma on powers of the attachment matrix.
    beta = {}
    T = F(A[N], g)
    for m in TIMES:
        for i in range(1, m+1):
            beta[i, m, 0] = F(1)
        const = K
        for r in range(1, D+1):
            if r > 1:
                const += (K+1) / factorial(r-1)
            for i in range(1, m+1):
                val = sum((F(Q[j, i], g)*beta[j, m, r-1]
                           for j in range(i+1, m+1)), F(0))
                beta[i, m, r] = val
                assert 0 <= val <= F(A[m], g)**r
                target = F(A[m]-A[i], g)**r / factorial(r)
                assert abs(val-target) <= const*T**(r-1)

    size = N*D
    means = [0]*size
    second = [[0]*size for _ in range(size)]
    innovations = [[[0]*D for _ in range(D)] for _ in TIMES]
    last = [0]*N
    total = 0
    count = 0

    # Each complete parent list has probability prob / g**(N-1).
    for parents in product(*(range(1, j) for j in range(2, N+1))):
        count += 1
        H = [-1, 0]
        L = [1] + [0]*N
        S = [0]*(N+1)
        integral = [0]*(N+1)
        trajectory = [0]*D
        residuals = []
        prob = 1
        for j, i in enumerate(parents, 2):
            prob *= Q[j, i]
            delta = [0]*(N+1)
            for k in range(1, j):
                delta[H[k]+1] -= Q[j, k]
            for h in range(1, j+1):
                integral[h] += a[j-1]*L[h-1]
            H.append(H[i]+1)
            L[H[j]] += 1
            delta[H[j]] += g
            trajectory.extend(L[1:D+1])
            residuals.append(delta[1:D+1])
            for h in range(1, j+1):
                S[h] += delta[h]
                expected = sum(B[k, j] for k in range(1, j) if H[k] == h-1)
                assert g*L[h] == S[h] + expected
                error = expected - integral[h]
                assert abs(error) <= K*g*L[h-1]
                if h == 1:
                    assert error == 0
        total += prob
        last[H[-1]] += prob
        # Direct moments computed from observed counts on each tree.
        for u, x in enumerate(trajectory):
            if not x:
                continue
            means[u] += prob*x
            for v in range(u+1):
                second[u][v] += prob*x*trajectory[v]
        # Separately compute second moments of same-time innovations only.
        for j, row in enumerate(residuals, 2):
            for u, du in enumerate(row):
                for v, dv in enumerate(row):
                    innovations[j-1][u][v] += prob*du*dv
    assert count == factorial(N-1) and total == g**(N-1)
    means = [F(x, total) for x in means]
    mixed = {(j, l, v): F(innovations[j-1][l-1][v-1], total*g*g)
             for j in range(2, N+1) for l in LEVELS for v in LEVELS}
    for (j, l, v), x in mixed.items():
        if l == v == 1:
            assert x == F(a[j-1]*(g-a[j-1]), g*g)
        assert x >= 0 if l == v else x <= 0

    # Recover each two-time covariance from the martingale expansion.
    # This checks both orthogonality across times and the root term.
    def index(time, level):
        return (time-1)*D + level-1

    pairs = 0
    for u in range(size):
        m, h = u//D+1, u%D+1
        assert means[u] <= F(A[m], g)**h
        for v in range(u+1):
            p, k = v//D+1, v%D+1
            empirical = F(second[u][v], total) - means[u]*means[v]
            formula = F(0)
            for l in range(1, h+1):
                for r in range(1, k+1):
                    part = sum((beta[j, m, h-l]*beta[j, p, k-r]*mixed[j, l, r]
                                for j in range(2, min(m, p)+1)), F(0))
                    assert abs(part) <= T**(h+k-max(l, r))
                    formula += part
            assert empirical == formula
            if u == v and m >= 2:
                upper = sum(F(A[m], g)**(2*(h-l))*means[index(m, l)]
                            for l in range(1, h+1))
                assert 0 <= empirical <= upper <= h*F(A[m], g)**(2*h-1)
            pairs += 1
    # Check the two finite formulas for levels 1 and 2 independently of beta.
    alpha = {i: F(a[i-1], g) for i in range(2, N+1)}
    var = {i: x*(1-x) for i,x in alpha.items()}
    for n in range(2, N+1):
        cv, variance_two = F(0), F(0)
        for j in range(2, n+1):
            bcol = F(B[j, n], g)
            pi = sum((F(Q[j,i],g)*alpha[i] for i in range(2,j)), F(0))
            corr = sum((F(Q[j,i],g)**2*var[i] for i in range(2,j)), F(0))
            cv += bcol*var[j] - alpha[j]*pi
            variance_two += (bcol**2*var[j]-2*bcol*alpha[j]*pi+pi*(1-pi)-corr)
        l1, l2 = index(n,1), index(n,2)
        assert cv == F(second[l2][l1],total)-means[l2]*means[l1]
        assert variance_two == F(second[l2][l2],total)-means[l2]**2
    print(f"{name}: {count} parent lists, {pairs} time/level covariance pairs, finite formulas OK")
    return [F(x, total) for x in last]


@lru_cache(None)
def split(n, i):
    return F(n, 2*i*(n-i)) / sum(F(1, k) for k in range(1, n))


@lru_cache(None)
def trees(n):
    """Enumerate ordered shapes, retaining multiplicities of depth sequences."""
    if n == 1:
        return [((0,), F(1))]
    return [(tuple(h+1 for h in left+right), split(n, i)*p*r)
            for i in range(1, n)
            for left, p in trees(i)
            for right, r in trees(n-i)]


def check_leaves(harmonic_law):
    M, V, S = {}, {}, {}
    shapes = 0
    for n in range(1, 11):
        law = trees(n)
        shapes += len(law)
        assert sum(p for _, p in law) == 1
        if n == N:
            uniform = [sum(p*depths.count(h)/n for depths, p in law)
                       for h in range(n)]
            assert uniform == harmonic_law
            print(f"Uniform leaf and inverse-age insertion depths agree at n={n}"
                  f" ({len(law)} ordered shapes).")
        for h in range(11):
            M[n, h] = sum(p*sum(d <= h for d in depths) for depths, p in law)
            V[n, h] = sum(p for depths, p in law if min(depths) <= h)
            S[n, h] = sum(p for depths, p in law
                          if min(depths) == h and depths.count(h) == 1)
            multiple = sum(p for depths, p in law if sum(d <= h for d in depths) >= 2)
            assert multiple <= M[n, h] - V[n, h]
            if h == 1:
                assert M[n, h] - V[n, h] == int(n == 2)
            if h >= 1 and n >= 2:
                mean = 2*sum(split(n, i)*M[i, h-1] for i in range(1, n))
                excess = sum(split(n, i)*(2*(M[i, h-1] - V[i, h-1])
                             + V[i, h-1]*V[n-i, h-1]) for i in range(1, n))
                single = 2*sum(split(n, i)*S[i, h-1]*(1-V[n-i, h-1])
                               for i in range(1, n))
                assert S[n, h] == single
                assert M[n, h] == mean
                assert M[n, h] - V[n, h] == excess
                both = sum(split(n,i)*V[i,h-1]*V[n-i,h-1] for i in range(1,n))
                linear_v = 2*sum(split(n,i)*V[i,h-1] for i in range(1,n))
                linear_f = 2*sum(split(n,i)*(V[i,h-1]-S[i,h-1]) for i in range(1,n))
                assert V[n,h] == linear_v-both
                assert abs(V[n,h]-S[n,h]-linear_f) <= both
                harmonic = sum(F(1,k) for k in range(1,n))
                assert harmonic*both == sum(V[i,h-1]*V[n-i,h-1]/i for i in range(1,n))
    print(f"Shallow-leaf mean, excess and uniqueness: {shapes} shapes for n=1,...,10,"
          " depth bounds h=0,...,10 OK.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that Python checks assertions.")
    check_recursive("Uniform", lambda k: 1)
    check_recursive("Linear", lambda k: k)
    check_recursive("Alternating", lambda k: 1 + k % 2)
    check_recursive("Fifth power", lambda k: k**5)
    check_recursive("Geometric", lambda k: 2**k)
    common = lcm(*TIMES)
    harmonic = check_recursive("Inverse age", lambda k: common // k)
    check_leaves(harmonic)
    print("All finite identities and inequalities tested above passed.")
