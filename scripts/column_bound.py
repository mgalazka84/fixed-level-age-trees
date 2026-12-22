"""Finite comparison for w(r)=r**5 in Lemma 2.1, with all pairs i <= m <= n."""
import math
import numpy as np


def column_bound(n=4000):
    r = np.arange(n, dtype=float)
    w = r**5
    W = w.cumsum()
    a = w[1:] / W[1:]
    c = max(a*r[1:])
    K = c*(2+math.log(c))
    A = np.r_[0., 0., a.cumsum()]
    children = np.zeros(n+1)
    peak, i_peak, m_peak = 0., 1, 1
    for m in range(2, n+1):
        children[1:m] += w[m-1:0:-1] / W[m-1]
        discrepancy = np.abs(children[1:m+1] - (A[m]-A[1:m+1]))
        j = discrepancy.argmax()
        if discrepancy[j] > peak:
            peak, i_peak, m_peak = discrepancy[j], j+1, m
    assert peak <= K
    print(f"n={n}, C_n={c:.9f}, K_n={K:.9f}")
    print(f"max |B_(i,m)-(A_m-A_i)| = {peak:.9f}, i={i_peak}, m={m_peak}")
    print(f"Bounds at C=6: new {6*(2+math.log(6)):.9f}, "
          f"intermediate {2+3*6+6*math.log(6):.9f}, original {1+2*6**2+6}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that Python checks assertions.")
    column_bound()
