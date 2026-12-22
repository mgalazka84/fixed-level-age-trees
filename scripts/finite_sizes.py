"""Reproduce the finite-size examples and the data for Figure 2.

Run with Python 3.12, NumPy and SciPy. The default run evaluates
the depth-two split directly at sizes up to 50 million (about 0.6 GB RAM).
Pass --quick to run the smaller cross-checks without replacing final outputs.
All computations evaluate deterministic recursions.
"""
from pathlib import Path
from math import factorial, log, sqrt
import argparse
import csv
import numpy as np
from scipy.signal import fftconvolve

BASE = Path(__file__).resolve().parents[1] / "results"


def correlations(n, inverse_age):
    """Expand L(2) as root innovations weighted by B plus level-2 innovations."""
    w = np.zeros(n)
    w[1:] = 1 / np.arange(1, n) if inverse_age else 1.0
    W = np.cumsum(w)
    # Index i denotes vertex i, with alpha[i] = P(i has depth 1).
    alpha = np.zeros(n+1)
    alpha[2:] = w[1:] / W[1:]
    var = alpha*(1-alpha)
    b = np.zeros(n+1)
    p = np.zeros(n+1)
    innovation = np.zeros(n+1)
    for j in range(2, n+1):
        q = w[j-1:0:-1] / W[j-1]
        b[1:j] += q
        p[j] = q @ alpha[1:j]
        # The conditional success parameter is a sum of independent indicators.
        innovation[j] = p[j]*(1-p[j]) - (q*q) @ var[1:j]
    cov = b @ var - alpha @ p
    v2 = (b*b) @ var + innovation.sum() - 2*(b*alpha) @ p
    return float(alpha.sum()), float(cov / sqrt(var.sum()*v2))


def subexponential(n):
    w = np.exp(np.sqrt(np.arange(n, dtype=float)))
    w[0] = 0.
    W = w.cumsum()
    a = w[1:] / W[1:]
    # The unscaled sums have large dynamic range. Use separate dot products.
    p2 = np.array([np.sum(a[:m-1]*w[m-1:0:-1])/W[m] for m in range(2, n)])
    return float(2*p2.sum()/a.sum()**2)


def split_fft(n):
    """All leaf sizes at once. Arrays are indexed from 1, entry 0 is zero."""
    reciprocal = np.zeros(n+1)
    reciprocal[1:] = 1 / np.arange(1, n+1)
    harmonic = reciprocal.cumsum()
    def pair(x, y):
        return fftconvolve(x, y, mode='full')[:n+1].copy()
    def linear(x):
        return (np.cumsum(x*reciprocal)[1:-1] + pair(x, reciprocal)[2:]) / harmonic[1:n]
    # At height zero there is just the singleton tree.
    mean = np.zeros(n+1)
    mean[1] = 1.
    hit = mean.copy()
    unique = mean.copy()
    # unique[n] records the probability of one leaf within h edges, at depth h.
    for h in range(1, 5):
        mu = np.zeros(n+1)
        v = np.zeros(n+1)
        s = np.zeros(n+1)
        mu[1] = v[1] = 1.
        mu[2:] = linear(mean)
        v[2:] = linear(hit) - pair(hit*reciprocal, hit)[2:] / harmonic[1:n]
        cross = pair(unique*reciprocal, hit) + pair(hit*reciprocal, unique)
        s[2:] = linear(unique) - cross[2:] / harmonic[1:n]
        assert min(v[1:]) > -1e-10 and max(v) < 1+1e-10
        assert min(mu-v) >= -1.e-10 and min(v-s) >= -1.e-10 and min(s) >= -1.e-10
        mean, hit, unique = mu, v, s
        yield h, mean, hit, unique


def direct_small(n):
    """Double the left-child contribution by symmetry and enumerate all splits."""
    rows = np.zeros((5, 3, n+1))
    rows[:, :2, 1] = 1.
    rows[0, 2, 1] = 1.
    for h in range(1, 5):
        for j in range(2, n+1):
            size = np.arange(1, j, dtype=float)
            q = j/(2*np.sum(1/size)*size*(j-size))
            mu, v, s = rows[h-1,:,1:j]
            rows[h,:,j] = (2*(q@mu), q@(v+v[::-1]-v*v[::-1]),
                            2*(q@(s*(1-v[::-1]))))
    return rows


def level_two_data(sizes):
    """Direct symmetric root split. Only harmonic numbers are stored globally."""
    largest = max(sizes)
    block = 250000
    harmonic = np.zeros(largest+1)
    for start in range(1, largest+1, block):
        end = min(start+block, largest+1)
        harmonic[start:end] = harmonic[start-1]+np.cumsum(1/np.arange(start, end, dtype=float))
    def mean_one(idx):
        # The singleton and the two-leaf cherry are both handled explicitly.
        return idx/(np.maximum(idx-1, 1)*np.maximum(1, harmonic[idx-1]))
    a = 0.
    processed = 1
    for n in sorted(sizes):
        for start in range(processed, n, block):
            end = min(start+block, n)
            a += np.sum(1/(np.arange(start, end, dtype=float)*harmonic[start:end]))
        processed = n
        mu = v = 0.
        for start in range(1, n//2+1, block):
            end = min(start+block, n//2+1)
            i = np.arange(start, end)
            k = n-i
            mass = (1/i + 1/k) / harmonic[n-1]
            if i[-1]==k[-1]:
                mass[-1] *= 0.5
            m1, m2 = mean_one(i), mean_one(k)
            v1, v2 = np.minimum(m1, 1.), np.minimum(m2, 1.)
            mu += np.sum(mass*(m1+m2))
            v += np.sum(mass*(v1+v2-v1*v2))
        yield n, a, harmonic[n], mu, v, log(log(n))/log(n), (a+1.5)/harmonic[n]


def main(quick):
    reference = direct_small(200)
    for h, mu, v, s in split_fft(200):
        np.testing.assert_allclose(np.array([mu, v, s]),reference[h],rtol=0,atol=5e-14)
    print("All leaf statistics, direct recursion versus convolution through n=200, OK")
    for inverse in (False, True):
        size = 8000
        T, corr = correlations(size, inverse)
        print(f"n={size}, inverse_age={inverse}, A={T:.10f}, rho={corr:.10f}")
    for n in (500, 20000):
        print(f"n={n}, exp(sqrt(age)), 2M(2)/A^2={subexponential(n):.10f}")
    n = 20000 if quick else 2_000_000
    max_n = n if quick else 50_000_000
    sizes = {int(round(x)) for x in np.geomspace(100,max_n,101)} | {n, max_n, 1000, 10000}
    rows = list(level_two_data(sizes))
    for j, a, H, mu, v, first, second in rows:
        if j in (n, max_n):
            print(f"n={j}, A={a:.10f}, H={H:.10f}, m2={mu:.10f}, v2={v:.10f}")
            print(f"H*m2-A={H*mu-a:.9f}, H*v2-A={H*v-a:.9f}, b2={first:.9f}, "
                  f"corrected={second:.9f}, relative errors {first/v-1:.8f} and {second/v-1:.8f}")
    print("h, n, m_h, v_h, b_h, v_h/b_h, v_h/m_h, s_h/v_h")
    for h, mu, v, s in split_fft(n):
        if h == 2:
            for j, _, _, m2, v2, _, _ in rows:
                if j<=n:
                    assert abs(mu[j]-m2)<3e-11 and abs(v[j]-v2)<3e-11
            print("Two independent evaluations of the depth-two probabilities agree.")
        first=log(log(n))**(h-1)/(factorial(h-1)*log(n))
        print(h,n,*(f"{val:.10f}" for val in [mu[n],v[n],first,v[n]/first,v[n]/mu[n],s[n]/v[n]]))
    if not quick:
        with (BASE/'depth_two.csv').open('w',newline='') as f:
            writer=csv.writer(f,lineterminator='\n')
            writer.writerow(['n','A','H','m2','v2','b2','corrected'])
            writer.writerows(rows)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O so that Python checks assertions.")
    ap=argparse.ArgumentParser()
    ap.add_argument('--quick', action='store_true')
    main(ap.parse_args().quick)
