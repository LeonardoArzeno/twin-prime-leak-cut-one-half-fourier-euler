"""
Test the partial-transpose operator B_Y on V_0 = [M, 2M] x [N, 2N]
for the Lichtman / Chowla / Twin-Prime determinant bilinear form:
    b * m * n - a * r * s = h * (a - b)   <=>   (mn + h)/a = (rs + h)/b
with a, b in [Y, 2Y], gcd(a, b) = 1.

Compare:
  1. Original matrix P((m, n), (r, s)): block-diagonal cliques of size ~Y -> lambda_max ~ Y.
  2. Partial transpose B_Y((m, s), (r, n)): degree ~Y on X vertices!
     Check its top singular values AFTER projecting out low-q major-arc modes!
"""
import math
import numpy as np
from math import gcd

def build_B_Y(M, N, Y_lo, Y_hi, h=2, primes_only=False):
    ms = list(range(M, 2 * M))
    ns = list(range(N, 2 * N))
    X = len(ms) * len(ns)
    # Vertex index: (i, j) -> i * len(ns) + j, representing (m, s)
    B = np.zeros((X, X), dtype=np.float64)

    def is_prime(k):
        if k < 2: return False
        for d in range(2, int(k**0.5) + 1):
            if k % d == 0: return False
        return True

    if primes_only:
        A_set = set(a for a in range(Y_lo, Y_hi + 1) if is_prime(a))
    else:
        A_set = set(range(Y_lo, Y_hi + 1))

    # Build via q: for each q, find all (m, n, a) with mn + h = a * q, a in A_set
    max_val = (2 * M - 1) * (2 * N - 1) + h
    min_val = M * N + h
    q_min = max(1, min_val // Y_hi)
    q_max = max_val // Y_lo + 1

    # Map val = mn + h -> list of (i_m, j_n)
    val_to_pairs = {}
    for im, m in enumerate(ms):
        for jn, n in enumerate(ns):
            v = m * n + h
            val_to_pairs.setdefault(v, []).append((im, jn))

    edge_count = 0
    for q in range(q_min, q_max + 1):
        hits = []
        for a in A_set:
            v = a * q
            if v in val_to_pairs:
                for (im, jn) in val_to_pairs[v]:
                    hits.append((a, im, jn))
        for idx1 in range(len(hits)):
            a1, im, jn = hits[idx1]
            for idx2 in range(len(hits)):
                a2, ir, js = hits[idx2]
                if gcd(a1, a2) == 1:
                    # In B_Y: vertex1 = (m, s), vertex2 = (r, n)
                    u = im * len(ns) + js
                    v = ir * len(ns) + jn
                    B[u, v] += 1.0
                    edge_count += 1
    return B, ms, ns, edge_count

def analyze_B_Y(M, N, Y_lo, Y_hi, h=2, primes_only=False):
    B, ms, ns, edges = build_B_Y(M, N, Y_lo, Y_hi, h=h, primes_only=primes_only)
    X = B.shape[0]
    avg_deg = edges / X

    # Singular values of raw B
    s_raw = np.linalg.svd(B, compute_uv=False)

    # Project out the top-1 constant mode (q=1 major arc) and also check mod 2, 3, 4, 6 modes!
    # Build major-arc subspace: indicator functions of (m mod q, s mod q) for q <= 6
    basis_vecs = []
    # Constant vector
    basis_vecs.append(np.ones(X))
    # Smooth rank-1 slope/size modes: m^a * s^b for a, b in {0, 1, 2}
    for a in range(3):
        for b in range(3):
            if a == 0 and b == 0: continue
            v = np.array([(m / M)**a * (s / N)**b for m in ms for s in ns], dtype=np.float64)
            basis_vecs.append(v)
    # Residue modes mod q for q in [2, 3, 4, 5, 6]
    for q in [2, 3, 4, 5]:
        for r1 in range(q):
            for r2 in range(q):
                v = np.array([1.0 if (m % q == r1 and s % q == r2) else 0.0 for m in ms for s in ns])
                basis_vecs.append(v)

    Q_mat, _ = np.linalg.qr(np.column_stack(basis_vecs))
    # Keep only linearly independent columns
    # Recompute SVD of Q_mat to get exact orthonormal basis
    U_b, S_b, _ = np.linalg.svd(np.column_stack(basis_vecs), full_matrices=False)
    U_maj = U_b[:, S_b > 1e-9]
    P_perp = np.eye(X) - U_maj @ U_maj.T
    B_min = P_perp @ B @ P_perp
    s_min = np.linalg.svd(B_min, compute_uv=False)

    # Also test specifically on rough Mobius / arbitrary vector f(m, s) = mu(m) * (-1)^s or random +-1
    # Check ratio s_min[0] / avg_deg and s_min[0] / sqrt(avg_deg)
    mode = "primes" if primes_only else "all_int"
    print(f"M={M:2d}, N={N:2d}, X={X:4d}, Y=[{Y_lo:2d},{Y_hi:2d}] ({mode:7s}) | "
          f"avg_deg={avg_deg:6.2f} | "
          f"s_raw[0..2]={s_raw[0]:6.2f},{s_raw[1]:6.2f},{s_raw[2]:6.2f} | "
          f"s_min[0..2]={s_min[0]:6.2f},{s_min[1]:6.2f},{s_min[2]:6.2f} | "
          f"s_min[0]/deg={s_min[0]/max(avg_deg,1e-9):.3f} | "
          f"s_min[0]/sqrt(deg)={s_min[0]/max(avg_deg**0.5,1e-9):.3f}")

    # Inspect the top singular vector of B_min!
    U, S, Vt = np.linalg.svd(B_min)
    u0 = U[:, 0].reshape(len(ms), len(ns))
    v0 = Vt[0, :].reshape(len(ms), len(ns))
    # Check if u0 is localized (e.g. near diagonal or specific m/s) or delocalized!
    ipr = np.sum(u0**4)  # Inverse participation ratio (1/X = flat, 1 = delta)
    # Check correlation with m, s, or m/s
    sv_u0 = np.linalg.svd(u0, compute_uv=False)
    rank1_frac = sv_u0[0]**2 / np.sum(sv_u0**2)
    print(f"   Top singular vec of B_min: IPR={ipr:.4f} (flat={1/X:.4f}), rank-1 (separable m*s) energy={rank1_frac:.3f}")

if __name__ == "__main__":
    print("=== SPECTRUM OF PARTIAL-TRANSPOSE OPERATOR B_Y ===")
    for (M, N, Y1, Y2) in [
        (16, 16, 5, 10),
        (20, 20, 8, 16),
        (25, 25, 10, 20),
        (25, 25, 20, 40),
        (25, 25, 40, 80),
        (30, 30, 15, 30),
        (30, 30, 30, 60),
    ]:
        analyze_B_Y(M, N, Y1, Y2, h=2, primes_only=False)
    print("\n=== PRIMES ONLY IN A_set ===")
    for (M, N, Y1, Y2) in [
        (25, 25, 10, 40),
        (30, 30, 10, 60),
        (30, 30, 20, 100),
    ]:
        analyze_B_Y(M, N, Y1, Y2, h=2, primes_only=True)
