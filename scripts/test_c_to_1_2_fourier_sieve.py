"""
RUTHLESS TEST of the c < 1/2 breakthrough (breaking c < alpha via Fourier decoupling + restricted Graham-Selberg):
1. Verify EXACT Fourier decoupling identity for g_{h_N}(a * q) when a | m has primes < Y!
2. Measure the EXACT scaling of the sifted second moment:
       M_2(A, Y, z0) = sum_{A < n <= 2A} Lambda(n) * |g_{h_N}(n+2)|^2 * 1_{(n+2, P(z0, Y)) = 1}
   where ALL primes in (z0, Y] are sifted out (modeling alpha < c < beta)!
   Compare against:
     - Prediction A (if Q_prime^(V)(Y) ~ (log Y)^2 / (log z0)):
         M_2 / A ~ ((log Y)^2 / log z0) * (log z0 / log Y) = log Y  (WAIT: CHECK THIS!!)
         -> NO! Wait: let's check BOTH (log Y)^2 / log z0 * (log z0 / log Y) = log Y vs (log Y)^2 / log z0 !!
     - Actually measure BOTH:
         (i) Q^(V)(Y) directly (the exact diagonalized quadratic form with primes in (z0, Y] removed),
         (ii) M_2(A, Y, z0) directly on shifted primes n + 2!
"""
import math
import numpy as np

def sieve_primes(n):
    is_p = bytearray([1]) * (n + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, int(n**0.5) + 1):
        if is_p[i]:
            is_p[i*i:n+1:i] = bytearray(len(is_p[i*i:n+1:i]))
    return is_p

def compute_mu(n):
    mu = [0] * (n + 1)
    mu[1] = 1
    primes = []
    is_comp = bytearray(n + 1)
    for i in range(2, n + 1):
        if not is_comp[i]:
            primes.append(i)
            mu[i] = -1
        for p in primes:
            if i * p > n:
                break
            is_comp[i * p] = 1
            if i % p == 0:
                mu[i * p] = 0
                break
            else:
                mu[i * p] = -mu[i]
    return mu

def smooth_chi(s):
    if s <= 0.5:
        return 1.0
    if s >= 1.0:
        return 0.0
    t = 2.0 * (s - 0.5)  # in [0, 1]
    return 1.0 - (3*t**2 - 2*t**3)  # C^1 smoothstep, or C^2 quintic:

def smooth_chi_c2(s):
    if s <= 0.5:
        return 1.0
    if s >= 1.0:
        return 0.0
    t = 2.0 * (s - 0.5)
    return 1.0 - (10*t**3 - 15*t**4 + 6*t**5)

def F_ext(u):
    # Compactly supported C^2 extension of u * chi(u) to u in [-0.5, 1.0]
    if u >= 1.0 or u <= -0.5:
        return 0.0
    if u >= 0.0:
        return u * smooth_chi_c2(u)
    # smoothly roll off to 0 on [-0.5, 0]
    t = -2.0 * u  # 0 at u=0, 1 at u=-0.5
    w = 1.0 - (10*t**3 - 15*t**4 + 6*t**5)
    return u * w

def test_fourier_decoupling():
    print("=== TEST 1: EXACT FOURIER DECOUPLING OF g_{h_N}(a * q) ===")
    Y = 120.0
    ell = math.log(Y)
    # Numerical Fourier transform of F_ext on [-0.5, 1.0]
    u_grid = np.linspace(-0.5, 1.0, 6001)
    du = u_grid[1] - u_grid[0]
    F_vals = np.array([F_ext(u) for u in u_grid])

    xi_grid = np.linspace(-30.0, 30.0, 1201)
    dxi = xi_grid[1] - xi_grid[0]
    # F_hat(xi) = int F(u) e(-xi u) du
    F_hat = np.array([np.sum(F_vals * np.exp(-2j * np.pi * xi * u_grid)) * du for xi in xi_grid])

    mu = compute_mu(20000)

    def g_h_direct(m):
        total = 0.0
        for d in range(1, int(m**0.5) + 1):
            if m % d == 0:
                for dd in (d, m // d) if d * d != m else (d,):
                    if dd < Y:
                        total += math.log(dd) * smooth_chi_c2(math.log(dd) / ell) * mu[m // dd]
        return total

    def g_h_fourier(a, q):
        # a squarefree, gcd(a, q) = 1
        # Find divisors d1 of a
        divs_a = [d for d in range(1, a + 1) if a % d == 0]
        divs_q = [d for d in range(1, q + 1) if q % d == 0]
        # Compute c_xi(q) = sum_{d2 | q} mu(q/d2) d2^{2pi i xi / ell}
        t_grid = 2.0 * np.pi * xi_grid / ell
        c_q = np.zeros_like(xi_grid, dtype=np.complex128)
        for d2 in divs_q:
            if mu[q // d2] != 0:
                c_q += mu[q // d2] * np.exp(1j * t_grid * math.log(d2))
        # Verify |c_q| <= tau(q)!
        max_cq = np.max(np.abs(c_q))
        assert max_cq <= len(divs_q) + 1e-9, f"|c_q|={max_cq} > tau(q)={len(divs_q)}"

        total = 0.0j
        for d1 in divs_a:
            if mu[a // d1] == 0:
                continue
            phase_a = np.exp(1j * t_grid * math.log(d1))
            val = ell * np.sum(F_hat * phase_a * c_q) * dxi
            total += mu[a // d1] * val
        return total.real

    max_err = 0.0
    tested = 0
    for a in [6, 15, 21, 35, 77, 105, 115]:  # a has prime factors BOTH < Y and products near Y!
        for q in range(1, 150):
            if math.gcd(a, q) == 1:
                v_dir = g_h_direct(a * q)
                v_fou = g_h_fourier(a, q)
                err = abs(v_dir - v_fou)
                if err > max_err:
                    max_err = err
                tested += 1
    print(f"Tested {tested} coprime pairs (a, q) with primes of a < Y={int(Y)}: max |direct - Fourier| = {max_err:.3e}")
    print(f"L1 norm int |F_hat(xi)| dxi = {np.sum(np.abs(F_hat)) * dxi:.4f}")
    assert max_err < 1e-3, "Fourier decoupling error too large!"
    print("PASS: Exact Fourier decoupling verified!\n")

def test_sifted_graham_selberg():
    print("=== TEST 2: EXACT SCALING OF Q^{(V)}(Y) AND M_2 ON SHIFTED PRIMES WHEN PRIMES IN (z0, Y] ARE SIFTED OUT ===")
    # Test on integers AND shifted primes!
    # For various z0 < Y, let P_V = {primes p in (z0, Y]}.
    # Compute:
    #   (1) Direct sum on shifted primes n in (A, 2A]:
    #         S_unsifted = sum Lambda(n) |g_{h_N}(n+2)|^2
    #         S_sifted   = sum Lambda(n) |g_{h_N}(n+2)|^2 * 1_{(n+2, P_V) = 1}
    #         S_E        = sum Lambda(n) * 1_{(n+2, P_V) = 1}
    #   (2) Check the EXACT ratio:
    #         R_cond := S_sifted / S_E  (conditional mean of |g_{h_N}(n+2)|^2 GIVEN (n+2, P_V) = 1!)
    #         Compare R_cond against:
    #           - log Y                      (old unsifted expectation)
    #           - (log Y)^2 / log z0         (our theoretical prediction Q^{(V)}(Y) ~ L^{2c - alpha}!!)
    A = 150000
    Nmax = 2 * A + 10
    is_p = sieve_primes(Nmax)
    mu = compute_mu(Nmax)

    # Precompute Lambda(n) for A < n <= 2A (just primes; prime powers are negligible O(sqrt(A)))
    primes_in_range = [n for n in range(A + 1, 2 * A + 1) if is_p[n]]
    log_p = [math.log(p) for p in primes_in_range]
    sum_Lambda = sum(log_p)

    # Precompute smallest/all prime factors of n+2? Faster: for each Y, compute g_h(m) for all m <= 2A+2 via divisor sieve!
    print(f"A = {A}, sum Lambda(n) = {sum_Lambda:.1f} (ratio to A = {sum_Lambda/A:.4f})")
    print(f"{'Y':>6s} {'z0':>5s} {'logY':>6s} {'logz0':>6s} | {'S_uns/(A*logY)':>14s} | {'S_E/A':>8s} | {'R_cond=S_sif/S_E':>16s} | {'R_cond/logY':>11s} | {'R_cond/((logY)^2/logz0)':>23s} | {'S_sif/(A*logY)':>14s}")
    print("-" * 125)

    for Y in [200, 1000, 5000, 20000]:
        ell = math.log(Y)
        # Compute g_h(m) for all m = p + 2 with p in primes_in_range
        # Even faster: sieve g_h over ALL m <= 2A + 2
        g_vals = np.zeros(Nmax + 1, dtype=np.float64)
        for k in range(2, Y):
            hk = math.log(k) * smooth_chi_c2(math.log(k) / ell)
            if hk == 0.0:
                continue
            for m in range(k, Nmax + 1, k):
                mq = mu[m // k]
                if mq != 0:
                    g_vals[m] += hk * mq

        # Evaluate unsifted
        S_uns = sum(lp * (g_vals[p + 2] ** 2) for p, lp in zip(primes_in_range, log_p))

        for z0 in [5, 13, 31, 80, 250]:
            if z0 >= Y:
                continue
            # Mark numbers divisible by any prime in (z0, Y]
            bad = bytearray(Nmax + 1)
            for q in range(z0 + 1, Y + 1):
                if is_p[q]:
                    bad[q:Nmax+1:q] = bytearray([1]) * len(bad[q:Nmax+1:q])

            S_E = 0.0
            S_sif = 0.0
            for p, lp in zip(primes_in_range, log_p):
                m = p + 2
                if not bad[m]:
                    S_E += lp
                    S_sif += lp * (g_vals[m] ** 2)

            R_cond = S_sif / S_E if S_E > 0 else 0.0
            log_z0 = math.log(z0)
            pred = (ell ** 2) / log_z0
            print(f"{Y:6d} {z0:5d} {ell:6.2f} {log_z0:6.2f} | {S_uns/(A*ell):14.4f} | {S_E/A:8.4f} | {R_cond:16.4f} | {R_cond/ell:11.4f} | {R_cond/pred:23.4f} | {S_sif/(A*ell):14.4f}")

if __name__ == "__main__":
    test_fourier_decoupling()
    test_sifted_graham_selberg()
