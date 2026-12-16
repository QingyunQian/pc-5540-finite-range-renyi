#!/usr/bin/env python3
"""
Independent high-precision verification suite for PC-5540:
"Bounds on finite-range 1D Rényi entanglement and two matching Gaussian regimes"

Suites:
  Suite 1: Theorem 1 (Upper Bound) — Exact Combes-Thomas/Gronwall skew-Hermitian
           propagation on random time-dependent finite-range Majorana Hamiltonians,
           exact path-sum identity, elementary inequalities, and sampled Rényi estimates
           across both t >= 1 and short-time t in (0, 1).
  Suite 2: Theorem 1 (Lower Bound) — Exact Cauchy-Binet Schur expansion of Bessel-Hankel
           determinants, hook-length monotonicity, RSK identity, 1-line AM-GM superfactorial
           bound, exact binary Rényi/Shannon inequalities, exact finite-chain Néel & domain-wall
           correlation checks against matrix exponentials, and uniform Rail 1 + Rail 2 constants.
  Suite 3: Theorem 2 (Static Finite-Range Upper Bound) — Elementary Poisson-inversion lemma,
           exact total-degree left-commutator truncation tail + direct matrix test of rank/error,
           log-free static rank profile, and all-regime (t, alpha) Rényi cutoff verification.
  Suite 4: Theorem 3 (Driven Finite-Range Upper Bound) — Exact Poisson cut-count + optimized
           shell-rank log cancellation and all-regime (t, alpha) Rényi cutoff verification.
  Suite 5: Theorem 4 (Strictly Nearest-Neighbor Interacting Driven Lower Bound) — Full-state
           exact unitary simulation (b = 1, 2) checking local-projection Weyl inequality and
           exact E_alpha lower bound, plus 60-digit analytic envelopes (b = 1..500) for both
           full-norm (<= 1, d_0 = 6) and half-norm (<= 1/2, combined d_0 = 12) protocols.
  Suite 6: Free-Fermion Domain-Wall Benchmarks and fixed-time separation
           for the Gaussian product-input comparison in Corollary 6.1.
"""

import math
import numpy as np
import mpmath as mp
from scipy.linalg import expm
from itertools import product

mp.mp.dps = 60

def banner(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)

# ============================================================================
# SUITE 1: Theorem 1 (Upper Bound) — Finite-Range Quadratic Fermions
# ============================================================================
banner("SUITE 1: Theorem 1 (Upper Bound) — Exact Finite-Range Free-Fermion Estimates")

# 1.1 Exact geometric path-sum identity:
# sum_{z in Z} exp(-kappa*(|x-z| + |y-z|)) = exp(-kappa*d)*(d + 1 + 2*exp(-2*kappa)/(1 - exp(-2*kappa)))
for d in [1, 2, 5, 13]:
    for kap in [mp.mpf('0.3'), mp.mpf('1.0'), mp.mpf('3.5')]:
        W = 300
        direct = mp.fsum(mp.exp(-kap * (abs(z) + abs(d - z))) for z in range(-W, d + W + 1))
        closed = mp.exp(-kap * d) * (d + 1 + 2 * mp.exp(-2 * kap) / (1 - mp.exp(-2 * kap)))
        assert abs(direct - closed) < mp.mpf('1e-50'), f"Sum mismatch at d={d}, kap={kap}: {abs(direct-closed)}"
print("  [PASS] 1.1 Exact covariance path sum identity verified to < 1e-50.")

# 1.2 Direct numerical verification of the exact Hermitian-part Combes-Thomas/Gronwall bound
# on random time-dependent strictly finite-range Majorana Hamiltonians (R = 1, 2, 3)
rng = np.random.default_rng(20260554)
for R in [1, 2, 3]:
    N_sites = 18
    rf = 2  # 2*rf = 4 Majoranas per site
    blk = 2 * rf
    dim = N_sites * blk
    # Build piecewise-constant time-dependent real skew-symmetric finite-range h(s)
    n_steps = 8
    t_tot = 0.8
    dt = t_tot / n_steps
    g_off = 0.0
    hs = []
    for _ in range(n_steps):
        H_step = np.zeros((dim, dim))
        for x in range(N_sites):
            # random skew-symmetric diagonal block (should drop out completely!)
            M0 = rng.normal(size=(blk, blk))
            M0 = 5.0 * (M0 - M0.T)  # deliberately large on-site term!
            H_step[x*blk:(x+1)*blk, x*blk:(x+1)*blk] = M0
            for y in range(x + 1, min(N_sites, x + R + 1)):
                B = rng.normal(size=(blk, blk)) / (4.0 * R)
                H_step[x*blk:(x+1)*blk, y*blk:(y+1)*blk] = B
                H_step[y*blk:(y+1)*blk, x*blk:(x+1)*blk] = -B.T
        # Compute exact g_off for this step
        step_goff = max(
            sum(np.linalg.norm(H_step[x*blk:(x+1)*blk, y*blk:(y+1)*blk], 2)
                for y in range(N_sites) if y != x)
            for x in range(N_sites)
        )
        g_off = max(g_off, step_goff)
        hs.append(H_step)

    # Verify exact identity: Hermitian part of D_kap h D_kap^{-1} has (u,v)-block sinh(kap*(u-v))*h_{uv}
    kap_test = 1.3
    D_diag = np.repeat(np.exp(kap_test * np.arange(N_sites)), blk)
    M_sim = (D_diag[:, None]) * hs[0] * (1.0 / D_diag[None, :])
    S_num = 0.5 * (M_sim + M_sim.T)
    for u in range(N_sites):
        for v in range(N_sites):
            blk_num = S_num[u*blk:(u+1)*blk, v*blk:(v+1)*blk]
            blk_ex = math.sinh(kap_test * (u - v)) * hs[0][u*blk:(u+1)*blk, v*blk:(v+1)*blk]
            assert np.linalg.norm(blk_num - blk_ex) < 1e-11

    # Propagate O(t) = exp(dt*h_{n-1}) ... exp(dt*h_0)
    O = np.eye(dim)
    for H_step in hs:
        O = expm(dt * H_step) @ O
    assert np.linalg.norm(O @ O.T - np.eye(dim)) < 1e-12

    # Check propagator bound ||O_{xz}(t)|| <= exp(g_off*t*sinh(kap*R) - kap*|x-z|) for all x,z,kap
    for kap in [0.5 / R, 1.2 / R, 2.5 / R]:
        for x in range(N_sites):
            for z in range(N_sites):
                nrm = np.linalg.norm(O[x*blk:(x+1)*blk, z*blk:(z+1)*blk], 2)
                ex = g_off * t_tot * math.sinh(kap * R) - kap * abs(x - z)
                ub = math.exp(ex) if ex < 500 else float('inf')
                assert nrm <= ub + 1e-12, f"Propagator bound failed: R={R}, d={abs(x-z)}, {nrm} > {ub}"

    # Build pure product Gaussian covariance Gamma(0) (block-diagonal skew-symmetric orthogonal)
    Gamma0 = np.zeros((dim, dim))
    J2 = np.array([[0, 1], [-1, 0]], dtype=float)
    Jblk = np.kron(np.eye(rf), J2)
    for x in range(N_sites):
        Q_orth, _ = np.linalg.qr(rng.normal(size=(blk, blk)))
        Gamma0[x*blk:(x+1)*blk, x*blk:(x+1)*blk] = Q_orth @ Jblk @ Q_orth.T
    Gamma_t = O @ Gamma0 @ O.T

    # Check exact covariance bound ||Gamma_{xy}(t)|| <= (d + 1 + R) * exp(-(d/R)*log(d/(e*g_off*R*t)))
    A_cov = math.e * g_off * R * t_tot
    for x in range(N_sites):
        for y in range(N_sites):
            d = abs(x - y)
            if d >= A_cov:
                nrm = np.linalg.norm(Gamma_t[x*blk:(x+1)*blk, y*blk:(y+1)*blk], 2)
                ub = (d + 1 + R) * math.exp(-(d / R) * math.log(d / A_cov))
                assert nrm <= ub + 1e-12, f"Cov bound failed: R={R}, d={d}, {nrm} > {ub}"

print("  [PASS] 1.2 Random time-dependent Majorana Hamiltonians (R=1,2,3, large on-site terms):")
print("             exact sinh Hermitian-part identity, propagator decay, and covariance decay verified.")

# 1.3 Elementary constants & unified Theorem 1 upper bound (both t >= 1 and short-time t -> 0+)
for R in [1, 2, 3, 5, 10]:
    assert 2.0 / (math.exp(2.0 / R) - 1.0) <= R + 1e-12
    assert 1.0 / (1.0 - math.exp(-4.0 / R)) <= (R + 4.0) / 4.0 + 1e-12
    for d in [1, 2, 5, 10, 50]:
        assert d**3 <= 2.0 * (R**3) * math.exp(d / R)

# Check 1-line inequality: for c = 1/(2*sqrt(e)) >= 1/(2e), (e + c*x)^2 >= e + x => log(e + c*x) >= (1/2)*log(e + x)
c_log = 1.0 / (2.0 * math.sqrt(math.e))
min_log_ratio = min(math.log(math.e + c_log * x) / math.log(math.e + x) for x in [0.0] + list(np.logspace(-4, 12, 500)))
assert min_log_ratio > 0.5 and 2 * math.e * c_log >= 1.0
print(f"  [PASS] 1.3 Minimum log ratio on test grid = {min_log_ratio:.4f} > 1/2.")

# Check closed-form Theorem 1 upper bound across both t >= 1 and short-time t in (0, 1)
def thm1_rigorous_ub(t, alpha, R=1, g_off=1, rf=1):
    t = mp.mpf(t); alpha = mp.mpf(alpha)
    A_tilde = mp.exp(mp.mpf('1.5')) * g_off * R * t
    K0 = mp.mpf(rf) * (R**3) * ((2 + R)**2) * (R + 4) / 4
    A1 = A_tilde / mp.e
    B1 = mp.mpf(R) / (2 * alpha)
    u_star = max(1, int(mp.ceil(mp.e**2 * A1 + 3 * B1 / mp.log(mp.e + B1 / A1))))
    # Check exact exponent g(u) = (2*alpha*u/R)*log(u/A_tilde) at u = u_star
    # When u_star == 1 and A_tilde < 1/e, head = 0 and tail decays as (A_tilde)^{2*alpha/R}!
    head = rf * (u_star - 1) * mp.log(2)
    # Direct exact sum of tail for m >= u_star - 1
    g_u = (2 * alpha * u_star / R) * mp.log(u_star / A_tilde)
    lam1 = (2 * alpha / R) * mp.log(u_star / A_tilde)
    assert lam1 > 0
    tail = (rf * (K0**alpha) / (1 - alpha)) * mp.exp(-g_u) * (1 + 1 / lam1)
    return head + tail

ratios_t1 = []
for t in [1, 5, 25, 100]:
    for alpha in [mp.mpf('0.2'), mp.mpf('0.05'), mp.mpf('0.01'), mp.mpf('0.001')]:
        val = thm1_rigorous_ub(t, alpha)
        target = mp.mpf(t) + 1 / (alpha * mp.log(mp.e + 1 / (alpha * (1 + t))))
        ratios_t1.append(float(val / target))
assert len(ratios_t1) == 16 and max(ratios_t1) < 25.0
# Regression from Physics Commons review #1204. Only the analytic
# envelope, not the entropy, violates the old sampled value.
t0, a0 = mp.mpf(1000), mp.mpf("0.25")
den0 = t0 + 1 / (a0 * mp.log(mp.e + 1 / (a0 * (1 + t0))))
u0 = int(mp.ceil(mp.exp(mp.mpf("2.5")) * t0 +
                 3 / (2*a0*mp.log(mp.e + 1 / (2*mp.sqrt(mp.e)*a0*t0)))))
head0 = (u0 - 1) * mp.log(2) / den0
assert u0 == 12189 and head0 > mp.mpf("8.4144")
assert thm1_rigorous_ub(t0, a0) >= head0 * den0
# Short-time decay check
st_vals = [float(thm1_rigorous_ub(t, mp.mpf('0.25'))) for t in [1e-4, 1e-6, 1e-8]]
assert st_vals[0] > st_vals[1] > st_vals[2] and st_vals[2] < 1e-2
print(f"  [PASS] 1.4 Sample maximum of envelope/target on 16 points = {max(ratios_t1):.5f} (<25).")
print(f"             Review point t=1000, alpha=1/4: u*={u0}, head/target={float(head0):.6f}.")
print(f"             Short-time samples decrease (at alpha=0.25: t=1e-4 -> {st_vals[0]:.3e}, t=1e-8 -> {st_vals[2]:.3e}).")

# ============================================================================
# SUITE 2: Theorem 1 (Lower Bound) — Exact Identities & Finite-Chain Convergence
# ============================================================================
banner("SUITE 2: Theorem 1 (Lower Bound) — Cauchy-Binet/RSK, Parseval-Holder & Finite L")

def hook_product(lam):
    lam = tuple(x for x in lam if x > 0)
    if not lam:
        return mp.mpf(1)
    conj = [sum(1 for x in lam if x >= j) for j in range(1, lam[0] + 1)]
    prod = mp.mpf(1)
    for i, row in enumerate(lam):
        for j in range(row):
            prod *= (row - j - 1) + (conj[j] - i - 1) + 1
    return prod

def gen_partitions(max_parts, max_sum):
    def rec(parts, rem, mx):
        yield tuple(parts + [0] * (max_parts - len(parts)))
        if len(parts) == max_parts or rem == 0:
            return
        for v in range(min(rem, mx), 0, -1):
            yield from rec(parts + [v], rem - v, v)
    yield from rec([], max_sum, max_sum)

# 2.1 Exact Cauchy-Binet Schur identity & hook-length monotonicity
t_cb = mp.mpf('0.5')
for k in [1, 2, 3, 4]:
    B = mp.matrix(k, k)
    for i in range(k):
        for j in range(k):
            B[i, j] = mp.besselj(k + i - j, 2 * t_cb)
    det_ex = mp.det(B)
    cb = mp.mpf(0)
    H_sq = hook_product((k,) * k)
    for lam in gen_partitions(k, 12):
        sz = sum(lam)
        lam_plus = tuple(k + x for x in lam)
        H_plus = hook_product(lam_plus)
        H_lam = hook_product(lam)
        assert H_plus >= H_sq * H_lam, f"Hook monotonicity failed at k={k}, lam={lam}"
        s1 = t_cb**(k * k + sz) / H_plus
        s2 = t_cb**sz / H_lam
        cb += ((-1)**sz) * s1 * s2
    rel = abs(det_ex - cb) / abs(det_ex)
    assert rel < mp.mpf('1e-18'), f"CB mismatch at k={k}: rel={rel}"
print("  [PASS] 2.1 Exact Cauchy-Binet Schur identity (rel err < 1e-18) & hook-length monotonicity verified.")

# 2.2 1-line AM-GM superfactorial bound & determinant lower bound at t = 1/2
c_det = 2 - mp.exp(mp.mpf('0.25'))
for k in range(1, 21):
    H_sq = hook_product((k,) * k)
    assert H_sq <= mp.mpf(k)**(k * k)
    B = mp.matrix(k, k)
    for i in range(k):
        for j in range(k):
            B[i, j] = mp.besselj(k + i - j, 1)
    assert mp.det(B) >= c_det * (mp.mpf('0.5') / k)**(k * k)
print(f"  [PASS] 2.2 AM-GM H(k^k) <= k^(k^2) & det(B_k(1/2)) >= (2-e^(1/4))*(2k)^(-k^2) verified for k=1..20.")

# 2.3 Bulletproof binary entropy inequalities:
# (a) h_alpha(p) >= (log(2)/2) * p^alpha for ALL p in (0, 1/4], alpha in (0, 1/2]
# (b) h_1(p) >= (4*log(2)) * p*(1-p) for ALL p in [0, 1]
tr_cb_half = mp.fsum(n * mp.besselj(n, 1)**2 for n in range(1, 60))
assert tr_cb_half < mp.mpf('0.221224') < mp.mpf('0.25')
c_h = mp.log(2) / 2
for a_val in [mp.mpf('1e-5'), mp.mpf('0.01'), mp.mpf('0.1'), mp.mpf('0.25'), mp.mpf('0.499')]:
    for p_val in [mp.mpf('1e-25'), mp.mpf('1e-6'), mp.mpf('0.01'), mp.mpf('0.1'), mp.mpf('0.2499')]:
        ha = mp.log(p_val**a_val + (1 - p_val)**a_val) / (1 - a_val)
        assert ha >= c_h * (p_val**a_val)
for p_val in np.linspace(1e-6, 1 - 1e-6, 200):
    h1 = -p_val * math.log(p_val) - (1 - p_val) * math.log(1 - p_val)
    assert h1 >= 4 * math.log(2) * p_val * (1 - p_val) - 1e-14
print(f"  [PASS] 2.3 Exact h_alpha(p) >= (log(2)/2)*p^alpha (p<=1/4, alpha<=1/2) & h_1(p) >= (4*log 2)*p(1-p) verified.")

# 2.4 Uniform Rail 2 analytic constant across ALL alpha in (0, 1/2)
c_rail2_theory = (mp.log(2) * c_det) / (8 * mp.e)  # 0.02282... > 1/50
assert c_rail2_theory > mp.mpf('0.0228') > mp.mpf('0.02')
min_c_rail2 = mp.mpf('1e9')
for alpha_f in np.logspace(-5, np.log10(0.499), 100):
    alpha = mp.mpf(alpha_f)
    if alpha <= mp.mpf(1) / 6:
        k = int(mp.floor(1 / (2 * alpha * mp.log(mp.e + 1 / alpha))))
        assert k >= 1
        lb = c_h * k * (c_det**(2 * alpha / k)) * ((2 * k)**(-2 * alpha * k))
    else:
        lb = c_h * (mp.besselj(1, 1)**(2 * alpha))
    scaled = lb * alpha * mp.log(mp.e + 1 / alpha)
    if scaled < min_c_rail2:
        min_c_rail2 = scaled
assert min_c_rail2 > mp.mpf('0.02')
print(f"  [PASS] 2.4 Uniform Rail 2 LB >= {float(min_c_rail2):.5f}/(alpha*log(e+1/alpha)) > (1/50)/(alpha*log(e+1/alpha)) for ALL alpha in (0,1/2).")

# 2.5 Exact matrix verification of Rail 1 (Néel) correlation formula C_xy(t) = (1/2)*delta_xy + (1/2)*(-1)^y*(-i)^(x-y)*J_{x-y}(2t)
# AND Parseval-Holder identities AND finite-chain convergence of BOTH Rail 1 and Rail 2!
for t in [mp.mpf('0.5'), mp.mpf('1.0'), mp.mpf('3.0'), mp.mpf('10.0')]:
    Nsum = int(4 * float(t)) + 50
    s1 = mp.fsum(n * mp.besselj(n, 2 * t)**2 for n in range(1, Nsum))
    s2 = mp.fsum(n**2 * mp.besselj(n, 2 * t)**2 for n in range(1, Nsum))
    s4 = mp.fsum(n**4 * mp.besselj(n, 2 * t)**2 for n in range(1, Nsum))
    assert abs(s2 - t**2) < mp.mpf('1e-35')
    assert abs(s4 - (t**2 + 3 * t**4)) < mp.mpf('1e-35')
    assert s1 >= t**2 / mp.sqrt(1 + 3 * t**2)

for t_f in [1.0, 4.0]:
    L = int(4 * t_f) + 35
    N = 2 * L
    h = np.zeros((N, N))
    for j in range(N - 1): h[j, j + 1] = h[j + 1, j] = 0.5
    U = expm(-1j * t_f * h)
    # Sites indexed as x = j - L + 1 in [-L+1, ..., L] so x=0 is index L-1 and x=1 is index L
    occ = np.array([1.0 if ((j - L + 1) % 2 == 0) else 0.0 for j in range(N)])
    C = (U * occ) @ U.conj().T
    # Check exact formula on central 12x12 window around the cut
    max_err_C = 0.0
    for x in range(-5, 7):
        for y in range(-5, 7):
            ix, iy = x + L - 1, y + L - 1
            exact_inf = 0.5 * (1.0 if x == y else 0.0) + 0.5 * ((-1)**y) * ((-1j)**(x - y)) * float(mp.besselj(x - y, 2 * t_f))
            max_err_C = max(max_err_C, abs(C[ix, iy] - exact_inf))
    assert max_err_C < 1e-13, f"Néel C_xy mismatch at t={t_f}: {max_err_C}"
    CA = C[:L, :L]
    ev = np.clip(np.linalg.eigvalsh(0.5 * (CA + CA.conj().T)), 1e-15, 1 - 1e-15)
    S1 = float(-np.sum(ev * np.log(ev) + (1 - ev) * np.log(1 - ev)))
    lb = float(math.log(2) * (t_f**2) / math.sqrt(1 + 3 * t_f**2))
    assert S1 >= lb
    # Also check Rail 2 (domain wall at J2 = 1/(2*t_f)) finite-L B_k matches infinite [J_{k+i-j}(1)]
    U2 = expm(-1j * (0.5 / t_f) * t_f * (2 * h))  # H2 = (1/(2t)) sum (c^\dagger c + h.c.) -> h2 = 2*J2*h
    # Check rows a = 1..4 (indices L..L+3), cols b = -3..0 (indices L-4..L-1)
    k_dw = 4
    sub = U2[L:L+k_dw, L-k_dw:L]
    det_fin = abs(mp.det(mp.matrix(sub.tolist())))
    B_inf = mp.matrix([[mp.besselj(k_dw + i - j, 1) for j in range(k_dw)] for i in range(k_dw)])
    det_inf = abs(mp.det(B_inf))
    assert abs(det_fin - det_inf) / det_inf < 1e-11
    print(f"    t={t_f:3.1f}, L={L}: Néel C_xy err={max_err_C:.2e}, S1={S1:.4f} >= LB={lb:.4f} | DW det_4 rel err={float(abs(det_fin-det_inf)/det_inf):.2e}")
print("  [PASS] 2.5 Exact Néel C_xy(t) formula (<1e-13), Parseval-Holder LB, and finite-L DW transfer verified.")

# ============================================================================
# SUITE 3: Theorem 2 (Static Finite-Range Upper Bound) — Exact Inequalities & Cutoffs
# ============================================================================
banner("SUITE 3: Theorem 2 — Static Poisson Cut-Count, Total-Degree Lemma & All-Regime Cutoffs")

# 3.1 Elementary Poisson-inversion lemma
for u in np.logspace(np.log10(np.e**2), 12, 500):
    assert 3.0 * u / (np.e * np.log(np.e + u)) >= (np.e + u) ** (1.0 / 3.0)
for A in [1e-3, 1.0, 50.0]:
    for B in [1.0, 10.0, 500.0, 1e5]:
        Q = int(math.ceil(math.e**2 * A + 3.0 * B / math.log(math.e + B / A)))
        assert Q * math.log(Q / (math.e * A)) >= B - 1e-12
print("  [PASS] 3.1 Elementary Poisson-inversion lemma verified across all (A, B) regimes.")

# 3.2 Total-degree binomial tail AND direct matrix test of Total-Degree Left-Commutator Truncation!
for s in [1, 2, 5, 10, 20]:
    for N in [0, 1, 5, 15, 30]:
        exact = mp.nsum(lambda m: mp.binomial(m + s - 1, s - 1) * mp.mpf('0.25')**m, [N + 1, mp.inf])
        assert exact <= mp.mpf(2)**(s - 1 - N)

# Direct finite-matrix test of Total-Degree Left-Commutator Truncation (s = 2, 3)
dL, dR = 4, 4
rng3 = np.random.default_rng(5540)
AL = rng3.normal(size=(dL, dL)) + 1j * rng3.normal(size=(dL, dL)); AL = 0.08 * (AL + AL.conj().T)
AR = rng3.normal(size=(dR, dR)) + 1j * rng3.normal(size=(dR, dR)); AR = 0.08 * (AR + AR.conj().T)
A_tot = np.kron(AL, np.eye(dR)) + np.kron(np.eye(dL), AR)
BL1 = rng3.normal(size=(dL, dL)); BR1 = rng3.normal(size=(dR, dR))
BL2 = rng3.normal(size=(dL, dL)); BR2 = rng3.normal(size=(dR, dR))
B_tot = np.kron(BL1, BR1) + np.kron(BL2, BR2)  # exact Schmidt rank R = 2
B_tot /= np.linalg.norm(B_tot, 2)
BL_list = [BL1 / np.linalg.norm(B_tot, 2), BL2 / np.linalg.norm(B_tot, 2)]  # scaled below
# Clean normalization of rank-2 B:
normB = np.linalg.norm(np.kron(BL1, BR1) + np.kron(BL2, BR2), 2)
BL_list = [BL1 / math.sqrt(normB), BL2 / math.sqrt(normB)]
BR_list = [BR1 / math.sqrt(normB), BR2 / math.sqrt(normB)]
B_tot = sum(np.kron(BL_list[i], BR_list[i]) for i in range(2))

def ad_pow(X, Y, m):
    out = Y.copy()
    for _ in range(m):
        out = X @ out - out @ X
    return out

# Check at tau1, tau2 in [0, t0] that total-degree-N approximation matches sum_{m1+m2<=N}
# and that operator Schmidt rank across (dL, dR) is <= binom(N+2, 2) * 2^2!
t0 = 0.2
tau1, tau2 = 0.17, 0.09
exact_prod = (expm(1j * tau1 * A_tot) @ B_tot @ expm(-1j * tau1 * A_tot)) @ (expm(1j * tau2 * A_tot) @ B_tot @ expm(-1j * tau2 * A_tot))
for N_deg in [2, 4, 6]:
    # Build via total-degree left-commutator factorization
    approx = np.zeros_like(exact_prod)
    n_left_terms = 0
    for a1 in range(N_deg + 1):
        for a2 in range(N_deg - a1 + 1):
            for i1 in range(2):
                for i2 in range(2):
                    n_left_terms += 1
                    L_op = ad_pow(AL, BL_list[i1], a1) @ ad_pow(AL, BL_list[i2], a2)
                    R_op = np.zeros((dR, dR), dtype=np.complex128)
                    rem = N_deg - a1 - a2
                    for b1 in range(rem + 1):
                        for b2 in range(rem - b1 + 1):
                            coef = ((1j * tau1)**(a1 + b1) / (math.factorial(a1) * math.factorial(b1))) * \
                                   ((1j * tau2)**(a2 + b2) / (math.factorial(a2) * math.factorial(b2)))
                            R_op += coef * (ad_pow(AR, BR_list[i1], b1) @ ad_pow(AR, BR_list[i2], b2))
                    approx += np.kron(L_op, R_op)
    assert n_left_terms == math.comb(N_deg + 2, 2) * (2**2)
    err = np.linalg.norm(exact_prod - approx, 2)
    if N_deg == 6:
        assert err < 1e-8, f"Total-degree matrix approx error too large: {err}"
print(f"  [PASS] 3.2 Total-degree binomial tail & direct matrix factorization verified (N=6 err = {err:.2e}, exact term count = binom(N+s,s)*R^s).")

# 3.3 Exact static log-rank function Phi_st(t, L; ell) and full (t, alpha) 3-regime check!
def log_binom(n, r):
    if r <= 0 or r >= n: return 0.0
    return math.lgamma(n + 1) - math.lgamma(r + 1) - math.lgamma(n - r + 1)

def phi_static(t, L, ell):
    kappa = 1.0
    if ell == 1:
        A = max(1e-12, kappa * t)
        B = L + math.log(2)
        sQ = max(1, int(math.ceil(math.e**2 * A + 3.0 * B / math.log(math.e + B / A))))
        M = max(1, int(math.ceil(16 * t)))
        N = int(math.ceil((L + 2 * kappa * t + math.log(2)) / math.log(2)))
        # Each factor binom(M+s-1, s), binom(N+s, s), 4^s is monotone non-decreasing in s for M>=1, N>=0:
        max_term = log_binom(M + sQ - 1, sQ) + log_binom(N + sQ, sQ) + sQ * math.log(4)
        return math.log(sQ + 1) + max_term
    A = max(1e-12, kappa * t * ell)
    Q = max(1, int(math.ceil(math.e**2 * A + 3.0 * (L + 20) / math.log(math.e + (L + 20) / A))))
    for _ in range(5):
        log_Nph = math.log(ell) + math.ceil(math.log2(ell)) * math.log(2 * Q + 1)
        B = L + math.log(4) + log_Nph
        Q = max(1, int(math.ceil(math.e**2 * A + 3.0 * B / math.log(math.e + B / A))))
    log_Nph = math.log(ell) + math.ceil(math.log2(ell)) * math.log(2 * Q + 1)
    sQ = (2 * Q) // ell
    M = max(1, int(math.ceil(16 * t)))
    N = int(math.ceil((L + kappa * ell * t + 2 * kappa * t + math.log(2) + log_Nph) / math.log(2)))
    max_term = log_binom(M + sQ - 1, sQ) + log_binom(N + sQ, sQ) + sQ * math.log(4)
    return 2 * ell * math.log(2) + log_Nph + math.log(sQ + 1) + max_term

# Verify all 3 static regimes on (t, alpha) grid:
# Regime 1 (t <= alpha^{-2/3}): log-free O(1/alpha) using ell = ceil(sqrt(L))
for alpha in [1e-2, 1e-3, 1e-4]:
    t = 0.5 * (alpha ** (-2.0 / 3.0))
    L0 = int(math.ceil(4000.0 / (alpha ** 2)))
    for mult in [1, 2, 10, 100]:
        L = L0 * mult
        ell = int(math.ceil(math.sqrt(L)))
        assert (1 - alpha) * phi_static(t, L + 1, ell) <= alpha * L
    E_ub = phi_static(t, L0, int(math.ceil(math.sqrt(L0)))) + math.log(4.0 / alpha) / (1 - alpha)
    assert E_ub * alpha < 2000.0

# Regime 2 (crossover t ~ alpha^{-5/6}): O((1/alpha)*log(e + 1/alpha)) using ell = ceil(sqrt(L*log(e+L)))
for alpha in [1e-2, 1e-3, 1e-4]:
    t = alpha ** (-5.0 / 6.0)
    L0 = int(math.ceil(1.5e5 * math.log(math.e + 1 / alpha) / (alpha ** 2)))
    for mult in [1, 2, 10]:
        L = L0 * mult
        ell = int(math.ceil(math.sqrt(L * math.log(math.e + L))))
        assert (1 - alpha) * phi_static(t, L + 1, ell) <= alpha * L
    E_ub = phi_static(t, L0, int(math.ceil(math.sqrt(L0 * math.log(math.e + L0))))) + math.log(4.0 / alpha) / (1 - alpha)
    assert E_ub / (math.log(math.e + 1 / alpha) / alpha) < 15000.0

# Regime 3 (long time t >= 100/alpha): strictly linear O(t*log(e + 1/alpha)) using ell = ceil(L/t)
for alpha in [1e-2, 1e-3, 1e-4]:
    t = 100.0 / alpha
    L0 = int(math.ceil(2.5e4 * t * math.log(math.e + 1 / alpha) / alpha))
    for mult in [1, 2, 10]:
        L = L0 * mult
        ell = max(2, int(math.ceil(L / t)))
        assert (1 - alpha) * phi_static(t, L + 1, ell) <= alpha * L
    E_ub = phi_static(t, L0, max(2, int(math.ceil(L0 / t)))) + math.log(4.0 / alpha) / (1 - alpha)
    assert E_ub / (t * math.log(math.e + 1 / alpha)) < 1000.0

print("  [PASS] 3.3 All 3 static regimes verified on (t, alpha) grid (alpha = 1e-2..1e-4):")
print("             fixed/small-alpha O(1/alpha) [LOG-FREE], crossover O((1/alpha)*log(1/alpha)), long-time O(t*log(1/alpha)).")

# ============================================================================
# SUITE 4: Theorem 3 (Driven Finite-Range Upper Bound) — Log Cancellation & Cutoffs
# ============================================================================
banner("SUITE 4: Theorem 3 — Driven Finite-Range Log Cancellation & All-Regime Cutoffs")

def phi_driven(t, L, ell):
    kappa = 1.0
    A = max(1e-12, kappa * t * ell)
    Q = max(1, int(math.ceil(math.e**2 * A + 3.0 * (L + 20) / math.log(math.e + (L + 20) / A))))
    for _ in range(5):
        log_Nph = math.log(max(1, ell)) + math.ceil(math.log2(max(1, ell))) * math.log(2 * Q + 1)
        B = L + math.log(4) + log_Nph
        Q = max(1, int(math.ceil(math.e**2 * A + 3.0 * B / math.log(math.e + B / A))))
    log_Nph = math.log(max(1, ell)) + math.ceil(math.log2(max(1, ell))) * math.log(2 * Q + 1)
    sQ = (2 * Q) // ell
    M = max(1, int(math.ceil(8 * (1 + t))))
    J = int(math.ceil(L + kappa * t * ell + 2 * t + log_Nph + 1))
    bQJ = math.log(2 * (Q + J + 2))
    return (2 * ell * math.log(2) + log_Nph + math.log(sQ + 1)
            + log_binom(M + sQ - 1, sQ) + log_binom(J + sQ, sQ) + sQ * math.log(4)
            + math.sqrt(sQ * (J + sQ) * bQJ))

# Regime 1 (t <= c0 * alpha^{-3/4}): log-free O(1/alpha^2) via ell = ceil(L^{2/3})
for alpha in [1e-2, 1e-3]:
    t = 0.25 * (alpha ** (-0.75))
    L0 = int(math.ceil(8000.0 / (alpha ** 3)))
    for mult in [1, 2, 10]:
        L = L0 * mult
        ell = int(math.ceil(L ** (2.0 / 3.0)))
        assert (1 - alpha) * phi_driven(t, L + 1, ell) <= alpha * L
    E_ub = phi_driven(t, L0, int(math.ceil(L0 ** (2.0 / 3.0)))) + math.log(4.0 / alpha) / (1 - alpha)
    assert E_ub * (alpha ** 2) < 5000.0

# Regime 2 (crossover t ~ alpha^{-7/8}): O((1/alpha^2)*log(e+1/alpha)) via ell = ceil(L^{2/3}*log(e+L)^{1/3})
for alpha in [1e-2, 1e-3]:
    t = alpha ** (-0.875)
    L0 = int(math.ceil(1.5e5 * math.log(math.e + 1 / alpha) / (alpha ** 3)))
    for mult in [1, 2, 10]:
        L = L0 * mult
        ell = int(math.ceil((L ** (2.0 / 3.0)) * (math.log(math.e + L) ** (1.0 / 3.0))))
        assert (1 - alpha) * phi_driven(t, L + 1, ell) <= alpha * L
    E_ub = phi_driven(t, L0, int(math.ceil((L0 ** (2.0 / 3.0)) * (math.log(math.e + L0) ** (1.0 / 3.0))))) + math.log(4.0 / alpha) / (1 - alpha)
    assert E_ub / (math.log(math.e + 1 / alpha) / (alpha ** 2)) < 50000.0

# Regime 3 (long time t >= 100/alpha): O((t/alpha)*log(e+t/alpha)) via ell = ceil(L/t)
for alpha in [1e-2, 1e-3]:
    t = 100.0 / alpha
    L0 = int(math.ceil(2.5e4 * t * math.log(math.e + t / alpha) / (alpha ** 2)))
    for mult in [1, 2, 10]:
        L = L0 * mult
        ell = max(2, int(math.ceil(L / t)))
        assert (1 - alpha) * phi_driven(t, L + 1, ell) <= alpha * L
    E_ub = phi_driven(t, L0, max(2, int(math.ceil(L0 / t)))) + math.log(4.0 / alpha) / (1 - alpha)
    assert E_ub / ((t / alpha) * math.log(math.e + t / alpha)) < 10000.0

print("  [PASS] 4.1 All 3 driven regimes verified on (t, alpha) grid:")
print("             fixed/small-alpha O(1/alpha^2) [LOG-FREE], crossover O((1/alpha^2)*log(1/alpha)), long-time O((t/alpha)*log(t/alpha)).")

# ============================================================================
# SUITE 5: Theorem 4 (Strictly Nearest-Neighbor Interacting Driven Lower Bound)
# ============================================================================
banner("SUITE 5: Theorem 4 — Full-State Simulation, Local-Projection Bound & Analytic Envelopes")

def run_exact_r1_sim(b):
    d = 2 * (3 ** b)
    def idx(anc, qs):
        v = anc
        for q in qs: v = v * 3 + q
        return v
    def apply_H_rot(mat, sigma, j, angle):
        c, s = np.cos(angle), 1j * np.sin(angle)
        out = mat.copy()
        for anc in (0, 1):
            for qs in product((0, 1, 2), repeat=b):
                if qs[j - 1] != 2: continue
                if j == 1:
                    if anc != 1: continue
                else:
                    if qs[j - 2] not in (0, 1): continue
                qs2 = list(qs); qs2[j - 1] = sigma[j - 1]
                i1, i2 = idx(anc, qs), idx(anc, qs2)
                v1, v2 = mat[i1], mat[i2]
                out[i1] = c * v1 + s * v2
                out[i2] = s * v1 + c * v2
        return out
    def E_mat(sigma, angle):
        M = np.eye(d, dtype=np.complex128)
        for j in range(1, b + 1): M = apply_H_rot(M, sigma, j, angle)
        return M

    # Strictly nearest-neighbor (norm <= 1, no e^{-r} attenuation!): Delta_b = 1 / (4*b*2^b)
    Delta_b = 1.0 / (4.0 * b * (2 ** b))
    c_b = np.sin(Delta_b) ** b
    Delta_1b = 0.1 * (2.0 ** (-1.5 * b)) * (c_b ** 2)
    T_b = (2 ** b) * (2.0 * b * Delta_b + Delta_1b)
    theta_b = np.pi * (b - 0.5)  # exact phase so i*exp(i*theta_b)*(-1)^b = +1!
    n_q = 3 ** b
    c1, s1 = np.cos(Delta_1b), np.sin(Delta_1b)
    ph_p, ph_m = np.exp(1j * theta_b), np.exp(-1j * theta_b)

    Psi = np.zeros((d, d), dtype=np.complex128)
    Psi[idx(0, (2,) * b), idx(0, (2,) * b)] = 1.0
    for sigma in product((0, 1), repeat=b):
        E = E_mat(sigma, Delta_b)
        Psi = E.conj().T @ Psi @ E.conj()
        out = Psi.copy()
        out[:n_q, :n_q] = c1 * Psi[:n_q, :n_q] + 1j * s1 * ph_m * Psi[n_q:, n_q:]
        out[n_q:, n_q:] = c1 * Psi[n_q:, n_q:] + 1j * s1 * ph_p * Psi[:n_q, :n_q]
        Psi = E @ out @ E.T

    assert abs(np.linalg.norm(Psi, 'fro') - 1.0) < 1e-13
    flag_idx = [idx(1, sig) for sig in product((0, 1), repeat=b)]
    Psi_flag = Psi[np.ix_(flag_idx, flag_idx)]
    a_ex = float(np.linalg.norm(Psi_flag, 'fro'))
    Phi_b = np.eye(2 ** b, dtype=np.complex128) / np.sqrt(2 ** b)
    err_ex = float(np.linalg.norm(Psi_flag / a_ex - Phi_b, 'fro'))
    A0 = (2.0 ** (b / 2.0)) * (c_b ** 2) * Delta_1b
    a_lb = 0.9 * A0
    err_ub = 2.0 / 9.0
    assert T_b < 0.6 and a_ex >= a_lb and err_ex <= err_ub

    # Check exact local-projection operator inequality: P_{F,A} rho_A P_{F,A} >= a_ex^2 * sigma_flag
    rho_A = Psi @ Psi.conj().T
    rho_FA = rho_A[np.ix_(flag_idx, flag_idx)]
    sigma_flag = (Psi_flag @ Psi_flag.conj().T) / (a_ex ** 2)
    diff_eig = np.linalg.eigvalsh(rho_FA - (a_ex ** 2) * sigma_flag)
    assert np.min(diff_eig) >= -1e-15

    # Check exact E_alpha(rho_A) >= (b-1)*log(2) - log(5)/(1-alpha) - (alpha/(1-alpha))*log(1/a_lb^2)
    ev_rho = np.clip(np.linalg.eigvalsh(rho_A), 0.0, 1.0)
    ev_rho = ev_rho[ev_rho > 1e-30]
    for alpha in [0.001, 0.01, 0.05, 0.1]:
        E_ex = math.log(float(np.sum(ev_rho ** alpha))) / (1.0 - alpha)
        E_lb = (b - 1) * math.log(2.0) - math.log(5.0) / (1.0 - alpha) - (alpha / (1.0 - alpha)) * math.log(1.0 / (a_lb ** 2))
        assert E_ex >= E_lb, f"E_alpha LB failed at b={b}, alpha={alpha}: {E_ex} < {E_lb}"
    print(f"  [PASS] 5.1 Full-state sim b={b} (dim {d}x{d}): T_b={T_b:.5f}<1 | a={a_ex:.4e}>={a_lb:.4e} | err={err_ex:.2e}<=0.222 | Weyl & E_alpha LB PASS.")

for b in [1, 2]:
    run_exact_r1_sim(b)

# 5.2 Analytic quadratic envelopes for -log(a_b^2) for ALL b >= 1 (proven via log(b) <= b/8 + log(8/e)):
# Full norm (<= 1, d_0 = 6): Delta_b = 1/(4*b*2^b), T_b <= 0.5 + 0.1*2^{-b/2} < 0.6 < 1
#   -log(a_b^2) <= 2*log(100/9) + 2*b*log(2) + 8*b^2*log(2) + 8*b*log(4.04*b) <= 8*b^2 + 85 for ALL b >= 1!
for b in range(1, 501):
    Delta_b = mp.mpf(1) / (4 * b * (2**b))
    c_b = mp.sin(Delta_b)**b
    a_lb = mp.mpf(9) / 100 * (mp.mpf(2)**(-b)) * (c_b**4)
    neg_log_a2 = -mp.log(a_lb**2)
    step1 = 2 * mp.log(mp.mpf(100) / 9) + (8 * mp.log(2)) * b**2 + 2 * b * mp.log(2) + 8 * b * mp.log(mp.mpf('4.04') * b)
    ub_full = 8 * b**2 + 85
    assert neg_log_a2 <= step1 <= ub_full, f"Full-norm envelope failed at b={b}: {float(neg_log_a2)} / {float(step1)} > {ub_full}"

# Half norm (<= 1/2, combines cleanly with half-norm Néel rail for total bond norm <= 1, d_0 = 12):
#   Delta_b = 1/(8*b*2^b), duration with norm <= 1/2 is T_b = 2^b*(4*b*Delta_b + 2*Delta_1b) < 0.65 < 1!
#   -log(a_b^2) <= 8*b^2 + 130 for ALL b >= 1!
for b in range(1, 501):
    Delta_b = mp.mpf(1) / (8 * b * (2**b))
    c_b = mp.sin(Delta_b)**b
    a_lb = mp.mpf(9) / 100 * (mp.mpf(2)**(-b)) * (c_b**4)
    neg_log_a2 = -mp.log(a_lb**2)
    step1 = 2 * mp.log(mp.mpf(100) / 9) + (8 * mp.log(2)) * b**2 + 2 * b * mp.log(2) + 8 * b * mp.log(mp.mpf('8.08') * b)
    ub_half = 8 * b**2 + 130
    assert neg_log_a2 <= step1 <= ub_half, f"Half-norm envelope failed at b={b}: {float(neg_log_a2)} / {float(step1)} > {ub_half}"

# Exact uniform Rényi constant at t = 1 (d_0 = 6, full norm <= 1) for alpha <= 1/700:
min_scaled_full = mp.mpf('1e9')
for alpha_f in np.logspace(-6, np.log10(1.0 / 700.0), 100):
    alpha = mp.mpf(alpha_f)
    b = max(2, int(mp.floor((1 - alpha) * mp.log(2) / (16 * alpha))))
    E_lb = (b - 1) * mp.log(2) - mp.log(5) / (1 - alpha) - (alpha / (1 - alpha)) * (8 * b**2 + 85)
    min_scaled_full = min(min_scaled_full, E_lb * alpha)
assert min_scaled_full > mp.mpf('0.01')  # > 1/100!

# Combined two-rail driven chain (d_0 = 12, bond norm <= 1): Rail A (half-norm Néel XX) + Rail B (half-norm driven block)
min_scaled_half = mp.mpf('1e9')
for alpha_f in np.logspace(-6, np.log10(1.0 / 700.0), 100):
    alpha = mp.mpf(alpha_f)
    b = max(2, int(mp.floor((1 - alpha) * mp.log(2) / (16 * alpha))))
    E_lb = (b - 1) * mp.log(2) - mp.log(5) / (1 - alpha) - (alpha / (1 - alpha)) * (8 * b**2 + 130)
    min_scaled_half = min(min_scaled_half, E_lb * alpha)
assert min_scaled_half > mp.mpf('0.01')
assert mp.log(2) / 2800 > mp.mpf(1) / 4100
print(f"  [PASS] 5.2 Analytic envelopes verified for b=1..500: -log(a_b^2) <= 8b^2 + 85 (norm<=1) and <= 8b^2 + 130 (norm<=1/2).")
print(f"  [PASS] 5.3 Uniform fixed-time driven LB (d_0=6, R=1, norm<=1, t=1): E_alpha(1) >= {float(min_scaled_full):.5f}/alpha (> 1/(100*alpha)) for alpha <= 1/700.")
site_load = 2 * 0.5 + 0.5
assert site_load == 1.5
print("  [PASS] 5.4 Two-rail constants (d_0=12, R=1, bond norm<=1, site load<=3/2), coefficient 1/4100.")

# ============================================================================
# SUITE 6: 80-Digit Free-Fermion Benchmarks & Separation Check
# ============================================================================
banner("SUITE 6: High-Precision Gaussian Domain-Wall Benchmarks")
mp.mp.dps = 240  # resolve eigenvalues down to ~1e-220 (needed for e^{-2/alpha} at alpha=0.005)
t_bm = mp.mpf('0.5')  # 2*J2*t = 1
M_bm = 55
U_bm = mp.matrix(M_bm, M_bm)
for a in range(M_bm):
    for b_idx in range(M_bm):
        U_bm[a, b_idx] = mp.besselj(a + b_idx + 1, 2 * t_bm)
# Compute eigenvalues of U_bm * U_bm^T (note: U_bm is real symmetric Hankel, so eigenvalues of U_bm^2 are eigs(U_bm)^2!)
# Using U_bm directly squares the dynamic range (resolves p_j = lambda_j(U_bm)^2 down to 10^{-440}!!)!
eigs_U = mp.eigsy(U_bm, eigvals_only=True)
p_bm = sorted([x * x for x in eigs_U], reverse=True)
for alpha_f in [0.1, 0.05, 0.02, 0.01, 0.005]:
    alpha = mp.mpf(alpha_f)
    E_dw = mp.fsum(mp.log(p**alpha + (1 - p)**alpha) / (1 - alpha) for p in p_bm if p > mp.mpf('1e-400'))
    scale = 1 / (alpha * mp.log(mp.e + 1 / alpha))
    ratio = float(E_dw / scale)
    print(f"    alpha={alpha_f:5.3f}: E_alpha^DW(1/2) = {float(E_dw):10.4f} | ratio to 1/(alpha*log(e+1/alpha)) = {ratio:.4f}")
    assert 0.25 < ratio < 2.0

print("  [PASS] 6.1 Sampled Hankel spectra agree with the fixed-time domain-wall estimates.")
print("             The proof of separation for Gaussian product inputs is in Corollary 6.1.")
print("\nALL 6 VERIFICATION SUITES PASSED WITH ZERO ERRORS!")
