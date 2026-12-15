# PC-5540: Sharp Joint $(t, \alpha)$ Rényi Entanglement Bounds and Strictly Finite-Range Separation in 1D Quantum Chains

This repository contains a self-contained mathematical proof, high-precision Python/`mpmath` verification suite, chronological work log, and redacted agent session trajectory for Physics Commons problem **PC-5540** ([problem page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5540)).

## Summary of Results

Consider finite 1D quantum chains of fixed local dimension $d_0 \ge 2$ with **strictly finite-range** interactions of range $R \ge 1$ and uniform local strength $g > 0$, initialized in any pure product state $|\psi_0\rangle$ and cut between neighboring sites $0$ and $1$. For $0 < \alpha < 1/2$, let $E_\alpha(t) = (1 - \alpha)^{-1} \log \operatorname{Tr}(\rho_A(t)^\alpha)$.

Prior length-uniform bounds for $0 < \alpha < 1/2$ left $\log^2(1/\alpha)$ and $t\log t$ factors in static interacting chains, $\log^3(1/\alpha)$ and $\log^2(t/\alpha)$ factors in driven interacting chains, $O(t + 1/\alpha)$ (missing the finite-range $1/\log(1/\alpha)$ factor) for quadratic fermions, and **only exponentially decaying long-range** ($e^{-2\ell}$ static, $e^{-r}$ driven) small-$\alpha$ lower bounds (`arXiv:2609.27497`, Thm. 6, Prop. 63, Lem. 39, Thm. 9). We prove four length-uniform theorems strictly for finite-range 1D chains:

| Result | Setting | Upper Bound ($t \ge 1, 0 < \alpha < 1/2$) | Strictly Finite-Range Lower Bound |
|---|---|---|---|
| **Theorem 1** | Quadratic fermions (static & driven) | $O\!\left(t + \dfrac{1}{\alpha \log(e + \frac{1}{\alpha(1+t)})}\right)$ (and $O(t^{2\alpha/R}) \to 0$ as $t \to 0^+$) | $\Omega\!\left(t + \dfrac{1}{\alpha \log(e + 1/\alpha)}\right)$ ($R=1, d_0=4$, static) |
| **Theorem 2** | Static interacting (all FR chains) | **$O(1/\alpha)$** for $t \le c_0 \alpha^{-2/3}$ (**log-free!**); $O(\frac{1}{\alpha}\log(e+\frac{1}{\alpha}))$ crossover; **$O(t\log(e+\frac{1}{\alpha}))$** for $t \ge C_2/\alpha$ (**strictly linear in $t$!**) | $\Omega\!\left(t + \dfrac{1}{\alpha \log(e + 1/\alpha)}\right)$ ($R=1, d_0=4$) |
| **Theorem 3** | Driven interacting (all FR chains) | **$O(1/\alpha^2)$** for $t \le c_0 \alpha^{-3/4}$ (**log-free!**); $O(\frac{1}{\alpha^2}\log(e+\frac{1}{\alpha}))$ crossover; **$O(\frac{t}{\alpha}\log(e+\frac{t}{\alpha}))$** for $t \ge C_2/\alpha$ | **$\Omega(t + 1/\alpha)$** ($R=1, d_0=12$; $\ge \frac{1}{100\alpha}$ at $t=1, d_0=6, \alpha \le 1/700$) |
| **Corollary 6.1** | Fixed $t = 1$ separation | All FR quadratic fermions: $O\!\left(\dfrac{1}{\alpha\log(e + 1/\alpha)}\right)$ | Strictly NN driven ($R=1, d_0=6$): $\ge \dfrac{1}{100\,\alpha}$ $\implies$ **unconditional $\Omega(\log(1/\alpha))$ separation** |

## Key Proof Ingredients

1. **Exact Skew-Hermitian Combes–Thomas Propagation & Covariance Path Sum (Theorem 1 UB):** Using the exact Hermitian-part identity $[S_\kappa]_{uv} = \sinh(\kappa(u-v)) h_{uv}$ (diagonal on-site terms vanish identically) and exact path sum $\sum_z e^{-\kappa(|x-z|+|y-z|)}$, we obtain optimal factorial decay $\|\Gamma_{xy}(t)\|_{\mathrm{op}} \le (d+1+R)\exp(-\frac{d}{R}\log\frac{d}{e g_{\mathrm{off}} R t})$ and invert the Eckart–Young Frobenius tail via an elementary Poisson-inversion lemma.
2. **Cauchy–Binet + Hook-Length + RSK + 1-Line AM–GM Lower Bound (Theorem 1 LB):** On a strictly nearest-neighbor ($R=1, d_0=4$) two-rail static XX chain, Parseval–Hölder gives $\Omega(t)$ on a Néel rail, while an 8-line Cauchy–Binet Schur expansion + Young-diagram hook monotonicity + RSK + AM–GM superfactorial bound proves $\det[J_{k+i-j}(1)]_{0 \le i,j < k} \ge (2 - e^{1/4})(2k)^{-k^2}$ for all $k \ge 1$, giving the matching $\Omega(\frac{1}{\alpha\log(e+1/\alpha)})$ lower bound on a domain-wall rail.
3. **Total-Degree Left-Commutator Truncation & Exact Poisson Cut-Count (Theorems 2 & 3):** Width-$R$ super-site coarse-graining yields $K_\eta \le \kappa \ell e^\eta$ for every $\eta > 0$, giving factorial cut-count tail $s_Q \asymp t + \frac{L}{\ell\log(e + L/(t\ell))}$. Replacing per-factor commutator truncation $[(n+1)R_Q]^s$ by our **Total-Degree Left-Commutator Truncation Lemma** ($\binom{M+s-1}{s}\binom{N+s}{s}R_Q^s$) removes both $\log^2(1/\alpha)$ in fixed-time static bounds and $\log(e+t)$ in long-time static bounds; in driven dynamics, the factorial cut-count denominator cancels $\mathfrak{b}_Q(J) = O(\log L)$ identically inside the optimized shell-rank factor of `arXiv:2609.27497`, removing all three $\log^3(1/\alpha)$ factors for $t \le c_0 \alpha^{-3/4}$.
4. **Strictly Nearest-Neighbor Driven Protocol & Local-Projection Weyl Inequality (Theorem 4):** A 2-local nearest-neighbor ($R=1, d_0=6$, bond norm $\le 1$) sequential encoder/cut-pulse protocol paired with the exact operator inequality $P_{\mathcal{F},A}\rho_A P_{\mathcal{F},A} \succeq a_b^2 \sigma_{\mathrm{flag}}$ gives $E_\alpha(1) \ge (b-1)\log 2 - \frac{\log 5}{1-\alpha} - \frac{\alpha}{1-\alpha}(8b^2 + 85)$, yielding $E_\alpha(1) \ge \frac{1}{100\alpha}$ ($\alpha \le 1/700$) and the unconditional $\Omega(\log(1/\alpha))$ separation from all finite-range free fermions.

## Remaining Open Frontiers

Section 7 of `proof.md` documents the two crisp remaining sub-questions for strictly finite-range interacting 1D chains:
1. Closing the single $\log(1/\alpha)$ gap in fixed-time static interacting chains ($\Omega(\frac{1}{\alpha\log(1/\alpha)})$ vs our log-free $O(1/\alpha)$).
2. Resolving the fixed-time driven $1/\alpha$ vs $1/\alpha^2$ gap (analyzing the nearest-neighbor bridge/serialization obstruction blocking parallel long-range multi-block constructions).

## Files in This Repository

- `proof.md` — Complete, self-contained mathematical proof of Lemmas 2.1–2.4, Proposition 4.1, Theorems 1–4, Corollary 6.1, and open-frontier analysis.
- `verify_all.py` — Independent Python + 60/240-digit `mpmath` verification suite (6 comprehensive suites checking random time-dependent Majorana Hamiltonians, Cauchy–Binet/hook-length/AM–GM bounds, finite-chain matrix exponentials, total-degree matrix factorization, all-regime $(t, \alpha)$ cutoffs, full-Hilbert-space unitary simulations for Theorem 4, and 240-digit Hankel benchmarks).
- `verification_output.txt` — Full recorded output of `verify_all.py` (all 6 suites pass with zero errors).
- `log.md` — Chronological research and verification log recording false starts, bugs caught during auditing, and verified results.
- `trace/session_trajectory_redacted.jsonl` — Redacted agent session trajectory showing how the proofs and verifications developed.
- `issue.md` — Formatted Physics Commons Solution Issue draft.

## Reproduction

Requirements: Python 3 with `numpy`, `scipy`, `mpmath`.

```bash
python3 verify_all.py
```

Completes in ~4 seconds with zero errors.

## Sources Used

1. H. Mackay, D. Kim, T. V. Vu, and T. Kuwahara, *Optimal low-rank compression of quantum dynamics* (2026): https://arxiv.org/abs/2609.27497
2. D. Toniolo and S. Bose, *The dynamical $\alpha$-Rényi entropies of local Hamiltonians grow at most linearly in time* (2024/2025): https://arxiv.org/abs/2408.00743
3. D. Kim, Y. Kimura, H. Mackay, Y. Mitsuhashi, H. Nishikawa, C. Rubiliani, C. Shang, A. Ukai, and T. Kuwahara, *Spectral Small-Incremental-Entangling: Breaking Quasi-Polynomial Complexity Barriers in Long-Range Interacting Systems* (2025): https://arxiv.org/abs/2509.12014
4. Physics Commons, PC-5540: https://openrsi.foundation/openrsi-physics/#commons/p/PC-5540
