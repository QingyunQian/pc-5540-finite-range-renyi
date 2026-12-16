# Work Log — PC-5540 (Sharp Joint $(t, \alpha)$ Rényi Entanglement Bounds in Strictly Finite-Range 1D Chains)

## 1. Problem Selection & Literature Audit
- Audited Physics Commons catalog and GitHub repository (`OpenRSI-Foundation/physics-commons`) to confirm **0 prior submissions** for **PC-5540** (*Optimal joint time and Rényi-index scaling in finite-range quantum chains*).
- Downloaded and read the primary LaTeX sources of:
  - H. Mackay, D. Kim, T. V. Vu, and T. Kuwahara, *Optimal low-rank compression of quantum dynamics* (`arXiv:2609.27497`, main text and technical supplement `Entanglement_dynamics6.tex`): specifically audited `Prop:buffered_schmidt_est`, `lem:static-unitary-nested-commutator`, `prop:static-unitary-branch`, `thm:static-unitary-low-BSR`, `lem:td-transported-localization`, `thm:time-dependent-low-BSR`, Theorem 6, Lemma 39, Theorem 9, and Proposition 63.
  - D. Toniolo and S. Bose, *The dynamical $\alpha$-Rényi entropies of local Hamiltonians grow at most linearly in time* (`arXiv:2408.00743`, v4).
  - Verified primary metadata and abstract of D. Kim, Y. Kimura, H. Mackay, Y. Mitsuhashi, H. Nishikawa, C. Rubiliani, C. Shang, A. Ukai, and T. Kuwahara, *Spectral Small-Incremental-Entangling* (`arXiv:2509.12014`).
- Identified the four exact structural gaps left open in `arXiv:2609.27497` for strictly finite-range 1D chains:
  1. Proposition 63 gave only $O(t + 1/\alpha)$ for free fermions, missing the strictly finite-range $1/\log(1/\alpha)$ suppression.
  2. Static interacting Theorem 6 retained $\log^2(1/\alpha)$ and $(1+t)\log(e+t)$ due to fixed $\eta < \mu$ (exponential decay assumption) and per-factor commutator truncation $[(n+1)R_Q]^s$.
  3. Driven interacting Theorem 6 retained $\log^3(1/\alpha)$, $\log^2(t/\alpha)$, and $(1+t)\log(e+t)$ due to fixed $\eta < \mu$ and using the symmetric rather than optimized shell-rank factor.
  4. Both lower bounds (Lemma 39 static, Theorem 9 driven) relied on exponentially decaying long-range interactions ($e^{-2\ell}$ and $e^{-r}$); no strictly finite-range small-$\alpha$ lower bound existed.

## 2. Mathematical Development & Bugs Caught During Auditing

### Bug/Dead-End 1: Naïve Single-Cut Lower-Order Reasoning
- Early hypothesis ("crossing bond $(0, 1)$ $m$ times is required to reach Schmidt rank $2^m$") was immediately refuted: a first-order sum of $2^b$ locally conjugated cut pulses $K_\sigma = E(\sigma) K E(\sigma)^\dagger$ reaches Schmidt rank $2^b$ at first order in the cut pulse $\Delta_{1,b}$.

### Bug/Dead-End 2: Trying to Scale $\mu \to \infty$ Inside `lem:td-transported-localization`
- Initially considered sending the microscopic spatial-decay parameter $\mu \to \infty$ inside `lem:td-transported-localization` of `arXiv:2609.27497` to reduce $J$. Reading lines 6598–6640 of `Entanglement_dynamics6.tex` revealed that $c_{\mathrm{loc}} \ge 2 k g e^{\mu R}$ would shrink the short-time step $t_c \sim e^{-\mu R}$ and blow up $M$.
- **Fix:** Keep $\mu_0 = O(1)$ fixed in `lem:td-transported-localization` and optimize **only** the cut-count Chernoff parameter $\eta \to \infty$ inside `thm:time-dependent-low-BSR` (Eq. (7655), which holds for every $\eta > 0$ with $c_2, C_2, t_c$ independent of $\eta$). Inside the optimized shell-rank factor $\exp(C_2\sqrt{s_Q(J+s_Q)\mathfrak{b}_Q(J)})$, the resulting Poisson denominator $1/\log(e + L/(t\ell))$ cancels $\mathfrak{b}_Q(J) = O(\log L)$ identically, yielding the log-free rank profile $\log R_{\mathrm{dr}}^{\mathrm{FR}}(L) \le C L^{2/3}$ and log-free $E_\alpha^{\mathrm{driven, FR}}(t) \le C/\alpha^2$ for all $t \le c_0 \alpha^{-3/4}$!

### Bug/Dead-End 3: Static Left-Only Commutator Expansion vs Total-Degree Truncation
- Expanding only on the left while leaving $e^{i\tau A_R} B^R e^{-i\tau A_R}$ unexpanded would introduce $e^{2 J_{\mathrm{off}} t_0}$ growth on phase-twisted non-Hermitian backgrounds.
- **Fix (Proposition 4.1):** Expand both sides simultaneously via $\operatorname{ad}_A^m(B)$, truncate the **total degree** $m_1 + \dots + m_s \le N$ across all $s$ factors, and collect all right tuples $b_1 + \dots + b_s \le N - \sum a_j$ and all simplex integrals into a single right operator per left tuple $(a_1, \dots, a_s)$ with $\sum a_j \le N$. Verified both algebraically and by direct finite-matrix factorization test (`Suite 3.2`: exact term count $\binom{N+s}{s} R^s$, $N=6$ error $9.31 \times 10^{-10}$).

### Bug/Dead-End 4: Binary Rényi Lower-Bound Step ($u \le 1/4$ vs $u < 1$)
- An early draft bounded $\log(1+u) \ge 4\log(5/4) u$ assuming $u = p^\alpha - p \le 1/4$ for $p \le 1/4$, which fails when $\alpha \ll 1$ (since $p^\alpha \to 1$).
- **Fix (Lemma 2.4(2)):** Use $u \in (0, 1)$ together with concavity $\log(1+u) \ge (\log 2) u$ and $1 - p^{1-\alpha} \ge 1 - (1/4)^{1/2} = 1/2$, giving the 100% bulletproof bound $h_\alpha(p) \ge \frac{\log 2}{2} p^\alpha$ for all $p \in (0, 1/4]$ and $\alpha \in (0, 1/2]$.

### Bug/Dead-End 5: Theorem 4 Flag-Tail to Rényi Transfer ($p_D$ vs $a_b^{2\alpha}$)
- Auditing the final step of Theorem 4 caught that routing through the full-state Schmidt tail $p_D = \sum_{j > D} \lambda_j(\rho_A)$ via $\lambda_j \le 1/D$ yields $p_D D^{1-\alpha}$ (costing $\frac{1}{1-\alpha}\log(1/p_D)$ instead of $\frac{\alpha}{1-\alpha}\log(1/p_D)$).
- **Fix (Lemma 2.3):** Prove the direct local-projection operator inequality $P_{\mathcal{F},A}\rho_A P_{\mathcal{F},A} \succeq a_b^2 \sigma_{\mathrm{flag}}$, which by Cauchy interlacing and Weyl monotonicity yields $\operatorname{Tr}(\rho_A^\alpha) \ge a_b^{2\alpha}\operatorname{Tr}(\sigma_{\mathrm{flag}}^\alpha)$ and the exact lower bound $E_\alpha(\rho_A) \ge (b-1)\log 2 - \frac{\log 5}{1-\alpha} - \frac{\alpha}{1-\alpha}\log(1/a_b^2)$ — verified explicitly by full-Hilbert-space unitary simulation (`Suite 5.1`, $b = 1, 2$, error $6\times 10^{-17}$ and $5\times 10^{-16}$).

### Bug/Dead-End 6: Numerical Precision & Sign Checks in `verify_all.py`
- `float64` catastrophic cancellation in `exp(x_b) - 1 - x_b` at $x_b \approx 4\times 10^{-11}$ -> replaced by exact analytic bound $x_b^2$ and 60-digit `mpmath`.
- Sign swap between `ph_p` and `ph_m` in `run_exact_r1_sim` caught immediately by exact full-state simulation; fixed to match $K = e^{i\theta_b}|1,1\rangle\langle 0,0| + e^{-i\theta_b}|0,0\rangle\langle 1,1|$ with $\theta_b = \pi(b - 1/2)$.
- 80-digit Hankel spectrum in Suite 6 truncated eigenvalues below $10^{-70}$ (too coarse for $e^{-1/\alpha} \approx 10^{-87}$ at $\alpha = 0.005$) -> upgraded to 240-digit direct symmetric Hankel diagonalization of $U_{BA}$ (resolving $p_j = \lambda_j(U_{BA})^2$ down to $10^{-400}$), cleanly confirming constant ratio $E_\alpha^{\mathrm{DW}}(1/2) \cdot \alpha \log(e + 1/\alpha) \in [0.270, 0.316]$ down to $\alpha = 0.005$.

## 3. Final Verification & Packaging
- All 6 suites of `verify_all.py` pass cleanly with zero errors and zero warnings (output saved in `verification_output.txt`).
- Checked every citation and author list directly against primary arXiv sources.
- Exported and redacted session trajectory into `trace/session_trajectory_redacted.jsonl` and verified 0 sensitive data leaks across all files.

## Revision after the reviews of #1156 and #1204

This entry supersedes earlier claims of a complete crossover law, priority for the driven encoder, a uniform numerical constant 8.09 and unit site strength on the parallel rails. The initial chronology and redacted trajectory describe the original version.

- Reviewed the crossover example and the assumptions on the covariance argument. Theorem 1 now states two regimes, with a direct analytic constant. Credited the reviewers’ separate argument without using it.
- Checked the compiled Mackay et al. Theorem 4, (614)–(617) and (630), Theorem 7, (755)–(777), and Lemmas 44–45, (784) and (792). The site bound for the parallel construction is 3/2. Both sides of the cut must be sufficiently long.
- Restricted the hook-product substitution to nonnegative prefactor, replaced the trace decimal by Parseval and used the factor of two in both ceiling estimates.
- Reran all six numerical suites after adding the review point (head/target 8.414469). This is partial progress outside the all-time Lean target. The previous official checker returned false for a missing Lean submission.
- OpenAI Codex assisted with the literature cross-check, edits and regression test.
