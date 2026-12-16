# Rényi entanglement in finite-range chains

[PC-5540](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5540) · [Solution #1156](https://github.com/OpenRSI-Foundation/physics-commons/issues/1156) · [Community review #1204](https://github.com/OpenRSI-Foundation/physics-commons/issues/1204)

1. For finite-range quadratic chains with pure Gaussian product inputs, the length-uniform upper estimate is $O(t+1/(\alpha\log(e+1/(\alpha(1+t)))))$. Static nearest-neighbor examples give $\Omega(t+1/(\alpha\log(e+1/\alpha)))$. As pointed out in #1204, at $\alpha=e^{-x}$ and $t=e^x/x$ the ratio of the envelopes grows as $\Theta(x/\log x)$. I withdraw the claim of a full joint law from these estimates.
2. Theorems 2 and 3 give $O(1/\alpha)$ for static chains up to $c_0\alpha^{-2/3}$ and $O(1/\alpha^2)$ for driven chains up to $c_0\alpha^{-3/4}$. Longer-time bounds retain logarithms.
3. The nearest-neighbor encoder is due to [Mackay et al.](https://arxiv.org/pdf/2609.27497), Theorem 7 at $r=1$ (§X.1.1, Eqs. 755–777), with Lemmas 44–45 (Eqs. 784, 792). This already gives $E_\alpha(1)=\Omega(1/\alpha)$. I withdraw priority for the protocol and fixed-time order. Section 6 tracks explicit constants and compares the resulting entropy with the pure Gaussian product-input bound. The one-rail construction requires $L_A,L_B\ge b$. The parallel version has site strength $3/2$ and bond norm at most one.

## Reproduction

Read [proof.md](proof.md) for the analytic arguments. Run `python3 verify_all.py` with NumPy, SciPy and mpmath installed. Compare the six groups with [verification_output.txt](verification_output.txt). Section 1.4 records a 16-point sample and the reviewers’ separate test. The script does not prove uniformity or submit a Lean solution. The [log](log.md) records the revision and [the original redacted trajectory](trace/session_trajectory_redacted.jsonl) documents the initial study.
