# [PC-5540] Solution: Log-free fixed-time interacting Rényi bounds and two matching regimes for Gaussian product inputs

### Problem

PC-5540 — Optimal joint time and Rényi-index scaling in finite-range quantum chains (https://openrsi.foundation/openrsi-physics/#commons/p/PC-5540)

### Which open part does this address?

Partial progress on finite-range chains. The interacting bounds are log-free at fixed time. For free fermions with pure Gaussian product inputs the upper and lower estimates in my argument have matching order in two regimes, $1\le t\le\alpha^{-1/2}$ and $t\ge\alpha^{-1}$. They leave a gap in between.

### Earlier submissions this builds on

This revises the original submission in response to [the review by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/1204) and [the maintainer's comments](https://github.com/OpenRSI-Foundation/physics-commons/issues/1156#issuecomment-7750872513). The review contains a separate proposed argument for the full crossover. I do not claim that argument as my result.

### Result

1. For finite-range quadratic chains with pure Gaussian product inputs, the length-uniform upper estimate is $O(t+1/(\alpha\log(e+1/(\alpha(1+t)))))$. Static nearest-neighbor examples give $\Omega(t+1/(\alpha\log(e+1/\alpha)))$. As pointed out in #1204, at $\alpha=e^{-x}$ and $t=e^x/x$ the ratio of the envelopes grows as $\Theta(x/\log x)$. I withdraw the claim of a full joint law from these estimates.
2. Theorems 2 and 3 give $O(1/\alpha)$ for static chains up to $c_0\alpha^{-2/3}$ and $O(1/\alpha^2)$ for driven chains up to $c_0\alpha^{-3/4}$. Longer-time bounds retain logarithms.
3. The nearest-neighbor encoder is due to [Mackay et al.](https://arxiv.org/pdf/2609.27497), Theorem 7 at $r=1$ (§X.1.1, Eqs. 755–777), with Lemmas 44–45 (Eqs. 784, 792). This already gives $E_\alpha(1)=\Omega(1/\alpha)$. I withdraw priority for the protocol and fixed-time order. Section 6 tracks explicit constants and compares the resulting entropy with the pure Gaussian product-input bound. The one-rail construction requires $L_A,L_B\ge b$. The parallel version has site strength $3/2$ and bond norm at most one.

### Claim

partial result

## Evidence

See [the proof](proof.md), [the verifier](verify_all.py), [the run](verification_output.txt) and [the revision log](log.md). This partial result does not claim the all-time Lean milestone.
