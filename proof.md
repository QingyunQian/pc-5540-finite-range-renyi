# Rényi entanglement on finite-range chains: interacting upper bounds and two matching Gaussian regimes (PC-5540)

## 1. Problem Formulation and Summary of Results

We consider finite one-dimensional quantum lattice chains $\Lambda = \{-L_A + 1, \dots, 0, 1, \dots, L_B\} \subset \mathbb{Z}$ ($L_A, L_B \ge 1$) with fixed local Hilbert space dimension $d_0 \ge 2$, partitioned across the cut between sites $0$ and $1$ into $A = \{-L_A + 1, \dots, 0\}$ and $B = \{1, \dots, L_B\}$. A Hamiltonian
$$H(t) = \sum_{X \subset \Lambda} h_X(t)$$
is **strictly finite-range** with range $R \ge 1$ and uniform local strength $g > 0$ if every nonzero interaction term $h_X(t)$ is Hermitian, supported on a subset $X$ with $\operatorname{diam}(X) = \max_{x,y \in X} |x - y| \le R$ (hence $|X| \le R + 1$), piecewise continuous (or measurable) in time $t \ge 0$, and satisfies the uniform $g$-extensivity condition
$$\sup_{t \ge 0} \max_{i \in \Lambda} \sum_{X \ni i} \|h_X(t)\|_{\mathrm{op}} \le g.$$
Starting from any pure product state $|\psi_0\rangle = \bigotimes_{x \in \Lambda} |\phi_x\rangle$, let $|\psi(t)\rangle = U_{0 \to t} |\psi_0\rangle$ be the time-evolved state under $U_{0 \to t} = \mathcal{T}\exp\!\big(-i \int_0^t H(s)\,ds\big)$ (which reduces to $e^{-i t H}$ in the **static** case $H(t) \equiv H$), and let $\rho_A(t) = \operatorname{Tr}_B(|\psi(t)\rangle\langle\psi(t)|)$. For Rényi index $0 < \alpha < 1/2$, the entanglement Rényi entropy across $(0, 1)$ is
$$E_\alpha(t) := \frac{1}{1 - \alpha} \log \operatorname{Tr}\!\big(\rho_A(t)^\alpha\big).$$

Upper bounds are uniform in the two chain lengths. Lower bounds are constructions on sufficiently long chains for each $(t,\alpha)$. In the quadratic upper bound the initial product state must also be Gaussian. The strength of a bond and the sum of strengths incident on a site are different constraints.

### Comparison with Prior Literature

We compare our estimates with the following results. The fixed-time driven lower bound already follows from the single-pair construction of Mackay, Kim, Vu and Kuwahara. The multi-pair protocol in their Theorem 9 uses longer bonds.

| Source | Regime | Upper Bound on $E_\alpha(t)$ ($t \ge 1, 0 < \alpha < 1/2$) | Strictly Finite-Range Lower Bound |
|---|---|---|---|
| Toniolo–Bose (`arXiv:2408.00743`, Thm. 1) | Static & driven | $O\!\big(d_0^{1/\alpha - 1}\, t\big)$ | — |
| Kim–Kuwahara et al. (`arXiv:2509.12014`, Sec. IX, Lem. 22) | Static & driven | $O(t / \alpha)$ | — |
| Mackay–Kim–Vu–Kuwahara (`arXiv:2609.27497`, Thm. 6, Prop. 63, Lem. 39, Thm. 9) | Free fermions | $O(t + 1/\alpha)$ | We make no priority claim for the lower bound. |
| Mackay–Kim–Vu–Kuwahara (`arXiv:2609.27497`, Thm. 6) | Static interacting | $O\!\left(t \log(e+t) + \dfrac{1}{\alpha}\log^2\!\left(e + t + \dfrac{1}{\alpha}\right)\right)$ | Long-range $e^{-2\ell}$ only |
| Mackay–Kim–Vu–Kuwahara (`arXiv:2609.27497`, Thm. 6) | Driven interacting | $O\!\left(t \log(e+t) + \dfrac{t}{\alpha}\log^2\!\left(e + \dfrac{t}{\alpha}\right) + \dfrac{1}{\alpha^2}\log^3\!\left(e + t + \dfrac{1}{\alpha^2}\right)\right)$ | Theorem 7 at $r=1$, with Lemmas 44–45, already gives nearest-neighbor $\Omega(1/\alpha)$ at $t=1$. |
| **This work — Theorem 1** | **Quadratic, pure Gaussian product inputs** | **$O\!\left(t + \dfrac{1}{\alpha \log(e + \frac{1}{\alpha(1+t)})}\right)$** (and $O(t^{2\alpha/R})$ as $t \to 0^+$) | **$\Omega\!\left(t + \dfrac{1}{\alpha \log(e + 1/\alpha)}\right)$** ($R = 1, d_0 = 4$, static!) |
| **This work — Theorem 2** | **Static interacting** | **$O\!\left(\dfrac{1}{\alpha}\right)$** for $t \le c_0 \alpha^{-2/3}$ (**log-free!**); $O\!\left(\dfrac{1}{\alpha}\log(e+\frac{1}{\alpha})\right)$ crossover; **$O\!\left(t\log(e+\frac{1}{\alpha})\right)$** for $t \ge C_2/\alpha$ (**linear in $t$!**) | $\Omega\!\left(t + \dfrac{1}{\alpha \log(e + 1/\alpha)}\right)$ ($R = 1, d_0 = 4$) |
| **This work — Theorem 3** | **Driven interacting** | **$O\!\left(\dfrac{1}{\alpha^2}\right)$** for $t \le c_0 \alpha^{-3/4}$ (**log-free!**); $O\!\left(\dfrac{1}{\alpha^2}\log(e+\frac{1}{\alpha})\right)$ crossover; **$O\!\left(\dfrac{t}{\alpha}\log(e+\frac{t}{\alpha})\right)$** for $t \ge C_2/\alpha$ | **$\Omega\!\left(t + \dfrac{1}{\alpha}\right)$** ($R = 1, d_0 = 12, g=3/2$; $d_0 = 6, g=1$ at fixed $t = 1$) |
| **This work — Corollary 6.1** | **Separation at fixed $t = 1$** | Quadratic, pure Gaussian product inputs $\le O\!\left(\dfrac{1}{\alpha\log(e+1/\alpha)}\right)$ | Strictly NN interacting driven $\ge \dfrac{1}{100\,\alpha}$ ($\alpha \le 1/700$) $\implies$ **$\Omega(\log(1/\alpha))$ separation** |

### Main Contributions

1. **Theorem 1.** For pure Gaussian product inputs the two envelopes in the table have matching order for $1\le t\le\alpha^{-1/2}$ and for $t\ge\alpha^{-1}$. Our proof leaves the intermediate window open. The upper proof uses skew-symmetric propagation and the covariance path sum. The lower proof uses a Néel rail and Bessel minors on a domain-wall rail.
2. **Theorem 2 (Log-Free Fixed-Time & Linear-in-$t$ Static Interacting Upper Bound):** Combining width-$R$ super-site coarse-graining, an exact Poisson cut-count tail, and a new **Total-Degree Left-Commutator Truncation Lemma** (Proposition 4.1) inside the buffered Schmidt rank (BSR) framework of `arXiv:2609.27497`, we eliminate **both** $\log^2(1/\alpha)$ factors from the fixed-time / small-$\alpha$ static bound (yielding the **log-free** bound $E_\alpha^{\mathrm{static, FR}}(t) \le C/\alpha$ for all $1 \le t \le c_0 \alpha^{-2/3}$), eliminate the $\log(e + t)$ factor in the long-time regime (yielding **strictly linear** growth $E_\alpha^{\mathrm{static, FR}}(t) \le C t \log(e + 1/\alpha)$ for all $t \ge C_2/\alpha$), and shave a full logarithm in the crossover window.
3. **Theorem 3 (Log-Free Fixed-Time & Sharpened Joint Driven Interacting Upper Bound):** Injecting the strictly finite-range Poisson cut-count bound into the optimized driven low-BSR theorem (`thm:time-dependent-low-BSR`, Eq. (617) of `arXiv:2609.27497`) produces an exact cancellation of the 1D basis logarithm $\mathfrak{b}_Q(J) = O(\log L)$ against the factorial cut-count logarithm $1/\log(L/(t\ell))$, yielding a **log-free** rank profile $\log R_{\mathrm{dr}}^{\mathrm{FR}}(L) \le C L^{2/3}$ for $L \ge \max(e^4, c_1 t^4)$. This eliminates **all three** $\log^3(1/\alpha)$ factors in the fixed-time / small-$\alpha$ regime (giving **log-free** $E_\alpha^{\mathrm{driven, FR}}(t) \le C/\alpha^2$ for all $1 \le t \le c_0 \alpha^{-3/4}$), shaves two log powers in the crossover window, and shaves a full log power (and kills $t\log t$) in the long-time regime $t \ge C_2/\alpha$.
4. **Theorem 4 and Corollary 6.1.** Section 6 gives explicit constants for the known nearest-neighbor drive of Mackay et al., Theorem 7 at $r=1$, and compares it with the Gaussian product-input upper bound. We withdraw the claim to have introduced this protocol or first established its $\Omega(1/\alpha)$ fixed-time order.

I thank [Xinglang Zhang and Zhiqing Cui for the community review](https://github.com/OpenRSI-Foundation/physics-commons/issues/1204), including the crossover test, the input qualification, the local-strength count and the auxiliary estimates. The review also gives a separate argument for the full Gaussian crossover and beyond. That argument belongs to the reviewers. Theorem 1 uses only the bounds below.

---

## 2. Elementary Analytical Primitives

We collect four short, completely self-contained lemmas used throughout the paper.

### Lemma 2.1 (Elementary Poisson-Inversion Lemma)

*For every real $A > 0$ and $B \ge 1$, the positive integer*
$$Q := \left\lceil e^2 A + \frac{3 B}{\log(e + B/A)} \right\rceil$$
*satisfies $Q > e A$ and*
$$Q \log\!\left(\frac{Q}{e A}\right) \ge B.$$
*Consequently, $\inf_{\eta > 0} \exp(-\eta Q + A e^\eta) = (e A / Q)^Q \le e^{-B}$ and $\sum_{m > Q} \frac{A^m}{m!} \le (e A / Q)^Q \le e^{-B}$.*

**Proof.**
Minimizing $f(\eta) = -\eta Q + A e^\eta$ over $\eta > 0$ at $e^{\eta_*} = Q/A > e$ gives $f(\eta_*) = -Q \log(Q/(e A))$, and by Chernoff's bound $\sum_{m > Q} \frac{A^m}{m!} \le e^{-\eta_* Q} \sum_{m=0}^\infty \frac{(A e^{\eta_*})^m}{m!} = e^{-\eta_* Q + A e^{\eta_*}} = (e A / Q)^Q$. It remains to show $Q \log(Q/(e A)) \ge B$.

- **Case 1 ($B \le e^2 A$):** Since $Q \ge e^2 A$, we have $Q/(e A) \ge e$, so $\log(Q/(e A)) \ge 1$ and $Q \log(Q/(e A)) \ge Q \ge e^2 A \ge B$.
- **Case 2 ($B > e^2 A$):** Put $u := B/A > e^2$. Then $Q \ge \frac{3 B}{\log(e + u)}$, so $\frac{Q}{e A} \ge \frac{3 u}{e \log(e + u)}$. We claim that
  $$\frac{3 u}{e \log(e + u)} \ge (e + u)^{1/3} \qquad \text{for all } u \ge e^2.$$
  Equivalently, $\phi(u) := 3 u (e + u)^{-1/3} - e \log(e + u) \ge 0$ for $u \ge e^2$. At $u = e^2$,
  $$\phi(e^2) = 3 e^2 (e + e^2)^{-1/3} - e \log(e + e^2) > 10.25 - 6.29 > 0.$$
  For $u \ge e^2$, differentiating gives
  $$\phi'(u) = (e + u)^{-4/3}\big(2 u + 3 e - e(e + u)^{1/3}\big) > 0,$$
  because $(e + u)^{1/3} \le e + u$ and indeed for $u \ge e^2$, $2u + 3e > e(e+u)^{1/3}$ since $(2u/e + 3)^3 > (2u/e)^3 > 8 u^3/e^3 > e + u$. Thus $\phi(u) > 0$ for all $u \ge e^2$, whence $\log(Q/(e A)) \ge \frac{1}{3}\log(e + u)$ and
  $$Q \log\!\left(\frac{Q}{e A}\right) \ge \frac{3 B}{\log(e + u)} \cdot \frac{1}{3}\log(e + u) = B. \qquad \square$$

### Lemma 2.2 (Rényi Entropy from Rank-Error Envelopes)

*Let $|\psi\rangle \in \mathcal{H}_A \otimes \mathcal{H}_B$ be a pure state with reduced state $\rho_A = \operatorname{Tr}_B(|\psi\rangle\langle\psi|)$. Suppose $\Phi : \mathbb{N} \to [0, \infty)$ is non-decreasing and for every integer $L \ge 1$ there exists a vector $|\widetilde\psi_L\rangle$ of Schmidt rank $\le e^{\Phi(L)}$ with $\||\psi\rangle - |\widetilde\psi_L\rangle\|_2 \le e^{-L}$. Then for every $\alpha \in (0, 1/2)$ and every integer $L_0 \ge 1$ such that*
$$(1 - \alpha)\,\Phi(L + 1) \le \alpha L \qquad \text{for all } L \ge L_0,$$
*one has*
$$E_\alpha(\rho_A) \le \Phi(L_0) + \frac{\log(4/\alpha)}{1 - \alpha}.$$

**Proof.**
Let $\lambda_1 \ge \lambda_2 \ge \dots \ge 0$ be the eigenvalues of $\rho_A$ (squared Schmidt coefficients of $|\psi\rangle$), and set $r_L := \lfloor e^{\Phi(L)} \rfloor$. By the Eckart–Young–Mirsky theorem, the best approximation to $|\psi\rangle$ of Schmidt rank at most $r_L$ has $\ell_2$-error $\big(\sum_{j > r_L} \lambda_j\big)^{1/2}$, so
$$\sum_{j > r_L} \lambda_j \le \||\psi\rangle - |\widetilde\psi_L\rangle\|_2^2 \le e^{-2L} \qquad (\forall L \ge 1).$$
Partition the indices $j \ge 1$ into $\{1, \dots, r_{L_0}\}$ and the blocks $\{r_{L_0 + m} + 1, \dots, r_{L_0 + m + 1}\}$ ($m \ge 0$). Applying Hölder's inequality $\sum_{j \in S} \lambda_j^\alpha \le |S|^{1 - \alpha} \big(\sum_{j \in S} \lambda_j\big)^\alpha$ to each piece gives
$$\operatorname{Tr}(\rho_A^\alpha) \le r_{L_0}^{1 - \alpha} + \sum_{m=0}^\infty r_{L_0 + m + 1}^{1 - \alpha} \left(\sum_{j > r_{L_0 + m}} \lambda_j\right)^\alpha \le e^{(1 - \alpha)\Phi(L_0)} + \sum_{m=0}^\infty e^{(1 - \alpha)\Phi(L_0 + m + 1) - 2\alpha(L_0 + m)}.$$
By hypothesis, $(1 - \alpha)\Phi(L_0 + m + 1) - 2\alpha(L_0 + m) \le -\alpha(L_0 + m)$ for all $m \ge 0$. Using $1 - e^{-\alpha} \ge \alpha - \alpha^2/2 > \alpha/2$ for $\alpha \in (0, 1/2)$,
$$\sum_{m=0}^\infty e^{-\alpha(L_0 + m)} = \frac{e^{-\alpha L_0}}{1 - e^{-\alpha}} \le \frac{2}{\alpha}.$$
Since $\log(X + Y) \le \max(\log X, \log Y) + \log 2$ and $\Phi(L_0) \ge 0$, $\log(2/\alpha) > 0$, we obtain
$$\log \operatorname{Tr}(\rho_A^\alpha) \le \log\!\left(e^{(1-\alpha)\Phi(L_0)} + \frac{2}{\alpha}\right) \le (1 - \alpha)\Phi(L_0) + \log\!\left(\frac{4}{\alpha}\right).$$
Dividing by $1 - \alpha$ yields the claim. $\square$

### Lemma 2.3 (Local-Projection Weyl Inequality for Rényi Entropy)

*Let $|\Psi\rangle \in \mathcal{H}_A \otimes \mathcal{H}_B$ be a unit vector with $\rho_A = \operatorname{Tr}_B(|\Psi\rangle\langle\Psi|)$, and let $P_{\mathcal{F}} = P_{\mathcal{F}, A} \otimes P_{\mathcal{F}, B}$ be a product orthogonal projection onto $\mathcal{H}_{\mathcal{F}, A} \otimes \mathcal{H}_{\mathcal{F}, B}$. Suppose $a := \|P_{\mathcal{F}} |\Psi\rangle\|_2 > 0$, set $|\hat\psi_{\mathrm{flag}}\rangle := a^{-1} P_{\mathcal{F}} |\Psi\rangle$, and let $\sigma_{\mathrm{flag}} := \operatorname{Tr}_B(|\hat\psi_{\mathrm{flag}}\rangle\langle\hat\psi_{\mathrm{flag}}|)$. Then:*
1. $P_{\mathcal{F}, A} \rho_A P_{\mathcal{F}, A} \succeq a^2 \sigma_{\mathrm{flag}}$ as positive semidefinite operators on $\mathcal{H}_A$.
2. For every $0 < \alpha < 1$, $\operatorname{Tr}(\rho_A^\alpha) \ge a^{2\alpha} \operatorname{Tr}(\sigma_{\mathrm{flag}}^\alpha)$, and hence
   $$E_\alpha(\rho_A) \ge E_\alpha(\sigma_{\mathrm{flag}}) - \frac{\alpha}{1 - \alpha} \log\!\left(\frac{1}{a^2}\right).$$

**Proof.**
For any $|v\rangle \in \mathcal{H}_A$, because $P_{\mathcal{F}, B}$ is an orthogonal projection ($\|P_{\mathcal{F}, B} w\|_2 \le \|w\|_2$),
$$\langle v | P_{\mathcal{F}, A} \rho_A P_{\mathcal{F}, A} | v \rangle = \|(\langle v | P_{\mathcal{F}, A} \otimes I_B) |\Psi\rangle\|_2^2 \ge \|(\langle v | P_{\mathcal{F}, A} \otimes P_{\mathcal{F}, B}) |\Psi\rangle\|_2^2 = a^2 \langle v | \sigma_{\mathrm{flag}} | v \rangle,$$
proving (1). Let $r = \operatorname{rank}(P_{\mathcal{F}, A})$. By Cauchy's interlacing theorem for the compression $P_{\mathcal{F}, A}\rho_A P_{\mathcal{F}, A}$ and Weyl's monotonicity theorem applied to (1), the decreasingly ordered eigenvalues satisfy
$$\lambda_j(\rho_A) \ge \lambda_j(P_{\mathcal{F}, A}\rho_A P_{\mathcal{F}, A}) \ge a^2 \lambda_j(\sigma_{\mathrm{flag}}) \qquad (j = 1, \dots, r).$$
Raising to power $\alpha \in (0, 1)$ and summing over $j = 1, \dots, r$ gives $\operatorname{Tr}(\rho_A^\alpha) \ge \sum_{j=1}^r \lambda_j(\rho_A)^\alpha \ge a^{2\alpha} \operatorname{Tr}(\sigma_{\mathrm{flag}}^\alpha)$. Taking $\frac{1}{1-\alpha}\log(\cdot)$ gives (2). $\square$

### Lemma 2.4 (Elementary Binary Entropy Bounds)

*Let $h_1(p) := -p\log p - (1-p)\log(1-p)$ and $h_\alpha(p) := \frac{1}{1-\alpha}\log(p^\alpha + (1-p)^\alpha)$ for $p \in [0, 1]$, $\alpha \in (0, 1)$.*
1. *For all $p \in [0, 1]$, $h_1(p) \ge (4\log 2)\, p(1 - p)$.*
2. *For all $p \in (0, 1/4]$ and $\alpha \in (0, 1/2]$, $h_\alpha(p) \ge \frac{\log 2}{2}\, p^\alpha$.*
3. *For all $p \in [0, 1/2]$ and $\alpha \in (0, 1/2]$, $h_\alpha(p) \le \min\!\big(\log 2,\; \frac{p^\alpha}{1 - \alpha}\big)$.*

**Proof.**
(1) Write $p = (1 - x)/2$ with $x \in [-1, 1]$, so $4 p(1-p) = 1 - x^2$. Expanding $(1 \pm x)\log(1 \pm x)$ in powers of $x$ gives
$$h_1\!\left(\frac{1-x}{2}\right) = \log 2 - \sum_{m=1}^\infty \frac{x^{2m}}{2m(2m-1)} \ge \log 2 - x^2 \sum_{m=1}^\infty \frac{1}{2m(2m-1)} = (\log 2)(1 - x^2) = (4\log 2) p(1-p),$$
using $x^{2m} \le x^2$ and $\sum_{m=1}^\infty \frac{1}{2m(2m-1)} = \sum_{m=1}^\infty (\frac{1}{2m-1} - \frac{1}{2m}) = \log 2$.

(2) Since $1/(1-\alpha) \ge 1$ and $(1-p)^\alpha \ge 1 - p$, we have $h_\alpha(p) \ge \log(1 + u)$ with $u := p^\alpha - p \in (0, 1)$. Concavity of $\log(1+u)$ on $[0, 1]$ gives $\log(1+u) \ge (\log 2) u$. Since $p \le 1/4$ and $1 - \alpha \ge 1/2$, we have $p^{1-\alpha} \le (1/4)^{1/2} = 1/2$, so $u = p^\alpha(1 - p^{1-\alpha}) \ge \frac{1}{2} p^\alpha$, whence $h_\alpha(p) \ge \frac{\log 2}{2} p^\alpha$.

(3) Concavity of $x \mapsto x^\alpha$ gives $p^\alpha + (1-p)^\alpha \le 2(1/2)^\alpha = 2^{1-\alpha}$, so $h_\alpha(p) \le \log 2$. Also $(1-p)^\alpha \le 1$ gives $\log(p^\alpha + (1-p)^\alpha) \le \log(1 + p^\alpha) \le p^\alpha$. $\square$

---

## 3. Quadratic fermions with pure Gaussian product inputs

Consider a finite 1D fermionic chain $\Lambda = \{-L_A + 1, \dots, L_B\}$ with $r_f \ge 1$ fermionic modes ($2 r_f$ Majorana operators $\gamma_x \in \mathbb{C}^{2r_f}$, $\{\gamma_{x,a}, \gamma_{y,b}\} = 2\delta_{xy}\delta_{ab}$) per site, evolving under any (static or time-dependent) strictly finite-range quadratic Hamiltonian
$$H(t) = \frac{i}{4} \sum_{x, y \in \Lambda} \gamma_x^T h_{xy}(t) \gamma_y,$$
where $h_{xy}(t) \in \mathbb{R}^{2r_f \times 2r_f}$, $h_{yx}(t) = -h_{xy}(t)^T$, $h_{xy}(t) = 0$ for $|x - y| > R$, and the off-diagonal local strength is uniformly bounded:
$$\sup_{t \ge 0} \max_{x \in \Lambda} \sum_{y \neq x} \|h_{xy}(t)\|_{\mathrm{op}} \le g_{\mathrm{off}}.$$
(On-site skew-symmetric terms $h_{xx}(t)$ may be **arbitrarily large**; they drop out identically from the propagation bound below.)

### Theorem 1 (two matching regimes for finite-range free fermions)

1. **(Upper Bound — Static & Arbitrarily Driven):** Starting from any pure product Gaussian state $|\psi_0\rangle = \bigotimes_{x \in \Lambda} |\phi_x\rangle$, for **all** $t > 0$ and **all** $0 < \alpha < 1/2$ (uniformly in $L_A, L_B$),
   $$E_\alpha(t) \le r_f (u_* - 1)\log 2 + \frac{r_f K_0^\alpha}{1 - \alpha} \exp\!\left(-\frac{2\alpha u_*}{R}\log\frac{u_*}{\widetilde A}\right)\left(1 + \frac{R}{2\alpha \log(u_*/\widetilde A)}\right),$$
   where $\widetilde A := e^{3/2} g_{\mathrm{off}} R t$, $K_0 := \frac{r_f R^3 (2+R)^2 (R+4)}{4}$, and
   $$u_* := \max\!\left(1,\; \left\lceil e^{5/2} g_{\mathrm{off}} R t + \frac{3 R}{2\alpha \log\!\left(e + \dfrac{1}{2 e^{1/2} g_{\mathrm{off}} \alpha t}\right)} \right\rceil\right).$$
   In particular:
   - For $g_{\mathrm{off}}t\ge 1$ (take a positive upper bound on the rate),
     $$E_\alpha(t) \le C_1(r_f, R)\!\left(g_{\mathrm{off}} t + \frac{1}{\alpha \log\!\left(e + \dfrac{1}{\alpha(1 + g_{\mathrm{off}} t)}\right)}\right),$$
     where one may take $C_1=14r_fR(\log 2+4\sqrt{K_0}/e)$. Suite 1.4 samples 16 points and tests a separate counterexample to the former numerical estimate. It gives no uniform constant.
   - As $t \to 0^+$ at fixed $\alpha \in (0, 1/2)$ (specifically whenever $u_* = 1$ and $\widetilde A < 1/e$), the head vanishes and $E_\alpha(t) \le \frac{2 r_f K_0^\alpha}{1-\alpha}(e^{3/2} g_{\mathrm{off}} R t)^{2\alpha/R} \big(1 + \frac{R}{2\alpha \log(1/\widetilde A)}\big) \to 0$.
2. **(Strictly Nearest-Neighbor Static Lower Bound):** There exists an explicit family of static strictly nearest-neighbor ($R = 1$, $d_0 = 4$, two-rail XX) spin/fermion Hamiltonians on finite chains $\Lambda = \{-L+1, \dots, L\}$ with every bond norm $\le 1$ (hence site strength at most two) and a pure Gaussian product initial state $|\psi_0\rangle$ such that, for every $t \ge 1$, every $0 < \alpha < 1/2$, and every sufficiently large finite length $L \ge L_0(t, \alpha)$,
   $$E_\alpha(t) \ge \frac{\log 2}{4}\, t + \frac{1}{100\,\alpha \log(e + 1/\alpha)}.$$

For $t\in[1,\alpha^{-1/2}]$, $\log(e+1/(\alpha(1+t)))$ is comparable to $\log(e+1/\alpha)$, since $1+t\le2/\sqrt{\alpha}$. For $t\ge\alpha^{-1}$ both estimates have order $t$. These are statements for fixed local parameters encompassing the examples. At smaller positive strength rescale time by a fixed factor when comparing asymptotic orders. In contrast, along $\alpha=e^{-x},\ t=e^x/x$, the lower expression is asymptotic to $2e^x/x$ and the upper expression to $e^x/\log x$. The ratio grows like $x/(2\log x)$. This gap concerns our bounds on the supremum and does not imply a gap in the entropy itself.
**Proof of Part 1 (Upper Bound).**

*Step 1: Exact skew-Hermitian Combes–Thomas / Gronwall propagation.*
Under $H(t)$, the Majorana operators evolve as $\gamma(t) = O(t) \gamma(0)$ where $\dot O(s) = h(s) O(s)$, $O(0) = I$, and $O(t)$ is real orthogonal. Fix any $\kappa \ge 0$ and let $D_\kappa = \bigoplus_{x \in \Lambda} e^{\kappa x} I_{2r_f}$. For any initial vector $w \in \mathbb{R}^{2 r_f |\Lambda|}$, set $v(s) := D_\kappa O(s) D_\kappa^{-1} w$, which obeys $\dot v(s) = M_\kappa(s) v(s)$ with $M_\kappa(s) := D_\kappa h(s) D_\kappa^{-1}$. Because $h_{vu}(s) = -h_{uv}(s)^T$, the symmetric (Hermitian) part $S_\kappa(s) := \frac{1}{2}(M_\kappa(s) + M_\kappa(s)^T)$ has exact $(u, v)$-block
$$[S_\kappa(s)]_{uv} = \frac{1}{2}\big(e^{\kappa(u-v)} h_{uv}(s) + e^{\kappa(v-u)} h_{vu}(s)^T\big) = \frac{1}{2}\big(e^{\kappa(u-v)} - e^{-\kappa(u-v)}\big) h_{uv}(s) = \sinh\!\big(\kappa(u-v)\big)\, h_{uv}(s).$$
Every diagonal block $u = v$ vanishes identically! By the block Schur test (for $z, w \in \bigoplus_u \mathbb{R}^{2r_f}$, $|\langle z, S_\kappa w \rangle| \le \sum_{u,v} \|z_u\|_2 \|[S_\kappa]_{uv}\|_{\mathrm{op}} \|w_v\|_2 \le \max_u \sum_v \|[S_\kappa]_{uv}\|_{\mathrm{op}} \cdot \|z\|_2 \|w\|_2$, since $\|[S_\kappa]_{uv}\|_{\mathrm{op}} = \|[S_\kappa]_{vu}\|_{\mathrm{op}}$), and $|u - v| \le R$ for all nonzero blocks,
$$\|S_\kappa(s)\|_{\mathrm{op}} \le \max_{u \in \Lambda} \sum_{v \neq u} |\sinh(\kappa(u-v))|\,\|h_{uv}(s)\|_{\mathrm{op}} \le g_{\mathrm{off}} \sinh(\kappa R).$$
Hence $\frac{d}{ds}\|v(s)\|_2^2 = 2\langle v(s), S_\kappa(s) v(s)\rangle \le 2 g_{\mathrm{off}} \sinh(\kappa R)\|v(s)\|_2^2$, so Gronwall's lemma gives $\|D_\kappa O(t) D_\kappa^{-1}\|_{\mathrm{op}} \le \exp(g_{\mathrm{off}} t \sinh(\kappa R))$. Repeating with $-\kappa$ yields, for all $x, z \in \Lambda$ and all $\kappa \ge 0$,
$$\|O_{xz}(t)\|_{\mathrm{op}} \le \exp\!\big(g_{\mathrm{off}} t \sinh(\kappa R) - \kappa |x - z|\big).$$

*Step 2: Exact geometric path sum and optimal-$\kappa$ covariance decay.*
The covariance matrix $\Gamma_{ab}(t) := \frac{i}{2}\langle \psi(t) | [\gamma_a, \gamma_b] | \psi(t) \rangle$ satisfies $\Gamma(t) = O(t) \Gamma(0) O(t)^T$, with $\Gamma(0)$ block-diagonal across sites ($\Gamma_{zz'}(0) = 0$ for $z \neq z'$, $\|\Gamma_{zz}(0)\|_{\mathrm{op}} = 1$). For any $x \le 0$ and $y \ge 1$, set $d := y - x \ge 1$. Using the same $\kappa > 0$ for every $z$ in $\Gamma_{xy}(t) = \sum_{z \in \Lambda} O_{xz}(t) \Gamma_{zz}(0) O_{yz}(t)^T$ and $\sinh(\kappa R) \le \frac{1}{2} e^{\kappa R}$,
$$\|\Gamma_{xy}(t)\|_{\mathrm{op}} \le \sum_{z \in \mathbb{Z}} \exp\!\big(2 g_{\mathrm{off}} t \sinh(\kappa R) - \kappa(|x - z| + |y - z|)\big) \le \exp\!\big(g_{\mathrm{off}} t e^{\kappa R} - \kappa d\big)\!\left(d + 1 + \frac{2 e^{-2\kappa}}{1 - e^{-2\kappa}}\right),$$
where the exact geometric identity follows from splitting $z \in [x, y]$ ($d+1$ terms with $|x-z|+|y-z| = d$), $z < x$, and $z > y$ (two geometric tails $\sum_{j=1}^\infty e^{-\kappa(d + 2j)} = e^{-\kappa d}\frac{e^{-2\kappa}}{1-e^{-2\kappa}}$). Whenever $d \ge e g_{\mathrm{off}} R t$, choosing the exact minimizer $\kappa_* := \frac{1}{R}\log\!\big(\frac{d}{g_{\mathrm{off}} R t}\big) \ge \frac{1}{R}$ gives
$$g_{\mathrm{off}} t e^{\kappa_* R} - \kappa_* d = -\frac{d}{R}\log\!\left(\frac{d}{e g_{\mathrm{off}} R t}\right), \qquad \frac{2 e^{-2\kappa_*}}{1 - e^{-2\kappa_*}} = \frac{2}{e^{2\kappa_*} - 1} \le \frac{2}{e^{2/R} - 1} \le R$$
(using $e^u - 1 \ge u$ at $u = 2/R$). Therefore, with $A := e g_{\mathrm{off}} R t$,
$$\|\Gamma_{xy}(t)\|_{\mathrm{op}} \le (d + 1 + R)\exp\!\left(-\frac{d}{R}\log\frac{d}{A}\right) \qquad (\forall\, d = y - x \ge A).$$

*Step 3: Eckart–Young mode tail and Rényi sum.*
Since $|\psi(t)\rangle$ is pure Gaussian, $\Gamma(t)^T \Gamma(t) = I$, so the $(A, A)$ block obeys $\Gamma_{AA}^T \Gamma_{AA} + \Gamma_{AB}\Gamma_{AB}^T = I_A$. The real skew-symmetric matrix $\Gamma_{AA}$ has eigenvalues $\pm i \lambda_j$ ($\lambda_j \in [0, 1]$, $j = 1, \dots, r_f L_A$), so $\Gamma_{AB}$ has paired singular values $\sigma_{2j-1} = \sigma_{2j} = \sqrt{1 - \lambda_j^2}$ (ordered non-increasingly), while the fermionic mode occupations $p_j = \frac{1 - \lambda_j}{2} \in [0, 1/2]$ satisfy
$$p_j = \frac{1 - \lambda_j^2}{2(1 + \lambda_j)} \le \frac{1}{2}\sigma_{2j}(\Gamma_{AB})^2, \qquad E_\alpha(\rho_A(t)) = \sum_{j=1}^{r_f L_A} h_\alpha(p_j).$$
For any integer $m \ge 0$, let $M_m$ be the matrix retaining only rows $x \in \{-m+1, \dots, 0\}$ of $\Gamma_{AB}$. Then $\operatorname{rank}(M_m) \le 2 r_f m$, and every nonzero block $(x, y)$ of $\Gamma_{AB} - M_m$ has $x \le -m$ and $y \ge 1$, so $d = y - x \ge m + 1$, with at most $d - m$ such pairs at distance $d$. By Eckart–Young–Mirsky and the pairing $\sigma_{2j-1} = \sigma_{2j}$,
$$p_{r_f m + 1} \le \frac{1}{2}\sigma_{2 r_f m + 1}(\Gamma_{AB})^2 \le \frac{1}{4}\sum_{k > 2 r_f m} \sigma_k(\Gamma_{AB})^2 \le \frac{1}{4}\|\Gamma_{AB} - M_m\|_F^2 \le \frac{r_f}{2}\sum_{d = m+1}^\infty (d - m)\max_{y-x=d} \|\Gamma_{xy}(t)\|_{\mathrm{op}}^2.$$
Using $d - m \le d$, $d + 1 + R \le (2 + R) d$, and the elementary bound $d^3 \le (3R/e)^3 e^{d/R} \le 2 R^3 e^{d/R}$ (since $(3/e)^3 = 1.344\dots < 2$), we absorb the polynomial prefactor into $\widetilde A := \sqrt{e}\, A = e^{3/2} g_{\mathrm{off}} R t$:
$$(d - m)(d + 1 + R)^2 \exp\!\left(-\frac{2d}{R}\log\frac{d}{A}\right) \le 2 R^3 (2 + R)^2 \exp\!\left(-\frac{2d}{R}\log\frac{d}{\widetilde A}\right).$$
For $d \ge e \widetilde A$, the derivative of $f(d) = \frac{2d}{R}\log(d/\widetilde A)$ satisfies $f'(d) = \frac{2}{R}(\log(d/\widetilde A) + 1) \ge \frac{4}{R}$, so summing over $d \ge m + 1$ adds at most a geometric factor $(1 - e^{-4/R})^{-1} \le 1 + R/4 = \frac{R+4}{4}$. Thus, for every $m \ge 0$ with $m + 1 \ge e \widetilde A$,
$$p_{r_f m + 1} \le K_0 \exp\!\left(-\frac{2(m+1)}{R}\log\frac{m+1}{\widetilde A}\right), \qquad K_0 := \frac{r_f R^3 (2+R)^2 (R+4)}{4}.$$

Now apply Lemma 2.1 with $A_1 := \widetilde A / e = e^{1/2} g_{\mathrm{off}} R t$ and $B_1 := \frac{R}{2\alpha} > 1$ to define
$$u_* := \max\!\left(1,\; \left\lceil e^2 A_1 + \frac{3 B_1}{\log(e + B_1/A_1)} \right\rceil\right).$$
By Lemma 2.1, $u_* \ge e^2 A_1 = e \widetilde A$ and $g(u_*) \ge 1$, where $g(u) := \frac{2\alpha u}{R}\log(u/\widetilde A)$ is convex on $u \ge \widetilde A$ with $g'(u) \ge \lambda_1 := \frac{2\alpha}{R}\log(u_*/\widetilde A) > 0$ for $u \ge u_*$. Using Lemma 2.4(3) on the first $r_f(u_* - 1)$ modes ($h_\alpha(p_j) \le \log 2$) and on each block $j \in \{r_f m + 1, \dots, r_f(m+1)\}$ for $m \ge u_* - 1$ ($h_\alpha(p_j) \le \frac{1}{1-\alpha} p_{r_f m + 1}^\alpha$), we obtain
$$E_\alpha(t) \le r_f (u_* - 1)\log 2 + \frac{r_f K_0^\alpha}{1 - \alpha}\sum_{m = u_* - 1}^\infty e^{-g(m+1)} \le r_f (u_* - 1)\log 2 + \frac{r_f K_0^\alpha}{1-\alpha} e^{-g(u_*)}\left(1 + \frac{1}{\lambda_1}\right),$$
using $\sum_{j=0}^\infty e^{-\lambda_1 j} = (1 - e^{-\lambda_1})^{-1} \le 1 + \lambda_1^{-1}$. This proves the exact closed-form inequality (and immediately yields the $t \to 0^+$ decay when $u_* = 1$ and $\widetilde A < 1/e$).

Finally, observe that $\lambda_1^{-1} = \frac{R}{2\alpha \log(u_*/\widetilde A)} \le u_*$ always: if $B_1 \le e^2 A_1$, then $\log(u_*/\widetilde A) \ge 1$ and $\lambda_1^{-1} \le B_1 \le e^2 A_1 \le u_*$; if $B_1 > e^2 A_1$, the proof of Lemma 2.1 shows $\log(u_*/\widetilde A) \ge \frac{1}{3}\log(e + B_1/A_1)$, so $\lambda_1^{-1} \le \frac{3 B_1}{\log(e + B_1/A_1)} \le u_*$. Since $e^{-g(u_*)} \le e^{-1}$ and $\frac{1}{1-\alpha} < 2$,
$$E_\alpha(t) \le r_f\big(\log 2 + 4 K_0^{1/2} e^{-1}\big)\, u_*.$$
For $g_{\mathrm{off}} t \ge 1$, we have $\frac{B_1}{A_1} = \frac{1}{2\sqrt{e}\, g_{\mathrm{off}} \alpha t} \ge \frac{1}{2\sqrt{e}} \cdot \frac{1}{\alpha(1 + g_{\mathrm{off}} t)}$; since $c := (2\sqrt{e})^{-1} > (2e)^{-1}$ obeys $(e + c x)^2 = e^2 + 2ec x + c^2 x^2 \ge e + x$ for all $x \ge 0$, we have $\log(e + c x) \ge \frac{1}{2}\log(e + x)$, yielding
$$u_* \le 1 + e^{5/2} g_{\mathrm{off}} R t + \frac{3 R}{\alpha \log\!\left(e + \frac{1}{\alpha(1 + g_{\mathrm{off}} t)}\right)},$$
so $1+e^{5/2}g_{\mathrm{off}}Rt\le 14g_{\mathrm{off}}Rt$ proves the stated constant. An upper bound $g_{\mathrm{off}}$ can always be increased to at least one for the fixed-parameter $t\ge1$ comparison. $\square$

---

**Proof of Part 2 (Strictly Nearest-Neighbor Static Lower Bound).**

Consider two decoupled parallel nearest-neighbor qubit/fermion rails on $\Lambda_L = \{-L+1, \dots, L\}$ (local dimension $d_0 = 2 \times 2 = 4$), with static strictly nearest-neighbor Hamiltonian $H = H^{(1)} \otimes I + I \otimes H^{(2)}$ and product initial state $|\psi_0\rangle = |\psi_{\text{Néel}}\rangle \otimes |\psi_{\text{DW}}\rangle$. Since the rails do not interact, $E_\alpha(t) = E_\alpha^{(1)}(t) + E_\alpha^{(2)}(t)$. Under the Jordan–Wigner transformation, each rail is a nearest-neighbor XX spin chain $h_{j,j+1}^{(\nu)} = \frac{J_\nu}{2}(X_{\nu,j} X_{\nu,j+1} + Y_{\nu,j} Y_{\nu,j+1})$ with operator norm $\|h_{j,j+1}^{(\nu)}\|_{\mathrm{op}} = J_\nu$. We set $J_1 = 1/2$ and $J_2 = \min(1/2, 1/(2t)) \le 1/2$, so the total bond norm on every edge $(j, j+1)$ is $\|h_{j,j+1}^{(1)} + h_{j,j+1}^{(2)}\|_{\mathrm{op}} \le 1/2 + 1/2 = 1$.

*Rail 1 (Néel XX — linear-in-$t$ growth via Parseval and Hölder).*
On the infinite chain $\mathbb{Z}$, $H^{(1)} = \frac{1}{2}\sum_{j \in \mathbb{Z}} (c_j^\dagger c_{j+1} + c_{j+1}^\dagger c_j)$ has single-particle dispersion $\varepsilon(k) = \cos k$ and single-particle propagator $U_{xz}(t) = (-i)^{x-z} J_{x-z}(t)$. Starting from the Néel product state $|\psi_{\text{Néel}}\rangle = \prod_{z \text{ even}} c_z^\dagger |0\rangle$, the initial correlation matrix is $C_{zz'}(0) = \delta_{zz'}\frac{1 + (-1)^z}{2}$, so at time $t$,
$$C_{xy}(t) = \sum_{z \in \mathbb{Z}} U_{xz}(t)\frac{1 + (-1)^z}{2} U_{yz}(t)^* = \frac{1}{2}\delta_{xy} + \frac{1}{2}\int_{-\pi}^\pi \frac{dk}{2\pi} e^{i k x - i t\cos k} e^{-i(k+\pi)y + i t\cos(k+\pi)} = \frac{1}{2}\delta_{xy} + \frac{1}{2}(-1)^y (-i)^{x-y} J_{x-y}(2t).$$
For a pure particle-number-conserving Gaussian state ($C^2 = C$), the off-diagonal block $C_{AB}$ ($x \le 0, y \ge 1$) satisfies $C_{AA}(I - C_{AA}) = C_{AB} C_{AB}^\dagger$. Since $E_\alpha \ge E_1$ for all $0 < \alpha < 1$, Lemma 2.4(1) yields
$$E_\alpha^{(1,\infty)}(t) \ge E_1^{(1,\infty)}(t) = \sum_j h_1(p_j) \ge (4\log 2)\sum_j p_j(1 - p_j) = (4\log 2)\|C_{AB}(t)\|_F^2 = (\log 2)\sum_{n=1}^\infty n J_n(2t)^2.$$
To evaluate the Bessel sum without asymptotics, write $f(\theta) := e^{2 i t \cos\theta} = \sum_{n \in \mathbb{Z}} i^n J_n(2t) e^{i n \theta}$. Applying Parseval's identity to $f'(\theta) = -2 i t \sin\theta\, f(\theta)$ and $f''(\theta) = (-2 i t\cos\theta - 4 t^2 \sin^2\theta) f(\theta)$ gives
$$2\sum_{n=1}^\infty n^2 J_n(2t)^2 = \int_{-\pi}^\pi 4 t^2 \sin^2\theta\,\frac{d\theta}{2\pi} = 2 t^2 \implies \sum_{n=1}^\infty n^2 J_n(2t)^2 = t^2,$$
$$2\sum_{n=1}^\infty n^4 J_n(2t)^2 = \int_{-\pi}^\pi (4 t^2 \cos^2\theta + 16 t^4 \sin^4\theta)\,\frac{d\theta}{2\pi} = 2 t^2 + 6 t^4 \implies \sum_{n=1}^\infty n^4 J_n(2t)^2 = t^2 + 3 t^4.$$
By Hölder's inequality with conjugate exponents $(3/2, 3)$ on $n^2 J_n^2 = (n J_n^2)^{2/3} (n^4 J_n^2)^{1/3}$,
$$t^2 = \sum_{n=1}^\infty n^2 J_n(2t)^2 \le \left(\sum_{n=1}^\infty n J_n(2t)^2\right)^{2/3} \left(\sum_{n=1}^\infty n^4 J_n(2t)^2\right)^{1/3} = \left(\sum_{n=1}^\infty n J_n(2t)^2\right)^{2/3} (t^2 + 3 t^4)^{1/3},$$
whence $\sum_{n=1}^\infty n J_n(2t)^2 \ge \frac{t^2}{\sqrt{1 + 3 t^2}}$. For all $t \ge 1$, $\sqrt{1 + 3 t^2} \le 2 t$, giving $E_\alpha^{(1,\infty)}(t) \ge \frac{\log 2}{2}\, t$.

*Rail 2 (Domain-Wall XX — exact $\frac{1}{\alpha\log(e+1/\alpha)}$ growth via Cauchy–Binet, Hook-Length, RSK, and AM–GM).*
For $t \ge 1$, set $J_2 = \frac{1}{2t} \le \frac{1}{2}$ so $2 J_2 t = 1$, and evolve the domain-wall product state $|\psi_{\text{DW}}\rangle = \prod_{x \le 0} c_x^\dagger |0\rangle$ under $H^{(2)} = J_2 \sum_j (c_j^\dagger c_{j+1} + c_{j+1}^\dagger c_j)$. On $\mathbb{Z}$, $U_{xy}^{(2)}(t) = (-i)^{x-y} J_{x-y}(1)$, and $C_{BB}(t) = U_{BA}(t) U_{BA}(t)^\dagger$ has eigenvalues $p_1 \ge p_2 \ge \dots \ge 0$ equal to the squared singular values of $U_{BA}(t)$ ($a \ge 1, b \le 0$). First,
$$\operatorname{Tr}(C_{BB}(t)) = \|U_{BA}(t)\|_F^2 = \sum_{n=1}^\infty n J_n(1)^2 < \sum_{n=1}^\infty n^2 J_n(1)^2=\tfrac14,$$
by Parseval on the derivative of $e^{i\sin\theta}$ and symmetry of the coefficients. Strictness follows already from $J_2(1)>0$ by its alternating series. Thus
every mode satisfies $p_j < 1/4$, and Lemma 2.4(2) gives $E_\alpha^{(2,\infty)}(t) \ge \frac{\log 2}{2} \sum_{j \ge 1} p_j^\alpha$.

For any $k \ge 1$, consider the $k \times k$ submatrix of $U_{BA}(t)$ on rows $a \in \{1, \dots, k\}$ and columns $b \in \{-(k-1), \dots, 0\}$. After stripping the diagonal unitary phases $(-i)^{k + i - j}$ ($0 \le i, j < k$), this submatrix equals $B_k(1/2)$, where
$$B_k(\tau) := \big[J_{k + i - j}(2\tau)\big]_{0 \le i, j < k}.$$
By Cauchy interlacing (or Weyl's multiplicative singular-value inequality for submatrices) and AM–GM,
$$\prod_{j=1}^k p_j = \prod_{j=1}^k \sigma_j(U_{BA}(t))^2 \ge |\det B_k(1/2)|^2 \implies \sum_{j=1}^k p_j^\alpha \ge k\, |\det B_k(1/2)|^{2\alpha/k}.$$

For $0<\tau\le\sqrt{\log 2}$ and every $k\ge1$ we have
$$\det B_k(\tau) \ge (2 - e^{\tau^2})\, \left(\frac{\tau}{k}\right)^{k^2}.$$
1. *Banded Toeplitz factorization:* For $r, c \in \mathbb{Z}$, define semi-infinite matrices $(T_+)_{r, m} = \tau^{m-r}/(m-r)!$ and $(T_-)_{m, c} = (-\tau)^{m-c}/(m-c)!$ (with $1/n! := 0$ for $n < 0$). Their product is $(T_+ T_-)_{r, c} = \sum_{m \ge \max(r, c)} \frac{\tau^{m-r}(-\tau)^{m-c}}{(m-r)!(m-c)!} = J_{c - r}(2\tau)$, so $B_k(\tau)^T$ is the $(r \in \{0, \dots, k-1\}, c \in \{k, \dots, 2k-1\})$ submatrix of $T_+ T_-$.
2. *Cauchy–Binet + Jacobi–Trudi:* By Cauchy–Binet, $\det B_k(\tau) = \sum_{k \le m_1 < \dots < m_k} \det[\tau^{m_r - (i-1)}/(m_r - (i-1))!]_{1 \le i, r \le k} \det[(-\tau)^{m_r - (k+j-1)}/(m_r - (k+j-1))!]_{1 \le r, j \le k}$ (terms with $m_1 < k$ vanish identically). Reindexing $m_r = k + r - 1 + \lambda_{k+1-r}$ by partitions $\lambda = (\lambda_1 \ge \dots \ge \lambda_k \ge 0)$ and reversing row/column order in both determinants gives
   $$\det B_k(\tau) = \sum_{\ell(\lambda) \le k} (-1)^{|\lambda|}\, s_{(k^k) + \lambda}(\tau)\, s_\lambda(\tau), \qquad s_\nu(\tau) := \det\!\left[\frac{\tau^{\nu_v - v + u}}{(\nu_v - v + u)!}\right]_{1 \le u, v \le k}.$$
3. *Frobenius–Young hook formula:* Factoring $\tau^{\nu_v - v + u}/(\nu_v - v + k)!$ from the columns reduces $s_\nu(\tau)$ to a Vandermonde determinant in $x_v = \nu_v - v + k$: $s_\nu(\tau) = \tau^{|\nu|} \frac{\prod_{1 \le a < b \le k}(x_a - x_b)}{\prod_{v=1}^k x_v!} = \frac{\tau^{|\nu|} f^\nu}{|\nu|!} = \frac{\tau^{|\nu|}}{H(\nu)}$, where $f^\nu = |\nu|!/H(\nu)$ counts standard Young tableaux of shape $\nu$ and $H(\nu) = \prod_{\square \in \nu} h_\nu(\square)$ is the hook-length product.
4. *Hook-length monotonicity:* Partition the Young diagram $(k^k) + \lambda$ into its left $k$ columns (forming the square $(k^k)$) and its remaining columns (an exact copy of $\lambda$). Every cell in $\lambda$ has the same hook in $(k^k) + \lambda$ as in $\lambda$; every cell in $(k^k)$ has the same leg and at least as large an arm. Multiplying over all cells yields $H((k^k) + \lambda) \ge H(k^k)\, H(\lambda)$.
5. *RSK bound:* Since $\sum_{\lambda \vdash n} (f^\lambda)^2 = n!$ (Robinson–Schensted correspondence),
   $$\sum_{\substack{\ell(\lambda) \le k \\ \lambda \neq \emptyset}} \frac{\tau^{2|\lambda|}}{H(\lambda)^2} = \sum_{\substack{\ell(\lambda) \le k \\ \lambda \neq \emptyset}} \frac{(f^\lambda)^2}{(|\lambda|!)^2}\,\tau^{2|\lambda|} \le \sum_{n=1}^\infty \frac{\tau^{2n}}{n!} = e^{\tau^2} - 1,$$
   whence $\det B_k(\tau) \ge s_{(k^k)}(\tau)\big(1 - (e^{\tau^2} - 1)\big) = (2 - e^{\tau^2})\, \tau^{k^2}/H(k^k)$.
6. *One-line AM–GM superfactorial bound:* The $k^2$ hook lengths of the $k \times k$ square $(k^k)$ are $h(i, j) = 2k + 1 - i - j$ ($1 \le i, j \le k$), whose arithmetic mean is $k$. By AM–GM, $H(k^k) = \prod_{i,j=1}^k h(i, j) \le k^{k^2}$. The substitution into step 5 preserves the lower bound since $2-e^{\tau^2}\ge0$ on the stated interval.

Evaluating at $\tau = 1/2$ gives $\det B_k(1/2) \ge c_{\mathrm{det}} (2k)^{-k^2}$ with $c_{\mathrm{det}} := 2 - e^{1/4} > 0.7159$. Now bound $E_\alpha^{(2,\infty)}(t)$ for all $\alpha \in (0, 1/2)$:
- If $0 < \alpha \le 1/6$: let $x := \frac{1}{2\alpha \log(e + 1/\alpha)} \ge \frac{3}{\log(e + 6)} > 1.38$ and choose $k := \lfloor x \rfloor \ge 1$. Then $k \ge x/2$ and $2k \le 2x \le \frac{1}{\alpha} < e + \frac{1}{\alpha}$, so $2\alpha k \log(2k) \le 2\alpha x \log(e + 1/\alpha) = 1$, i.e. $(2k)^{-2\alpha k} \ge e^{-1}$. Since $2\alpha/k \le 1/3 < 1$, $c_{\mathrm{det}}^{2\alpha/k} \ge c_{\mathrm{det}}$. Therefore
  $$E_\alpha^{(2,\infty)}(t) \ge \frac{\log 2}{2} \cdot \frac{x}{2} \cdot c_{\mathrm{det}} \cdot e^{-1} = \frac{(\log 2)(2 - e^{1/4})}{8 e} \cdot \frac{1}{\alpha \log(e + 1/\alpha)} > \frac{0.0228}{\alpha \log(e + 1/\alpha)} > \frac{1}{50\,\alpha \log(e + 1/\alpha)}.$$
- If $1/6 < \alpha < 1/2$: taking $k = 1$ gives $p_1 \ge J_1(1)^2 > 0.1936$, so $E_\alpha^{(2,\infty)}(t) \ge \frac{\log 2}{2} p_1^{1/2} > 0.152$. Meanwhile $\frac{1}{\alpha\log(e+1/\alpha)} \le \frac{6}{\log(e+6)} < 2.78$, so $0.152 > \frac{0.054}{\alpha\log(e+1/\alpha)} > \frac{1}{50\,\alpha\log(e+1/\alpha)}$.

*Finite-chain transfer.* On the finite chain $\Lambda_L = \{-L+1, \dots, L\}$, let $V_L = h^{(\infty)} - h^{(L)}$ be the two boundary-bond terms $(-L, -L+1)$ and $(L, L+1)$ of norm $\le 1/2$. By Duhamel's formula and Step 1's Combes–Thomas bound (applied at $\kappa = 2$), for every $x, y$ in the central window $[-L/2, L/2]$ and $L \ge 10 t + 40$, $|U^{(L)}_{xz}(t) - U^{(\infty)}_{xz}(t)|$ decays exponentially in $L$ for $|z| \le 3L/4$, so both $\|C_{AB}^{(1, L)}(t)\|_F^2 \to \|C_{AB}^{(1,\infty)}(t)\|_F^2$ and $|\det B_k^{(2, L)}(1/2)| \to |\det B_k^{(2,\infty)}(1/2)|$ as $L \to \infty$ (uniformly for any fixed $(t, \alpha)$). Choosing $L \ge L_0(t, \alpha)$ sufficiently large preserves at least half of each infinite-chain bound, yielding $E_\alpha(t) \ge \frac{\log 2}{4} t + \frac{1}{100\,\alpha \log(e + 1/\alpha)}$. $\square$

---

## 4. Theorem 2: Log-Free Fixed-Time & Linear-in-$t$ Static Upper Bound for Interacting Chains

We now consider **arbitrary interacting** strictly finite-range static 1D Hamiltonians $H = \sum_X h_X$ ($\operatorname{diam}(X) \le R$, uniform $g$-extensivity $\max_i \sum_{X \ni i} \|h_X\| \le g$, local dimension $d_0 \ge 2$).

### Coarse-Graining and Exact Finite-Range Cut-Count Tail

Partition $\Lambda$ into contiguous super-sites of width $R$, indexed by $u \in \mathbb{Z}$ so that the target cut $(0, 1)$ separates super-site $0$ from super-site $1$. Each super-site has local dimension $d_R := d_0^R$, and every term $h_X$ acts on either a single super-site or **two adjacent super-sites** $(u, u+1)$. Thus, in the layer/cut-count framework of Mackay–Kim–Vu–Kuwahara (`arXiv:2609.27497`, Sections 2–4), for any buffer width $\ell \ge 1$ consisting of $\ell$ adjacent super-site cuts $p \in \{1, \dots, \ell\}$ centered at $(0, 1)$:
- Every off-diagonal interaction has layer-span $r_j = 1$ ($K_1 \le \kappa \ell$ with $\kappa := g R$, and $K_r = 0$ for all $r \ge 2$).
- For every $\eta > 0$ (with **no** upper cap $\eta < \mu$!), the cut-count moment generating function satisfies
  $$K_\eta = \sum_{r=1}^\ell K_r e^{\eta r} = K_1 e^\eta \le \kappa \ell e^\eta.$$
- Every single-cut crossing operator $B_{p,\vec z}^{[Q]} = B_{p,\vec z}$ satisfies $b_Q = \max_{p,\vec z} \|B_{p,\vec z}\|_{\mathrm{loc}} \le \kappa$ and operator Schmidt rank $R_Q \le d_R^2 = d_0^{2R}$ across cut $p$.
- For $\ell \ge 2$, the dyadic cut-count decomposition (`arXiv:2609.27497`, *Cut-count decomposition* `Prop:buffered_schmidt_est` and *Low-BSR approximation of time-independent unitary dynamics* `thm:static-unitary-low-BSR`) expresses the $Q$-localized evolution as a sum of $N_{\mathrm{ph}}(Q) \le \ell (2Q + 1)^{\lceil \log_2 \ell \rceil}$ phase-twisted branches $(p, \vec z)$ with at most $s_Q := \lfloor 2 Q / \ell \rfloor$ crossings of cut $p$, background stability rate $J_{\mathrm{off}} \le \kappa \ell$, and exact cut-count remainder
  $$\left\|e^{-i t H} - \sum_{p=1}^\ell \sum_{s=0}^{s_Q} \sum_{\vec z \in \mathcal{Z}_{p,Q}} c_{p,Q}(\vec z)\, U_{p,\vec z}^{(s,Q)}(t)\right\| \le 2 N_{\mathrm{ph}}(Q) \inf_{\eta > 0} \exp(-\eta Q + \kappa t \ell e^\eta) = 2 N_{\mathrm{ph}}(Q)\left(\frac{e \kappa t \ell}{Q}\right)^Q.$$
- For $\ell = 1$ (no buffer), there is only one cut ($N_{\mathrm{ph}} = 1$, $J_{\mathrm{off}} = 0$, $s_Q = Q$), and the interaction-picture Dyson series $e^{-i t H} = \sum_{s=0}^\infty U^{(s)}(t)$ directly obeys $\big\|e^{-i t H} - \sum_{s=0}^{s_Q} U^{(s)}(t)\big\| \le \sum_{s > s_Q} \frac{(\kappa t)^s}{s!} \le \big(\frac{e \kappa t}{s_Q}\big)^{s_Q}$.

### Proposition 4.1 (Total-Degree Left-Commutator Truncation Lemma)

*Fix a static branch $(p, \vec z)$ with $A = A_L \otimes I + I \otimes A_R$ satisfying $\|e^{-i \tau A}\| \le e^{J_{\mathrm{off}} |\tau|}$ and $B = \sum_{\alpha=1}^R B_\alpha^L \otimes B_\alpha^R$ ($R \le R_Q$, $\|B\|_{\mathrm{loc}} \le b_Q$). Choose $M := \max(1, \lceil 8 g k t \rceil)$ (where $k := R + 1$ is the interaction locality on original sites, so $t_0 := t/M$ satisfies $\theta_0 := 2 g k t_0 \le 1/4$). For each $s \ge 1$ and any total commutator degree $N \in \mathbb{Z}_{\ge 0}$, define $\widetilde U_{p,\vec z,N}^{(s,Q)}(t)$ by expanding every factor $B_A(\tau_j) = e^{i\tau_j A} B e^{-i\tau_j A} = \sum_{m_j=0}^\infty \frac{(i\tau_j)^{m_j}}{m_j!} \operatorname{ad}_A^{m_j}(B)$ inside the $M$-step representation*
$$U_{p,\vec z}^{(s,Q)}(t) = \sum_{\substack{r_1 + \dots + r_M = s \\ r_\nu \ge 0}} E_{r_M} \cdots E_{r_1}, \qquad E_r = (-i)^r e^{-i t_0 A} \int_{0 \le \tau_r \le \dots \le \tau_1 \le t_0} B_A(\tau_1) \cdots B_A(\tau_r)\, d\tau_1 \cdots d\tau_r,$$
*and retaining **only** multi-indices $(m_1, \dots, m_s) \in \mathbb{Z}_{\ge 0}^s$ with total degree $m_1 + \dots + m_s \le N$. Then:*
1. **(Exact Schmidt Rank):** For every $s \ge 1$,
   $$\operatorname{SR}_p\!\big(\widetilde U_{p,\vec z,N}^{(s,Q)}(t)\big) \le \binom{M + s - 1}{s} \binom{N + s}{s} R_Q^s.$$
2. **(Exact Summed Branch Error):**
   $$\sum_{s=1}^{s_Q} \left\| U_{p,\vec z}^{(s,Q)}(t) - \widetilde U_{p,\vec z,N}^{(s,Q)}(t) \right\| \le e^{J_{\mathrm{off}} t + 2 b_Q t}\, 2^{-N - 1}.$$

**Proof.**
(1) Fix a weak composition $(r_1, \dots, r_M)$ with $r_1 + \dots + r_M = s$; there are $\binom{M+s-1}{s}$ such compositions. In the corresponding $M$-step product $E_{r_M} \cdots E_{r_1}$, there are exactly $s$ factors $B_A(\tau_1), \dots, B_A(\tau_s)$ interleaved with $M$ rank-1 factors $e^{-i t_0 A} = e^{-i t_0 A_L} \otimes e^{-i t_0 A_R}$. Since $\operatorname{ad}_{A_L} \otimes \operatorname{id}$ and $\operatorname{id} \otimes \operatorname{ad}_{A_R}$ commute,
$$\operatorname{ad}_A^{m_j}(B) = \sum_{\alpha_j=1}^R \sum_{a_j + b_j = m_j} \binom{m_j}{a_j} \operatorname{ad}_{A_L}^{a_j}(B_{\alpha_j}^L) \otimes \operatorname{ad}_{A_R}^{b_j}(B_{\alpha_j}^R).$$
Substituting into the total-degree truncation $m_1 + \dots + m_s \le N$ and grouping by $(\alpha_1, \dots, \alpha_s) \in [R]^s$ and $(a_1, \dots, a_s) \in \mathbb{Z}_{\ge 0}^s$ with $a_1 + \dots + a_s \le N$:
$$\sum_{m_1 + \dots + m_s \le N} \prod_{j=1}^s \frac{(i\tau_j)^{m_j}}{m_j!}\operatorname{ad}_A^{m_j}(B) = \sum_{\vec\alpha \in [R]^s} \sum_{\sum a_j \le N} \left(\prod_{j=1}^s \operatorname{ad}_{A_L}^{a_j}(B_{\alpha_j}^L)\right) \otimes \left(\sum_{\sum b_j \le N - \sum a_j} \prod_{j=1}^s \frac{(i\tau_j)^{a_j + b_j}}{a_j!\, b_j!} \operatorname{ad}_{A_R}^{b_j}(B_{\alpha_j}^R)\right).$$
For each fixed $((r_1, \dots, r_M), \vec\alpha, \vec a)$, the entire left operator (interleaved with $e^{-i t_0 A_L}$) is independent of all integration variables $\tau_1, \dots, \tau_s$ and of $\vec b$, so the entire $\vec b$-sum and $s$-fold simplex integral collapse into a **single** right operator. There are at most $\binom{M+s-1}{s}$ weak compositions, $R^s \le R_Q^s$ choices of $\vec\alpha$, and $\binom{N+s}{s}$ tuples $\vec a \in \mathbb{Z}_{\ge 0}^s$ with $\sum_{j=1}^s a_j \le N$, giving (1).

(2) By the *Nested-commutator estimate* (`lem:static-unitary-nested-commutator`) of `arXiv:2609.27497`, $\|\frac{(i\tau_j)^{m_j}}{m_j!}\operatorname{ad}_A^{m_j}(B)\| \le b_Q \theta_0^{m_j} \le b_Q 4^{-m_j}$ for $\tau_j \in [0, t_0]$. Using $\|e^{-i t_0 A}\| \le e^{J_{\mathrm{off}} t_0}$ on each of the $M$ steps ($M t_0 = t$) and the multinomial simplex identity $\sum_{r_1+\dots+r_M = s} \prod_{\nu=1}^M \frac{t_0^{r_\nu}}{r_\nu!} = \frac{(M t_0)^s}{s!} = \frac{t^s}{s!}$,
$$\left\|U_{p,\vec z}^{(s,Q)}(t) - \widetilde U_{p,\vec z,N}^{(s,Q)}(t)\right\| \le e^{J_{\mathrm{off}} t} \frac{(b_Q t)^s}{s!} \sum_{m = N+1}^\infty \binom{m + s - 1}{s - 1} 4^{-m}.$$
Because $\binom{m + s - 1}{s - 1} \le 2^{m + s - 1}$, we have $\binom{m+s-1}{s-1} 4^{-m} \le 2^{s - 1} 2^{-m}$, and summing over $m \ge N + 1$ gives $\le 2^{s - 1 - N}$. Finally, summing over $1 \le s \le s_Q$ gives
$$\sum_{s=1}^{s_Q} \left\|U_{p,\vec z}^{(s,Q)}(t) - \widetilde U_{p,\vec z,N}^{(s,Q)}(t)\right\| \le e^{J_{\mathrm{off}} t} 2^{-N-1} \sum_{s=1}^{s_Q} \frac{(2 b_Q t)^s}{s!} \le e^{J_{\mathrm{off}} t + 2 b_Q t}\, 2^{-N - 1}. \qquad \square$$

*Remark.* Proposition 4.1 replaces the per-factor rank $[(n+1) R_Q]^s$ in *Approximation of a static differential branch* (`prop:static-unitary-branch`) of `arXiv:2609.27497` by $\binom{N+s}{s} R_Q^s$. In the long-time regime where $N \asymp s \asymp t$, $\log\binom{N+s}{s} = O(t)$ instead of $s \log(n+1) = O(t \log t)$, which is the exact mechanism eliminating $\log(e + t)$ below.

### Theorem 2 (Log-Free Fixed-Time & Linear-in-$t$ Static Interacting Upper Bound)

*Let $H$ be any strictly finite-range static 1D Hamiltonian with range $R \ge 1$, local strength $g > 0$, and local dimension $d_0 \ge 2$. There exist constants $c_0, C_2, C_{\mathrm{st}} > 0$ depending only on $(d_0, R, g)$ such that for every finite chain length, every pure product initial state $|\psi_0\rangle$, every $t \ge 1$, and every $0 < \alpha < 1/2$:*
$$E_\alpha^{\mathrm{static, FR}}(t) \le \begin{cases}
  \dfrac{C_{\mathrm{st}}}{\alpha}, & 1 \le t \le c_0 \alpha^{-2/3} \qquad (\text{\textbf{log-free!}}), \\[10pt]
  \dfrac{C_{\mathrm{st}}}{\alpha}\log\!\left(e + \dfrac{1}{\alpha}\right), & c_0 \alpha^{-2/3} < t < C_2 \alpha^{-1}, \\[10pt]
  C_{\mathrm{st}}\, t \log\!\left(e + \dfrac{1}{\alpha}\right), & t \ge C_2 \alpha^{-1} \qquad (\text{\textbf{strictly linear in }} t).
\end{cases}$$
*Moreover, for all $L \ge \max(e^2, c_1 t^3)$, there exists an operator $\widetilde U_L$ with $\|e^{-i t H} - \widetilde U_L\|_{\mathrm{op}} \le e^{-L}$ and log-free Schmidt rank $\log \operatorname{SR}(\widetilde U_L) \le C' \sqrt{L}$ across cut $(0, 1)$.*

**Proof.**
Fix $t \ge 1$, an error exponent $L \ge 1$, and a buffer width $\ell \ge 2$. Choose $Q$ as the smallest positive integer obeying Lemma 2.1 with $A = \kappa t \ell$ and $B = L + \log(4 N_{\mathrm{ph}}(Q))$ (note $\log N_{\mathrm{ph}}(Q) \le \log \ell + \lceil \log_2 \ell \rceil \log(2Q+1)$ grows only polylogarithmically in $Q$, so the implicit inequality has a solution with $Q \le C_1\big(\kappa t \ell + \frac{L + \log^2(e + L + t\ell)}{\log(e + L/(\kappa t \ell))}\big)$). Choose $N := \lceil (L + J_{\mathrm{off}} t + 2\kappa t + \log(2 N_{\mathrm{ph}}(Q)))/\log 2 \rceil$. Then the cut-count error is $\le \frac{1}{2} e^{-L}$ and Proposition 4.1(2) makes the branch error $\le \frac{1}{2} e^{-L}$, so $\|e^{-i t H} - \widetilde U_{t,Q,N}\| \le e^{-L}$.

Converting BSR across the $\ell$ buffer super-sites to Schmidt rank across cut $(0, 1)$ multiplies by at most $d_R^{2\ell} = d_0^{2 R \ell}$. Since $s \mapsto \binom{M+s-1}{s}$, $\binom{N+s}{s}$, and $R_Q^s$ are non-decreasing in $s$ ($M \ge 1, N \ge 0, R_Q \ge 1$), Proposition 4.1(1) and $\log\binom{a+b}{b} \le b \log(e(1 + a/b))$ yield the rank exponent $\Phi_{\mathrm{st}}(L; \ell) := \log \operatorname{SR}(\widetilde U_{t,Q,N})$:
$$\Phi_{\mathrm{st}}(L; \ell) \le 2 R(\log d_0)\ell + \log N_{\mathrm{ph}}(Q) + \log(s_Q + 1) + s_Q\left[\log R_Q + \log\!\left(e\left(1 + \frac{M}{s_Q}\right)\right) + \log\!\left(e\left(1 + \frac{N}{s_Q}\right)\right)\right],$$
where $s_Q = \lfloor 2 Q / \ell \rfloor \le C_1'\big(t + \frac{L + \log^2(e + L + t\ell)}{\ell \log(e + L/(\kappa t\ell))}\big)$, $M \le C_1' t$, and $N \le C_1'(L + t\ell + \log^2(e + L + t\ell))$.

We now apply Lemma 2.2 in the three regimes:

1. **Fixed-time / small-$\alpha$ regime ($1 \le t \le c_0 \alpha^{-2/3}$):**
   For any $L \ge \max(e^2, c_1 t^3)$ (with $c_1 := \max(1, (2\kappa)^3)$), set $\ell := \lceil \sqrt{L} \rceil$. Since $\ell\le 2\sqrt L$, $L / (\kappa t \ell) \ge (2\kappa)^{-1} L^{1/2}/t \ge L^{1/6}$, so $\log(e + L/(\kappa t \ell)) \ge \frac{1}{6}\log(e + L)$. Since $t \le L^{1/3}$ and $\ell t \le 2 L^{5/6}$, we have $s_Q \le C_a \frac{\sqrt{L}}{\log(e + L)}$, $N \le C_a L$, and $s_Q \log(e(1+M/s_Q)) \le C_a(s_Q + M) \ll \sqrt{L}$. Consequently,
   $$s_Q \log\!\left(e\left(1 + \frac{N}{s_Q}\right)\right) \le C_b \frac{\sqrt{L}}{\log(e + L)} \cdot \log(e + L) = C_b \sqrt{L},$$
   while $\log N_{\mathrm{ph}}(Q) = O(\log^2(e + L)) = O(\sqrt{L})$. Hence $\Phi_{\mathrm{st}}(L; \lceil\sqrt{L}\rceil) \le C_B \sqrt{L}$ for all $L \ge \max(e^2, c_1 t^3)$ (proving the log-free rank assertion!). Setting $L_0 := \lceil (4 C_B)^2 / \alpha^2 \rceil$ and $c_0 := (4 C_B)^{2/3} c_1^{-1/3}$, every $t \le c_0 \alpha^{-2/3}$ satisfies $c_1 t^3 \le L_0$, so every $L \ge L_0$ obeys $(1-\alpha)\Phi_{\mathrm{st}}(L+1) \le C_B \sqrt{2 L} \le \alpha L$. Lemma 2.2 gives $E_\alpha(t) \le C_B \sqrt{L_0} + \frac{\log(4/\alpha)}{1-\alpha} \le C_{\mathrm{st}} / \alpha$.

2. **Long-time regime ($t \ge C_2 / \alpha$):**
   For any $L \ge t$, set $\ell := \max(2, \lceil L / t \rceil)$. Then $\kappa t \ell \asymp L$, so $Q \le C_a(L + \log^2(e + L))$, $s_Q = \lfloor 2 Q / \ell \rfloor \le C_a t$ (since $\ell \ge L/t$ and $L \ge t$), $M \asymp t$, and $N \le C_a L$. Thus $M/s_Q = O(1)$ and $N/s_Q = O(L/t)$, yielding
   $$\Phi_{\mathrm{st}}(L;\; \lceil L / t \rceil) \le C_1'' \frac{L}{t} + C_2'' t \log\!\left(e + \frac{L}{t}\right) + C_3'' \log^2(e + L).$$
   Take $C_2 := 8 C_1''$ and $L_0 := \lceil \frac{K t}{\alpha}\log(e + 1/\alpha) \rceil$ with $K$ sufficiently large (depending only on $C_1'', C_2'', C_3''$). For $t \ge C_2/\alpha$ and every $L \ge L_0$: $C_1'' \frac{L+1}{t} \le \frac{\alpha}{4} L$; $\frac{L/t}{\log(e + L/t)} \ge \frac{L_0/t}{\log(e + L_0/t)} \ge \frac{4 C_2''}{\alpha}$, so $C_2'' t \log(e + (L+1)/t) \le \frac{\alpha}{4} L$; and $C_3'' \log^2(e + L + 1) \le \frac{\alpha}{4} L$. Hence $(1-\alpha)\Phi_{\mathrm{st}}(L+1) \le \alpha L$ for all $L \ge L_0$, and Lemma 2.2 yields
   $$E_\alpha(t) \le \Phi_{\mathrm{st}}(L_0) + \frac{\log(4/\alpha)}{1-\alpha} \le C_{\mathrm{st}}\, t \log\!\left(e + \frac{1}{\alpha}\right)$$
   (using $L_0 / t \asymp \frac{1}{\alpha}\log(e + 1/\alpha) \le \frac{t}{C_2}\log(e + 1/\alpha)$).

3. **Crossover regime ($c_0 \alpha^{-2/3} < t < C_2 / \alpha$):**
   Set $\ell := \lceil \sqrt{L \log(e + L)} \rceil$ and $L_0 := \lceil \frac{K'}{\alpha^2}\log(e + 1/\alpha) \rceil$ with $K'$ sufficiently large. Even without using the Poisson denominator in $s_Q$, we have $s_Q \le C_a(t + L/\ell) \le C_a\big(t + \sqrt{L/\log(e + L)}\big)$, and for $L \ge L_0$ and $t < C_2/\alpha$, $\ell t \le C_2 \alpha^{-1}\sqrt{L\log(e+L)} = O(L)$, so $N = O(L)$. Hence
   $$\Phi_{\mathrm{st}}(L; \ell) \le C_a'\left(\sqrt{L \log(e + L)} + t \log\!\left(e + \frac{L}{t}\right) + \log^2(e + L)\right).$$
   For $K'$ large enough, every $L \ge L_0$ satisfies $(1-\alpha)\Phi_{\mathrm{st}}(L+1) \le \alpha L$ (since $\sqrt{L_0 \log(e+L_0)} \asymp \frac{\sqrt{K'}}{\alpha}\log(e+1/\alpha) \ll \alpha L_0$ and $t \log(e + L_0/t) \le \frac{C_2}{\alpha}\cdot 2\log(e+1/\alpha) \ll \alpha L_0$). Lemma 2.2 gives $E_\alpha(t) \le \Phi_{\mathrm{st}}(L_0) + \frac{\log(4/\alpha)}{1-\alpha} \le \frac{C_{\mathrm{st}}}{\alpha}\log(e + 1/\alpha)$. $\square$

---

## 5. Theorem 3: Log-Free Fixed-Time & Sharpened Joint Driven Upper Bound

Now let $H(t)$ be **arbitrarily time-dependent** (driven), strictly finite-range with range $R \ge 1$, uniform local strength $g > 0$, and local dimension $d_0 \ge 2$.

### Theorem 3 (Log-Free Fixed-Time & Sharpened Joint Driven Upper Bound)

*There exist constants $c_0, C_2, C_{\mathrm{dr}} > 0$ depending only on $(d_0, R, g)$ such that for every finite chain length, every pure product initial state $|\psi_0\rangle$, every $t \ge 1$, and every $0 < \alpha < 1/2$:*
$$E_\alpha^{\mathrm{driven, FR}}(t) \le \begin{cases}
  \dfrac{C_{\mathrm{dr}}}{\alpha^2}, & 1 \le t \le c_0 \alpha^{-3/4} \qquad (\text{\textbf{log-free! removes all }}\log^3(1/\alpha)), \\[10pt]
  \dfrac{C_{\mathrm{dr}}}{\alpha^2}\log\!\left(e + \dfrac{1}{\alpha}\right), & c_0 \alpha^{-3/4} < t < C_2 \alpha^{-1}, \\[10pt]
  C_{\mathrm{dr}}\,\dfrac{t}{\alpha}\log\!\left(e + \dfrac{t}{\alpha}\right), & t \ge C_2 \alpha^{-1}.
\end{cases}$$
*Moreover, for all $L \ge \max(e^4, c_1 t^4)$, there exists an operator $\widetilde U_L^{\mathrm{td}}$ with $\|U_{0\to t} - \widetilde U_L^{\mathrm{td}}\|_{\mathrm{op}} \le e^{-L}$ and log-free Schmidt rank $\log \operatorname{SR}(\widetilde U_L^{\mathrm{td}}) \le C' L^{2/3}$ across cut $(0, 1)$.*

**Proof.**
Coarse-grain into width-$R$ super-sites as in Section 4, so every off-diagonal block has $r_j = 1$ and the time-dependent cut-count rate obeys $K_\eta[0, t] = \int_0^t \sum_{r=1}^\ell K_r(s) e^{\eta r}\, ds \le \kappa t \ell e^\eta$ for **every** $\eta > 0$ (with $\kappa = g R$).

Apply Theorem 4 (`thm:time-dependent-low-BSR`, Eqs. (614)–(617)) of `arXiv:2609.27497` using the **optimized** common-basis construction (`eq:td-final-BSR-optimized-factor`, Eq. (617)), while keeping the fixed microscopic localization rate $\mu_0 = O(1)$ inside `lem:td-transported-localization` so that the short-time interval $t_c = \Omega(1)$, step count $M \le C(1 + t)$, and constants $c_2, C_2 > 0$ remain independent of $\eta$, $t$, $\ell$, $Q$, and $J$. Because the finite-range cut-count bound in §4 applies to the first term in Eq. (614) for every $\eta > 0$, choosing $Q$ via Lemma 2.1 with $A = \kappa t \ell$ and $B = L + \log(4 N_{\mathrm{ph}}(Q))$ yields cut-count error $\le \frac{1}{2} e^{-L}$ with
$$s_Q = \left\lfloor \frac{2 Q}{\ell} \right\rfloor \le C_1\left(t + \frac{L + \log^2(e + L + t\ell)}{\ell \log\!\left(e + \dfrac{L}{\kappa t\ell}\right)}\right),$$
and choosing $J := \lceil c_2^{-1}(\Gamma_{\mathrm{off}}(t) + C_2 b_Q t + L + \log(2 N_{\mathrm{ph}}(Q))) \rceil \le C_1(L + t\ell + \log^2(e + L + t\ell))$ yields branch error $\le \frac{1}{2} e^{-L}$, so $\|U_{0\to t} - \widetilde U_{t,Q,J}^{\mathrm{td}}\|_{\mathrm{op}} \le e^{-L}$.

In 1D, Eq. (630) (`eq:td-bQJ-one-dimensional`) of `arXiv:2609.27497` gives $\mathfrak{b}_Q(J) \le C_0 \log(e + Q + J)$. Using the binomial factors in Eqs. (615)–(617) and the buffer conversion $d_R^{2\ell}$, the Schmidt rank exponent $\Phi_{\mathrm{dr}}(L; \ell) := \log \operatorname{SR}(\widetilde U_{t,Q,J}^{\mathrm{td}})$ satisfies
$$\Phi_{\mathrm{dr}}(L; \ell) \le C_*\!\left[\ell + \log N_{\mathrm{ph}}(Q) + s_Q \log\!\left(e\left(1 + \frac{M}{s_Q}\right)\right) + s_Q \log\!\left(e\left(1 + \frac{J}{s_Q}\right)\right) + \sqrt{s_Q (J + s_Q)\log(e + Q + J)}\right].$$

We now apply Lemma 2.2 in the three regimes:

1. **Fixed-time / small-$\alpha$ regime ($1 \le t \le c_0 \alpha^{-3/4}$):**
   For $L \ge \max(e^4, c_1 t^4)$ (with $c_1 := \max(1, (2\kappa)^4)$), set $\ell := \lceil L^{2/3} \rceil$. Since $\ell\le 2L^{2/3}$, $L/(\kappa t \ell) \ge (2\kappa)^{-1} L^{1/3}/t \ge L^{1/12}$, so $\log(e + L/(\kappa t \ell)) \ge \frac{1}{12}\log(e + L)$. Since $t \le L^{1/4}$ and $t\ell \le 2 L^{11/12}$, we have $Q \le C_a \frac{L}{\log(e+L)}$, $s_Q \le C_a \frac{L^{1/3}}{\log(e + L)}$, $J \le C_a L$, and $\log(e + Q + J) \le C_a \log(e + L)$. **The logarithms cancel identically in the optimized shell-rank factor:**
   $$\sqrt{s_Q (J + s_Q) \log(e + Q + J)} \le C_b \sqrt{\frac{L^{1/3}}{\log(e + L)} \cdot L \cdot \log(e + L)} = C_b L^{2/3}.$$
   The remaining terms are strictly lower order: $\ell = O(L^{2/3})$, $\log N_{\mathrm{ph}}(Q) = O(\log^2 L)$, $s_Q\log(e(1+M/s_Q)) = O(L^{1/3})$, and $s_Q\log(e(1+J/s_Q)) = O(L^{1/3})$. Thus $\Phi_{\mathrm{dr}}(L; \lceil L^{2/3}\rceil) \le C_D L^{2/3}$ for all $L \ge \max(e^4, c_1 t^4)$ (proving the log-free rank bound!). Setting $L_0 := \lceil (4 C_D)^3/\alpha^3 \rceil$ and $c_0 := (4 C_D)^{3/4} c_1^{-1/4}$, every $t \le c_0 \alpha^{-3/4}$ has $c_1 t^4 \le L_0$, so every $L \ge L_0$ obeys $(1-\alpha)\Phi_{\mathrm{dr}}(L+1) \le C_D (2 L)^{2/3} \le \alpha L$. Lemma 2.2 gives $E_\alpha(t) \le C_D L_0^{2/3} + \frac{\log(4/\alpha)}{1-\alpha} \le C_{\mathrm{dr}} / \alpha^2$.

2. **Long-time regime ($t \ge C_2 / \alpha$):**
   For $L \ge t$, set $\ell := \max(2, \lceil L / t \rceil)$. Then $\kappa t \ell \asymp L$, so $Q \le C_a L$, $s_Q = \lfloor 2 Q / \ell \rfloor \le C_a t$, $J \le C_a L$, and $M \asymp t$. Hence
   $$\Phi_{\mathrm{dr}}(L;\; \lceil L/t \rceil) \le C_1'' \frac{L}{t} + C_2'' \sqrt{t L \log(e + L)} + C_3''\big(t + t\log(e + L/t) + \log^2(e + L)\big).$$
   Take $C_2 := 8 C_1''$ and $L_0 := \lceil \frac{K t}{\alpha^2}\log(e + t/\alpha) \rceil$ with $K$ sufficiently large. For $t \ge C_2/\alpha$ and every $L \ge L_0$: $C_1'' \frac{L+1}{t} \le \frac{\alpha}{4} L$; $\frac{L}{\log(e + L)} \ge \frac{L_0}{\log(e + L_0)} \ge \frac{K t}{3 \alpha^2} \ge \frac{16 (C_2'')^2 t}{\alpha^2}$ (for $K \ge 48 (C_2'')^2$), so $C_2''\sqrt{t(L+1)\log(e+L+1)} \le \frac{\alpha}{4} L$; and the remaining terms are $\le \frac{\alpha}{4} L$. Thus $(1-\alpha)\Phi_{\mathrm{dr}}(L+1) \le \alpha L$ for all $L \ge L_0$. Since $L_0 / t \asymp \frac{1}{\alpha^2}\log(e + t/\alpha) \le \frac{t}{C_2 \alpha}\log(e + t/\alpha)$ and $\sqrt{t L_0 \log(e + L_0)} \asymp \frac{t}{\alpha}\log(e + t/\alpha)$, Lemma 2.2 gives $E_\alpha(t) \le C_{\mathrm{dr}} \frac{t}{\alpha}\log(e + t/\alpha)$.

3. **Crossover regime ($c_0 \alpha^{-3/4} < t < C_2 / \alpha$):**
   Set $\ell := \lceil L^{2/3} \log^{1/3}(e + L) \rceil$ and $L_0 := \lceil \frac{K'}{\alpha^3}\log(e + 1/\alpha) \rceil$ with $K'$ sufficiently large. For $L \ge L_0$ and $t < C_2/\alpha$, we have $\ell \le \frac{\alpha}{8 C_2} L$ (for $K'$ large), so $t \ell = O(L)$ and $J = O(L)$, while $s_Q \le C_a(t + L/\ell) = C_a\big(t + L^{1/3}\log^{-1/3}(e+L)\big)$. Therefore
   $$\sqrt{s_Q (J + s_Q)\log(e + Q + J)} \le C_a'\!\left(\sqrt{t L \log(e + L)} + L^{2/3}\log^{1/3}(e + L)\right).$$
   For $K'$ sufficiently large, every $L \ge L_0$ obeys $(1-\alpha)\Phi_{\mathrm{dr}}(L+1) \le \alpha L$, and at $L = L_0$:
   $$L_0^{2/3}\log^{1/3}(e + L_0) \asymp \frac{1}{\alpha^2}\log\!\left(e + \frac{1}{\alpha}\right), \qquad \sqrt{t L_0 \log(e + L_0)} \lesssim \frac{1}{\alpha^2}\log\!\left(e + \frac{1}{\alpha}\right).$$
   Lemma 2.2 yields $E_\alpha(t) \le \frac{C_{\mathrm{dr}}}{\alpha^2}\log(e + 1/\alpha)$. $\square$

---

## 6. Constants for a known nearest-neighbor protocol and a Gaussian comparison

**Attribution.** We use Mackay, Kim, Vu and Kuwahara, [Theorem 7, §X.1.1, Eqs. (755)–(777)](https://arxiv.org/pdf/2609.27497), at graph distance $r=1$. Their ancilla–qutrit encoder and cut pulse already have $d_0=6$, $R=1$, $g=1$ and duration below $0.542$ in this case. Set the Hamiltonian to zero for the remaining time. Their Lemmas 44–45, Eqs. (784) and (792), give the fixed-time order: the projected amplitude costs $\exp[-O(b^2)]$ while the entangled block gains order $b$ in the entropy. Taking $b$ of order $c/\alpha$ with sufficiently small fixed $c$ balances $b$ against $\alpha b^2$. This gives $\Omega(1/\alpha)$ already in their work. Below we change pulse sizes and track constants using Lemma 2.3. The estimates here do not claim a new encoder.

### Protocol Construction ($R = 1$, Local Dimension $d_0 = 6$, Bond Norm $\le 1$)

Fix an integer $b \ge 1$ and consider any finite chain $\Lambda$ containing the $2b$ sites $\{-b+1, \dots, 0, 1, \dots, b\}$. Assign each site a local Hilbert space of dimension $d_0 = 6 \cong \mathbb{C}^2_{\mathrm{anc}} \otimes \mathbb{C}^3_{\mathrm{msg}}$ (only the two boundary sites $0$ and $1$ actively use their ancilla qubits $a_A, a_B \in \{0, 1\}$; the message qutrits are labeled $q_{A, j}$ on site $1 - j$ and $q_{B, j}$ on site $j$ for $j = 1, \dots, b$). Start in the pure product state
$$|\psi_0\rangle = \big(|0\rangle_{a_A} \otimes |2\rangle^{\otimes b}_{q_A}\big) \otimes \big(|0\rangle_{a_B} \otimes |2\rangle^{\otimes b}_{q_B}\big)$$
(with any passive product state on sites outside $\{-b+1, \dots, b\}$).

For every bitstring $\sigma = (\sigma_1, \dots, \sigma_b) \in \{0, 1\}^b$, define the $b$ local Hermitian encoder generators on side $B$ (and identically mirrored on side $A$):
$$H^{(B)}_1(\sigma) := |1\rangle\langle 1|_{a_B} \otimes \big(|2\rangle\langle \sigma_1| + |\sigma_1\rangle\langle 2|\big)_{q_{B, 1}},$$
$$H^{(B)}_j(\sigma) := \big(|0\rangle\langle 0| + |1\rangle\langle 1|\big)_{q_{B, j-1}} \otimes \big(|2\rangle\langle \sigma_j| + |\sigma_j\rangle\langle 2|\big)_{q_{B, j}} \qquad (j = 2, \dots, b).$$
Each $H^{(B)}_j(\sigma)$ is Hermitian of operator norm **exactly $1$**, acts on site $1$ (for $j=1$) or on the adjacent bond $(j-1, j)$ (for $j \ge 2$), and is disjoint from $H^{(A)}_j(\sigma)$. Define the sequential local encoder $E_B(\sigma) := e^{i \Delta_b H^{(B)}_b(\sigma)} \cdots e^{i \Delta_b H^{(B)}_1(\sigma)}$ and $E(\sigma) := E_A(\sigma) \otimes E_B(\sigma)$. Across the single nearest-neighbor cut bond $(0, 1)$, define the Hermitian norm-$1$ cut generator
$$K := e^{i \theta_b} |1\rangle\langle 0|_{a_A} \otimes |1\rangle\langle 0|_{a_B} + e^{-i \theta_b} |0\rangle\langle 1|_{a_A} \otimes |0\rangle\langle 1|_{a_B}, \qquad \theta_b := \pi(b - 1/2).$$
Set the strictly nearest-neighbor piecewise-constant driven protocol to execute, sequentially for all $2^b$ strings $\sigma \in \{0, 1\}^b$, the three stages $E(\sigma)^\dagger$ (duration $b \Delta_b$), $e^{i \Delta_{1,b} K}$ (duration $\Delta_{1,b}$), and $E(\sigma)$ (duration $b \Delta_b$), implementing the exact unitary
$$U_b = \prod_{\sigma \in \{0, 1\}^b} E(\sigma)\, e^{i \Delta_{1,b} K}\, E(\sigma)^\dagger = \prod_{\sigma \in \{0, 1\}^b} e^{i \Delta_{1,b} K_\sigma}, \qquad K_\sigma := E(\sigma) K E(\sigma)^\dagger,$$
in total time $T_b = 2^b (2 b \Delta_b + \Delta_{1,b})$ with every active Hamiltonian term strictly nearest-neighbor ($R = 1$) and of norm $\le 1$ (and at most one active bond per side at any instant, so uniform $g$-extensivity is $g = 1$). Choose
$$\Delta_b := \frac{1}{4 b 2^b}, \qquad c_b := \sin^b(\Delta_b), \qquad \Delta_{1,b} := \frac{1}{10}\, 2^{-3b/2} c_b^2.$$
Then $T_b = \frac{1}{2} + \frac{1}{10} 2^{-b/2} c_b^2 < 0.6 < 1$ for every $b \ge 1$ (after $T_b$, set $H(t) = 0$ on $[T_b, 1]$).

### Theorem 4 (Strictly Nearest-Neighbor Interacting Driven Lower Bound)

1. *(Fixed Time $t = 1$, $d_0 = 6, R = 1, g = 1$):* On chains with $L_A,L_B\ge b$, for every $b \ge 1$ and every $0 < \alpha < 1/2$, the protocol above produces $|\Psi_b\rangle = U_b |\psi_0\rangle$ at time $t = 1$ obeying
   $$E_\alpha(\rho_A(1)) \ge (b - 1)\log 2 - \frac{\log 5}{1 - \alpha} - \frac{\alpha}{1 - \alpha}\big(8 b^2 + 85\big).$$
   In particular, optimizing $b = \lfloor \frac{(1-\alpha)\log 2}{16\alpha} \rfloor$ yields, for every $0 < \alpha \le 1/700$ and every cut with $L_A,L_B\ge b$,
   $$E_\alpha(1) \ge \frac{1}{100\,\alpha}.$$
2. *(All $t \ge 1$ and $0 < \alpha < 1/2$, $d_0 = 12, R = 1, g = 3/2$):* Composing the half-norm driven protocol ($\Delta_b^{\mathrm{half}} := \frac{1}{8 b 2^b}$, bond norm $\le 1/2$, duration $T_b^{\mathrm{half}} = 2^b(4 b \Delta_b^{\mathrm{half}} + 2\Delta_{1,b}) < 0.65 < 1$, envelope $-\log(a_b^2) \le 8 b^2 + 130$) on a parallel rail alongside Rail 1 of Theorem 1 (Néel XX chain, bond norm $\le 1/2$) on sufficiently long chains gives a strictly nearest-neighbor ($R = 1, d_0 = 12$, total bond norm $\le 1$) driven chain satisfying, for **all** $t \ge 1$ and **all** $0 < \alpha < 1/2$,
   $$E_\alpha^{\mathrm{driven, FR}}(t) \ge \frac{1}{4100}\left(t + \frac{1}{\alpha}\right).$$

**Proof.**
Write $U_b = I + i \Delta_{1,b} \sum_{\sigma \in \{0,1\}^b} K_\sigma + R_b$. Expanding $e^{i\Delta_{1,b} K_\sigma} = I + i\Delta_{1,b} K_\sigma + \sum_{m \ge 2} \frac{(i\Delta_{1,b} K_\sigma)^m}{m!}$ with $\|K_\sigma\|_{\mathrm{op}} = 1$ and setting $x_b := 2^b \Delta_{1,b} = \frac{1}{10} 2^{-b/2} c_b^2 \le \frac{1}{10}$ yields
$$\|R_b\|_{\mathrm{op}} \le e^{x_b} - 1 - x_b \le x_b^2.$$

Let $P_{\mathcal{F}} = P_{\mathcal{F}, A} \otimes P_{\mathcal{F}, B}$ be the product orthogonal projection onto the $2^b \times 2^b$-dimensional **flag subspace** $\operatorname{span}\{|1, \sigma\rangle_A \otimes |1, \tau\rangle_B : \sigma, \tau \in \{0, 1\}^b\}$ (where all $b$ message qutrits on both sides lie in $\{0, 1\}$ and both ancillas are in $|1\rangle$). Observe:
- $P_{\mathcal{F}} |\psi_0\rangle = 0$.
- $E(\sigma)^\dagger |\psi_0\rangle = |\psi_0\rangle$ identically (since $a_A = a_B = 0$ annihilates $H_1(\sigma)$ and $q_{j-1} = 2$ annihilates $H_j(\sigma)$ for $j \ge 2$).
- $K |\psi_0\rangle = e^{i \theta_b} |1, 2^b\rangle_A \otimes |1, 2^b\rangle_B$.
- Under $E_B(\sigma) = e^{i\Delta_b H^{(B)}_b(\sigma)} \cdots e^{i\Delta_b H^{(B)}_1(\sigma)}$, the unique path turning all $b$ qutrits from $2$ into $\{0, 1\}$ flips $q_{B,1}: 2 \to \sigma_1$, then $q_{B,2}: 2 \to \sigma_2$, ..., then $q_{B,b}: 2 \to \sigma_b$, acquiring amplitude $(i\sin\Delta_b)^b = i^b c_b$ on $|1, \sigma\rangle_B$ and zero on all other $|1, \tau\rangle_B$ ($\tau \neq \sigma$). Thus
  $$P_{\mathcal{F}}\big(i \Delta_{1,b} K_\sigma\big)|\psi_0\rangle = \big(i e^{i \theta_b} \cdot (i^b c_b)^2\big)\,\Delta_{1,b} |1, \sigma\rangle_A |1, \sigma\rangle_B = \Delta_{1,b} c_b^2 |1, \sigma\rangle_A |1, \sigma\rangle_B,$$
  since $i e^{i\pi(b - 1/2)} (-1)^b = i (-i)(-1)^b (-1)^b = +1$.

Summing over all $\sigma \in \{0, 1\}^b$ gives $P_{\mathcal{F}} (i \Delta_{1,b} \sum_\sigma K_\sigma) |\psi_0\rangle = A_{0,b} |\Phi_b\rangle$, where $A_{0,b} := 2^{b/2} c_b^2 \Delta_{1,b}$ and $|\Phi_b\rangle := 2^{-b/2}\sum_\sigma |1, \sigma\rangle_A |1, \sigma\rangle_B$ is maximally entangled of rank $2^b$. Our choice $\Delta_{1,b} = \frac{1}{10} 2^{-3b/2} c_b^2$ gives
$$\frac{x_b^2}{A_{0,b}} = \frac{2^{2b} \Delta_{1,b}^2}{2^{b/2} c_b^2 \Delta_{1,b}} = \frac{2^{3b/2}\Delta_{1,b}}{c_b^2} = \frac{1}{10}.$$
Setting $|\psi_{\mathrm{flag}}\rangle := P_{\mathcal{F}} |\Psi_b\rangle$, $a_b := \||\psi_{\mathrm{flag}}\rangle\|_2$, and $|\hat\psi_{\mathrm{flag}}\rangle := a_b^{-1} |\psi_{\mathrm{flag}}\rangle$, the triangle inequality gives
$$a_b \ge A_{0,b} - \|R_b\|_{\mathrm{op}} \ge \frac{9}{10} A_{0,b} = \frac{9}{100}\, 2^{-b} c_b^4, \qquad \||\hat\psi_{\mathrm{flag}}\rangle - |\Phi_b\rangle\|_2 \le \frac{2 x_b^2}{a_b} \le \frac{2}{9}.$$
Let $\sigma_{\mathrm{flag}} := \operatorname{Tr}_B(|\hat\psi_{\mathrm{flag}}\rangle\langle\hat\psi_{\mathrm{flag}}|)$ with ordered eigenvalues $\mu_1 \ge \dots \ge \mu_{2^b}$. Every vector of Schmidt rank $\le 2^{b-1}$ has $\ell_2$-distance at least $1/\sqrt{2}$ from $|\Phi_b\rangle$, so by Eckart–Young–Mirsky on $|\hat\psi_{\mathrm{flag}}\rangle$,
$$\sum_{j = 2^{b-1} + 1}^{2^b} \mu_j \ge \left(\frac{1}{\sqrt{2}} - \frac{2}{9}\right)^2 > 0.235 > \frac{1}{5}.$$
Since $\mu_j \le 2^{-(b-1)}$ for all $j > 2^{b-1}$ (as $\sum_{i=1}^{2^{b-1}} \mu_i \le 1$), we obtain $\operatorname{Tr}(\sigma_{\mathrm{flag}}^\alpha) \ge \sum_{j > 2^{b-1}} \mu_j \cdot (2^{b-1})^{1-\alpha} \ge \frac{1}{5} \cdot 2^{(b-1)(1-\alpha)}$, hence $E_\alpha(\sigma_{\mathrm{flag}}) \ge (b - 1)\log 2 - \frac{\log 5}{1-\alpha}$. Applying **Lemma 2.3** immediately gives
$$E_\alpha(\rho_A(1)) \ge (b - 1)\log 2 - \frac{\log 5}{1 - \alpha} - \frac{\alpha}{1 - \alpha}\log\!\left(\frac{1}{a_b^2}\right).$$

*Elementary global quadratic envelope for all $b \ge 1$:* Since $\Delta_b \le 1/8$, $\sin \Delta_b \ge \Delta_b(1 - \Delta_b^2/6) > \Delta_b / 1.01$, so $\log(1/\sin\Delta_b) \le b\log 2 + \log(4.04\, b)$ and
$$\log\!\left(\frac{1}{a_b^2}\right) \le 2\log\!\left(\frac{100}{9}\right) + (8\log 2)\, b^2 + 2 b \log 2 + 8 b \log(4.04\, b).$$
Using $\log b = \log(b/8) + \log 8 \le \frac{b}{8} - 1 + \log 8 < \frac{b}{8} + 1.08$ for all $b \ge 1$ and $8(1 - \log 2) > 2.45$,
$$\log\!\left(\frac{1}{a_b^2}\right) - 8 b^2 \le 4.82 + b^2 - 2.45 b^2 + 21.23 b \le 4.82 + \frac{21.23^2}{4 \times 1.45} < 82.6 < 85 \qquad (\forall b \ge 1).$$
Substituting into the Rényi lower bound proves the first assertion of (1). Choosing $b = \lfloor \frac{(1-\alpha)\log 2}{16\alpha} \rfloor$ for $0 < \alpha \le 1/700$ gives $b \ge \frac{(1-\alpha)\log 2}{16\alpha} - 1$ and $8 b^2 \le \frac{(1-\alpha)^2(\log 2)^2}{32\alpha^2}$, so
$$E_\alpha(\rho_A(1)) \ge \frac{(1-\alpha)(\log 2)^2}{32\alpha} - 2\log 2 - \frac{\log 5}{1-\alpha} - \frac{85\alpha}{1-\alpha} \ge \frac{0.01498}{\alpha} - 3.13 \ge \frac{0.0105}{\alpha} > \frac{1}{100\,\alpha}.$$

At each interior site the two XX bonds contribute $1/2+1/2$ and the encoder adds at most $1/2$. These commute on their separate rails and the resulting incident strength bound is $3/2$. The combined bond norm is at most one. There is no time rescaling, so the coefficient $1/4100$ is unchanged.

For (2), replacing $\Delta_b$ by $\Delta_b^{\mathrm{half}} = \frac{1}{8 b 2^b}$ replaces $4.04$ by $8.08$ (adding $8 b \log 2 \approx 5.55 b$), giving $\log(1/a_b^2) - 8 b^2 \le 4.82 + \frac{26.78^2}{4 \times 1.45} < 128.5 < 130$ for all $b \ge 1$ and $E_\alpha^{\text{Rail B}}(t) \ge \frac{1}{100\,\alpha}$ for $\alpha \le 1/700$. On the parallel qubit rail, Rail 1 of Theorem 1 on a finite chain of length $2L$ ($L \ge L_0(t)$ sufficiently large to preserve at least $99\%$ of the infinite-chain bound, with bond norm $\le 1/2$) gives $E_\alpha^{\text{Rail A}}(t) \ge 0.99 \cdot \frac{\log 2}{2} t$ for all $t \ge 1$. For $\alpha \le 1/700$, adding the two rails gives $E_\alpha(t) \ge 0.99 \frac{\log 2}{2} t + \frac{1}{100\,\alpha} > \frac{1}{4100}(t + 1/\alpha)$. For $\alpha \in (1/700, 1/2)$, Rail A alone gives $E_\alpha^{\text{Rail A}}(t) \ge 0.99 \frac{\log 2}{4} t + 0.99 \frac{\log 2}{4} \ge 0.99 \frac{\log 2}{4} t + \frac{0.99 \log 2}{2800\,\alpha} > \frac{1}{4100}(t + 1/\alpha)$ uniformly for all $t \ge 1$ and $0 < \alpha < 1/2$. $\square$

### Corollary 6.1 (fixed-time separation with pure Gaussian product inputs on the quadratic side)

For $t=1$ and $\alpha\to0^+$, the supremum over finite-range quadratic dynamics starting in pure Gaussian product states, with fixed range, mode count and rate bound, is $O(1/(\alpha\log(e+1/\alpha)))$ by Theorem 1. Nearest-neighbor interacting drives with $d_0=6$ and $g=1$ attain at least $1/(100\alpha)$ for $\alpha\le1/700$ on sufficiently long chains by Theorem 4(1). The ratio of the two suprema is thus $\Omega(\log(1/\alpha))$ in this comparison. Extending the quadratic argument to other inputs would require a different proof, as discussed in [review #1204](https://github.com/OpenRSI-Foundation/physics-commons/issues/1204).

---

## 7. Remaining Open Frontiers for Strictly Finite-Range 1D Chains

Our own Gaussian bounds leave the window $\alpha^{-1/2}<t<\alpha^{-1}$ unresolved. See [review #1204](https://github.com/OpenRSI-Foundation/physics-commons/issues/1204) for the reviewers’ independent proposal to close it. Theorems 2–3 remove the fixed-time logarithms, but retain logarithms for longer times. The nearest-neighbor driven order at fixed time follows from Mackay et al., Theorem 7 at $r=1$ and Lemmas 44–45. The following questions concern interacting chains.

1. **Single $\log(1/\alpha)$ gap in fixed-$t$ static interacting chains:** Theorem 2 proves the log-free upper bound $E_\alpha^{\mathrm{static, FR}}(1) = O(1/\alpha)$, while Theorem 1(2) gives the strictly nearest-neighbor static lower bound $\Omega\!\big(\frac{1}{\alpha\log(e+1/\alpha)}\big)$. Closing this single logarithmic factor requires either: (a) a strictly finite-range interacting static construction beating free fermions at $t = 1$ (e.g., achieving $p_k \ge c^{-k}$ rather than factorial $(2k)^{-2k}$ decay in the entanglement spectrum), or (b) an interacting static BSR improvement giving $\Phi_{\mathrm{st}}(L) = O(\sqrt{L}/\log^{1/2} L)$ — note that in our Theorem 2 proof, the buffer cost $2 R (\log d_0) \ell$ and the commutator rank $s_Q \log(1 + N/s_Q) \asymp \frac{L}{\ell\log L} \cdot \log L = L/\ell$ balance at $\ell = \sqrt{L}$ precisely because $\log(N/s_Q)$ cancels the Poisson $1/\log L$.
2. **The $1/\alpha$ vs $1/\alpha^2$ gap in fixed-$t$ driven interacting chains (the Nearest-Neighbor Bridge Obstruction):** Theorem 3 proves the log-free upper bound $E_\alpha^{\mathrm{driven, FR}}(1) = O(1/\alpha^2)$, whereas Theorem 4 achieves $\Omega(1/\alpha)$. Why does the parallel multi-block construction of `arXiv:2609.27497` Theorem 9 (which achieves $\Omega(1/\alpha^2)$ under **exponentially decaying** interactions $e^{-r}$) fail under strict finite range $R = 1$?
   - In `arXiv:2609.27497` (*Uniform explicit $\alpha^{-2}$ lower bound*, Theorem 9), $K \asymp 1/\alpha$ disjoint blocks are run in parallel across a single cut, where block $m \in \{1, \dots, K\}$ sits at distance $r_m \asymp m$ from the cut and directly couples across the cut in **one** long-range jump of strength $e^{-r_m}$. Because the distance penalty $\alpha r_m$ stays comparable to the per-block entropy $b \asymp 1/\alpha$, each of the $K \asymp 1/\alpha$ parallel blocks independently contributes $\Omega(1/\alpha)$, summing to $\Omega(1/\alpha^2)$.
   - Under **strictly nearest-neighbor** ($R = 1$) interactions, block $m$ at distance $D_m \ge m b$ from the cut **cannot** jump across the cut in one step: transporting its excitation across $D_m$ intermediate sites to reach bond $(0, 1)$ requires at least $D_m$ sequential nearest-neighbor pulses of angles $\Delta_j$, attenuating the amplitude by a **factorial** factor $\sim (\Delta)^{D_m} \sim (c / D_m)^{D_m} = e^{-\Omega(D_m \log D_m)}$ (or, if done with $O(1)$-angle swaps, serializing the $K$ blocks through the single cut $(0, 1)$ and forcing the time budget $\sum_{m=1}^K \tau_m \le 1$ to divide among all $K$ blocks). Determining whether a genuinely different strictly finite-range driven mechanism can overcome this single-cut serialization bottleneck — or whether the true strictly finite-range driven scaling at fixed $t = 1$ is strictly smaller than $1/\alpha^2$ — is a sharp open problem.

---

## 8. Independent Verification and Verified Sources

The script checks identities and finite examples, including a regression from #1204 where the head of the analytic estimate divided by the target exceeds 8.4144 at $t=1000,\alpha=1/4,r_f=R=g_{\mathrm{off}}=1$. The head alone exceeds the former 16-point sample maximum. The argument for a uniform constant is analytic in §3. These tests do not verify an all-regime Lean milestone.

### Sources Used
1. H. Mackay, D. Kim, T. V. Vu, and T. Kuwahara, *Optimal low-rank compression of quantum dynamics* (2026): https://arxiv.org/abs/2609.27497
2. D. Toniolo and S. Bose, *The dynamical $\alpha$-Rényi entropies of local Hamiltonians grow at most linearly in time* (2024/2025): https://arxiv.org/abs/2408.00743
3. D. Kim, Y. Kimura, H. Mackay, Y. Mitsuhashi, H. Nishikawa, C. Rubiliani, C. Shang, A. Ukai, and T. Kuwahara, *Spectral Small-Incremental-Entangling: Breaking Quasi-Polynomial Complexity Barriers in Long-Range Interacting Systems* (2025): https://arxiv.org/abs/2509.12014
4. Physics Commons, PC-5540: https://openrsi.foundation/openrsi-physics/#commons/p/PC-5540
5. Xinglang Zhang and Zhiqing Cui, [community review of the original solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/1204).
