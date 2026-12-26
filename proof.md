# Mathematical Proofs, Forensic Audit, and Literature Reconciliations for PC-5040

**Problem:** [PC-005040](https://openrsi.foundation/openrsi-physics/#commons/p/PC-005040) — *Catalytic reaction mechanism and intermediate energetics of nitrogenase dinitrogen reduction at the FeMo-cofactor*.

**Claim scope:** This document provides a **partial result**. It does **not** perform ab initio electronic-structure or QM/MM calculations of FeMo-cofactor reaction intermediates ($E_1$–$E_8$), does **not** resolve the competing protonation/hydride/sulfide-binding pathways to chemical accuracy ($\sim 1\,\mathrm{kcal/mol}$), and does **not** resolve the experimental turnover mechanism of Mo-nitrogenase. Instead, it rigorously audits the archived 32,768-row 8-state Markov-cycle identifiability benchmark (`archive/solve.cpp`, `archive/results_0..3.json.gz`), proves and certifies five self-contained theorems (**Theorems 1–5**) connecting unicyclic and branched Lowe–Thorneley kinetics, thermodynamic-uncertainty / randomness bounds, electronic-structure error propagation, and FeMo-co $E_0$ spin-charge combinatorics, and reconciles them verbatim with the three cited primary sources (`arXiv:1605.03590v2`, `arXiv:2601.04621v2`, `PMC13398036`).

---

## 0. Forensic Audit of `archive/solve.cpp` and `archive/results_0..3.json.gz`

The original archived solver (`archive/solve.cpp`, 44 lines) is a multi-problem template shared by `PC-6075`, `PC-4098`, and `PC-5040`. For `id = 5040`, task index $t \in \{0, 1, 2, 3\}$ sets $a = 0.5 + 0.5\,t \in \{0.5, 1.0, 1.5, 2.0\}$ and draws $n_{\mathrm{rows}} = 8192$ independent realizations of eight i.i.d. log-normal mean holding times:
$$
h_j = \exp(a Z_j), \qquad Z_j \stackrel{\mathrm{i.i.d.}}{\sim} \mathcal{N}(0, 1), \qquad j = 0, \dots, 7,
$$
seeded deterministically via `mt19937_64(((uint64_t)id << 32) + ((uint64_t)t << 24) + i)`. It writes six columns `["A","B","C","D","E","F"]`:
$$
A = a,\quad B = T = \sum_{j=0}^{7} h_j,\quad C = J = \frac{1}{T},\quad D = d_{\mathrm{TV}}(\pi, \pi^{\mathrm{rev}}) = \frac{1}{2T}\sum_{j=0}^{7}|h_j - h_{7-j}|,\quad E = |T - R|,\quad F = V = \sum_{j=0}^{7} h_j^2,
$$
where $R = \sum_{j=0}^{7} h_{7-j}$ and $\pi_j = h_j / T$.

### Defects and subtleties identified in `archive/solve.cpp`

1. **Unchecked multi-problem fallthrough & missing CLI/I/O guards:** `solve.cpp` tests `if (id == 6075) ... else if (id == 4098) ... else { ... }`, so any unrecognized problem ID silently executes the `PC-5040` branch; `argc < 4` causes undefined behavior, `atoi` silently coerces invalid strings to `0`, `t` is unchecked, and `ofstream` write failures are ignored. Unused symbols `pi`, `sq` (for 5040), and `U` remain from the shared template.
2. **Column-`F` ("dwell variance") labeling ambiguity:** `archive/README.md` describes column `F` as *"dwell variance"*. For a continuous-time Markov cycle with independent exponential holding times $\tau_j \sim \mathrm{Exp}(\text{rate } 1/h_j)$ (so $\mathbb{E}[\tau_j] = h_j$ and $\mathrm{Var}(\tau_j) = h_j^2$), $V = \sum_{j=0}^{7} h_j^2$ **equals the cycle-time variance** $\mathrm{Var}(T_{\mathrm{cyc}})$. However, it is **not** the empirical population variance of the eight mean dwell times $\{h_j\}$,
   $$
   \mathrm{Var}_{\mathrm{pop}}(h) = \frac{V}{8} - \frac{T^2}{64} = \frac{V(8r - 1)}{64r}, \qquad r := \frac{V}{T^2} \in \left[\tfrac{1}{8}, 1\right],
   $$
   nor the Bessel-corrected sample variance $\frac{8}{7}\mathrm{Var}_{\mathrm{pop}}(h)$, nor the stationary-weighted dwell variance $\mathrm{Var}_\pi(h) = \sum_{j=0}^{7}\pi_j(h_j - V/T)^2$. Indeed, $V / \mathrm{Var}_{\mathrm{pop}}(h) = 64r/(8r-1) \ge 64/7 \approx 9.142857$ for every $h \in \mathbb{R}_{>0}^8$ (archived minimum: `9.149383`), and $V / \mathrm{Var}_{\mathrm{samp}}(h) \ge 8$ strictly, diverging as $r \to 1/8^+$.
3. **Output precision truncation (`setprecision(11)`):** Truncating IEEE-754 `double` output to 11 significant decimal digits loses ~6 digits of binary64 round-trip precision (requiring `setprecision(17)`), producing `max |C * B - 1| = 5.396428e-11` across the 32,768 archived rows instead of $\sim 2\times 10^{-16}$.
4. **Column `E` is purely IEEE-754 rounding noise:** In exact arithmetic $T - R = 0$ identically; `16,516 / 32,768` (`50.4%`) archived rows have `E = 0`, and the remaining `16,252` nonzero entries reflect binary64 addition non-associativity, strictly bounded by Higham's forward-error bound (`max E/T = 5.722390e-16 <= 2*gamma_7 = 1.554312e-15`; **Theorem 1(d)**).
5. **Single-permutation blind spot:** `solve.cpp` compares $\pi$ only against its single order-2 reversal $\pi^{\mathrm{rev}}_j = \pi_{7-j}$, omitting the remaining `5,038` non-identity inequivalent cyclic orderings modulo $\mathbb{Z}_8$ (`7! = 5040` total) and the full $S_8$ (`40,320`) extrema (**Theorem 1(c)**).
6. **Severe heavy-tail sampling failure at $a = 1.5, 2.0$:** At $a = 2.0$, $h^2 \sim \mathrm{LogNormal}(0, 16)$ has excess kurtosis $6.235 \times 10^{27}$; the archived sample mean $\bar V_{8192} = 52{,}388.36$ overshoots the exact $\mathbb{E}[V] = 8e^8 = 23{,}847.66$ by **+119.7%**, a **single row** (`max_V = 321,713,531.94`) contributes **74.96%** of $\sum V$, the top 10 rows contribute **84.06%**, and the empirical RSE (`0.750`) underestimates the true analytic RSE (`11.644`, i.e., `1,164%`) by **15.5×** (**Theorem 2(b)**).
7. **Zero molecular/biological input:** As stated in `archive/README.md`, the benchmark contains no FeMo-co geometries, electronic Hamiltonians, protein electrostatics, or biological kinetic fits.

| Task $t$ | $a$ | $\bar T$ (exact $\mathbb{E}[T]$) | $\bar J$ (sandwich $[\text{lo}, \text{hi}]$) | $\bar V$ (exact $\mathbb{E}[V]$) | Rel. err. $\bar V$ | Top-1 / Top-10 share of $\sum V$ | $\bar r$ | $\bar d_{\mathrm{TV}}$ | Rows $r > 1/2$ | Zero-`E` rows |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.5 | 9.0709 (9.0652) | 0.1142 ([0.1103, 0.1270]) | 13.2094 (13.1898) | +0.15% | 0.09% / 0.64% | 0.1529 | 0.2721 | 0 | 4,382 |
| 1 | 1.0 | 13.2017 (13.1898) | 0.0905 ([0.0758, 0.1331]) | 60.1995 (59.1124) | +1.84% | 1.65% / 6.06% | 0.2327 | 0.4903 | 119 | 4,139 |
| 2 | 1.5 | 24.2911 (24.6417) | 0.0672 ([0.0406, 0.1439]) | 581.3557 (720.1371) | −19.27% | 3.48% / 15.16% | 0.3332 | 0.6430 | 1,054 | 3,989 |
| 3 | 2.0 | 59.1825 (59.1124) | 0.0488 ([0.0169, 0.1605]) | 52,388.3584 (23,847.6639) | +119.68% | **74.96% / 84.06%** | 0.4265 | 0.7377 | 2,344 | 4,006 |

---

## Theorem 1 — Exact Counting-Statistics Invariance, Multiset Recovery, $(n-1)!$ Non-Identifiability, $S_n$ Extrema, and Higham Rounding Bound

Let $X_t$ be an irreducible irreversible unicyclic continuous-time Markov chain on $\{0, 1, \dots, n-1\}$ ($n \ge 1$) with directed transitions $j \to (j+1) \bmod n$ at rates $k_j = 1/h_j > 0$, so holding times $\tau_j \sim \mathrm{Exp}(k_j)$ are independent with mean $h_j$ and variance $h_j^2$. Let $T = \sum_{j=0}^{n-1} h_j$, $V = \sum_{j=0}^{n-1} h_j^2$, $p_m = \sum_{j=0}^{n-1} h_j^m$, and let $e_m(h) = \sum_{0 \le i_1 < \dots < i_m < n} h_{i_1}\cdots h_{i_m}$ ($e_0 = 1$) denote the elementary symmetric polynomials.

**(a) Stationary law, flux, and cycle-time cumulants.** Solving $\pi^T L = 0$ yields $k_{j-1}\pi_{j-1} = k_j\pi_j = J$ (indices mod $n$), hence $\pi_j = h_j/T$ and $J = 1/T$. The cycle completion time $T_{\mathrm{cyc}} = \sum_{j=0}^{n-1} \tau_j$ has Laplace transform $\mathcal{L}_{T_{\mathrm{cyc}}}(s) = \prod_{j=0}^{n-1}(1 + s h_j)^{-1}$ for $\mathrm{Re}(s) > -\min_j k_j$, and cumulants
$$
\kappa_m = \left.(-1)^m \frac{d^m}{ds^m}\ln\mathcal{L}_{T_{\mathrm{cyc}}}(s)\right|_{s=0} = (m-1)!\,p_m = (m-1)!\sum_{j=0}^{n-1} h_j^m \qquad (m \ge 1).
$$
In particular, $\kappa_1 = T$ and $\kappa_2 = V = \mathrm{Var}(T_{\mathrm{cyc}})$.

**(b) Tilted generator, SCGF, and exact multiset recovery.** Counting completed wraps across edge $(n-1) \to 0$ with counting field $\lambda$ gives the tilted generator $L(\lambda)$ obtained by replacing $L_{n-1,0} = k_{n-1}$ with $k_{n-1} e^\lambda$. Expanding $\det(\mu I - L(\lambda))$ along the last row yields
$$
\det(\mu I - L(\lambda)) = \prod_{j=0}^{n-1}(\mu + k_j) - e^\lambda \prod_{j=0}^{n-1} k_j = \left(\prod_{j=0}^{n-1} k_j\right)\!\left(\prod_{j=0}^{n-1}(1 + \mu h_j) - e^\lambda\right).
$$
At $\lambda = 0$, $\mu = 0$ is a simple dominant real eigenvalue of $L(0)$ (since $L$ is irreducible and $\left.\partial_\mu \prod(1+\mu h_j)\right|_{\mu=0} = e_1 = T > 0$). By the implicit function theorem, the scaled cumulant generating function (SCGF) $\mu(\lambda)$ satisfies near $\lambda = 0$:
$$
\sum_{m=1}^{n} e_m(h)\,\mu(\lambda)^m = e^\lambda - 1, \qquad \text{equivalently} \qquad \lambda(\mu) = \ln\!\left(1 + \sum_{m=1}^{n} e_m(h)\,\mu^m\right).
$$
Every steady-state counting cumulant $c_m = \mu^{(m)}(0)$ is therefore a symmetric rational function of $(h_0, \dots, h_{n-1})$, strictly invariant under all $\sigma \in S_n$. Expanding through order $\lambda^3$ and substituting Newton's identities ($2e_2 = T^2 - V$, $6e_3 = T^3 - 3TV + 2p_3$) yields:
$$
c_1 = \frac{1}{T} = J, \qquad c_2 = \frac{V}{T^3} \;\Longrightarrow\; F := \frac{c_2}{c_1} = \frac{V}{T^2} = r, \qquad c_3 = \frac{3V^2 - 2T p_3}{T^5}.
$$
*Converse (exact multiset recovery).* Because $\mu'(0) = 1/T > 0$, the first $n$ counting cumulants $(c_1, \dots, c_n)$ uniquely determine the truncated inverse series $\lambda(\mu) \bmod \mu^{n+1}$, hence $\exp(\lambda(\mu)) - 1 = \sum_{m=1}^{n} e_m(h)\mu^m \bmod \mu^{n+1}$, hence the monic polynomial $P(x) = \prod_{j=0}^{n-1}(x - h_j) = \sum_{m=0}^{n}(-1)^m e_m(h)x^{n-m}$ and the **unique unordered multiset** $\{h_0, \dots, h_{n-1}\}$ (equivalently recovered from $(\kappa_1, \dots, \kappa_n)$ via Newton's recursion $m e_m = \sum_{r=1}^{m}(-1)^{r-1} e_{m-r} p_r$).

*Exact $(n-1)!$ non-identifiability.* Modulo cyclic relabeling ($\mathbb{Z}_n$), all distinct cyclic orderings of the same multiset yield identical $\mu(\lambda)$, identical $\{c_m\}_{m \ge 1}$, and identical first-passage cycle-time distributions. When the $h_j$ are pairwise distinct (probability $1$ under continuous sampling in `PC-5040`), the free $\mathbb{Z}_n$-action leaves exactly $n!/n = (n-1)!$ indistinguishable directed cycles. For $n = 8$ (the 8-state Lowe–Thorneley cycle / `PC-5040`), the equivalence class has size **$7! = 5040$**.

**(c) Exact $S_n$ total-variation extrema.** Sort $\pi_{(0)} \le \pi_{(1)} \le \dots \le \pi_{(n-1)}$. For any $\sigma \in S_n$:
$$
\max_{\sigma \in S_n} d_{\mathrm{TV}}(\pi, \pi^\sigma) = \sum_{j=\lceil n/2 \rceil}^{n-1} \pi_{(j)} - \sum_{j=0}^{\lfloor n/2 \rfloor - 1} \pi_{(j)},
\qquad
\min_{\substack{\sigma \in S_n \\ d_{\mathrm{TV}}(\pi,\pi^\sigma) > 0}} d_{\mathrm{TV}}(\pi, \pi^\sigma) = \min_{\substack{0 \le j < n-1 \\ \pi_{(j+1)} > \pi_{(j)}}} \left(\pi_{(j+1)} - \pi_{(j)}\right).
$$
*Proof.* Using $|a - b| = 2\max(a,b) - (a+b)$, we have $d_{\mathrm{TV}}(\pi, \pi^\sigma) = \sum_{j=0}^{n-1}\max(\pi_j, \pi_{\sigma(j)}) - 1$. The sum picks $n$ elements from the doubled multiset $\{\pi_{(0)}, \pi_{(0)}, \dots, \pi_{(n-1)}, \pi_{(n-1)}\}$, so it is bounded above by the sum of the largest $n$ entries: $2\sum_{j=n/2}^{n-1}\pi_{(j)}$ for even $n$ and $\pi_{(m)} + 2\sum_{j=m+1}^{2m}\pi_{(j)}$ for odd $n = 2m+1$. Subtracting $1 = \sum_{j=0}^{n-1}\pi_{(j)}$ yields the upper bound, attained by the order-reversing bijection $\sigma(j) = n-1-j$ on sorted indices. For the minimum, let $\sigma$ satisfy $d_{\mathrm{TV}}(\pi, \pi^\sigma) > 0$, set $v = \min\{\pi_k : \pi_k \neq \pi_{\sigma(k)}\}$, and let $S = \{k : \pi_k < v\}$. Since $\pi_{\sigma(k)} = \pi_k$ on $S$ and $\sigma$ is a bijection on a finite set, $\sigma(S) = S$; thus for any $i$ with $\pi_i = v$ and $\pi_{\sigma(i)} \neq v$, we have $i \notin S$ and $\sigma(i) \notin S$, forcing $\pi_{\sigma(i)} > v = \pi_i$. Hence $d_{\mathrm{TV}}(\pi, \pi^\sigma) = \sum_{\pi_{\sigma(k)} > \pi_k}(\pi_{\sigma(k)} - \pi_k) \ge \pi_{\sigma(i)} - \pi_i \ge \pi_{(j^*+1)} - \pi_{(j^*)}$ where $j^* = \max\{k : \pi_{(k)} = v\}$, attained by the adjacent transposition swapping $j^*$ and $j^*+1$. $\square$

**(d) Exact reversal invariance and Higham IEEE-754 rounding bound (`E`).** In exact arithmetic $T = \sum_{j=0}^{n-1} h_j = \sum_{j=0}^{n-1} h_{n-1-j} = R$, so $E = |T - R| = 0$. In IEEE-754 binary64 round-to-nearest-even ($u = 2^{-53}$) with nonnegative $h_j > 0$, standard recursive summation obeys $|\hat T - T| \le \gamma_{n-1} T$ and $|\hat R - T| \le \gamma_{n-1} T$ where $\gamma_k = ku/(1 - ku)$, hence by the triangle inequality
$$
0 \le |\hat T - \hat R| \le 2\gamma_{n-1}\,T.
$$
For $n = 8$, $2\gamma_7 \approx 1.554312\times 10^{-15}$.

*Verification (`verify.py`):* Newton-identity polynomial roots exact `8/8` over $\mathbb{Q}$; 80-digit central-difference checks of $\mu(\lambda)$ match $c_1, c_2, c_3$ to `1.225e-46`, `6.280e-48`, `9.189e-26`; exhaustive $S_8$ (`40,320` permutations) matches both formulas identically over $\mathbb{Q}$; all `32,768` archived rows satisfy `E/T <= 5.722390e-16 <= 1.554312e-15`.

---

## Theorem 2 — Sharp Two-Sided $(r, d_{\mathrm{TV}})$ Envelope and Log-Normal Heavy-Tail Breakdown

Let $\pi = (\pi_0, \dots, \pi_{n-1})$ be any probability vector on $n$ states, let $r = V/T^2 = \sum_{j=0}^{n-1}\pi_j^2$ be the randomness parameter (inverse effective bottleneck count $n_{\mathrm{eff}} := 1/r$), and let $\sigma \in S_n$.

**(a) Sharp two-sided envelope.**
1. *Universal upper bound (all $n \ge 1$, all $\sigma \in S_n$):*
   $$
   \frac{1}{n} \le r \le 1, \qquad d_{\mathrm{TV}}(\pi, \pi^\sigma) \le \min\!\left(1,\, \sqrt{nr - 1}\right).
   $$
2. *Reversal lower bound (even $n = 2m$, $\sigma(j) = n-1-j$):*
   $$
   d_{\mathrm{TV}}(\pi, \pi^{\mathrm{rev}}) \ge \sqrt{\max(0,\, 2r - 1)}.
   $$
   In particular, whenever $n_{\mathrm{eff}} = 1/r < 2$ (dominated by fewer than two effective rate-limiting steps), $d_{\mathrm{TV}}(\pi, \pi^{\mathrm{rev}}) > 0$ strictly: a single-bottleneck cycle cannot be reversal-symmetric in stationary population.

*Proof.* Set $s_j = \pi_j + \pi_{\sigma(j)} \ge 0$ and $\delta_j = \pi_j - \pi_{\sigma(j)}$. Then $\sum_{j=0}^{n-1} s_j = 2$, $\sum_{j=0}^{n-1} |\delta_j| = 2\,d_{\mathrm{TV}}(\pi, \pi^\sigma)$, and using $a^2 + b^2 = \frac{1}{2}[(a+b)^2 + (a-b)^2]$:
$$
r = \frac{1}{2}\sum_{j=0}^{n-1}(\pi_j^2 + \pi_{\sigma(j)}^2) = \frac{1}{4}\sum_{j=0}^{n-1}(s_j^2 + \delta_j^2) \ge \frac{1}{4}\!\left(\frac{4}{n} + \frac{4\,d_{\mathrm{TV}}^2}{n}\right) = \frac{1 + d_{\mathrm{TV}}^2}{n},
$$
by Cauchy–Schwarz on each sum, proving $d_{\mathrm{TV}} \le \sqrt{nr - 1}$ (and $d_{\mathrm{TV}} \le 1$ is trivial). For even $n = 2m$ and $\sigma(j) = n-1-j$, pair $\{j, n-1-j\}$ for $j = 0, \dots, m-1$, writing $\tilde s_j = \pi_j + \pi_{n-1-j} \ge 0$ ($\sum_{j=0}^{m-1} \tilde s_j = 1$) and $\tilde \delta_j = \pi_j - \pi_{n-1-j}$ ($\sum_{j=0}^{m-1}|\tilde \delta_j| = d_{\mathrm{TV}}$). Using $\sum a_j^2 \le (\sum a_j)^2$ for $a_j \ge 0$:
$$
r = \frac{1}{2}\sum_{j=0}^{m-1}(\tilde s_j^2 + \tilde \delta_j^2) \le \frac{1}{2}\!\left(1 + d_{\mathrm{TV}}^2\right) \;\Longrightarrow\; d_{\mathrm{TV}}(\pi, \pi^{\mathrm{rev}}) \ge \sqrt{\max(0, 2r - 1)}.
$$
*Sharpness (even $n = 2m$):* For $r \in [1/n, 2/n]$, $\pi = (\frac{1+d}{n}^{\times m}, \frac{1-d}{n}^{\times m})$ yields $r = (1+d^2)/n$ and $d_{\mathrm{TV}} = d$. For $r \in [2/n, 1]$, placing $m$ zeros on the second half and varying the first $m$ entries from uniform $(1/m, \dots, 1/m)$ to $(1, 0, \dots, 0)$ keeps $d_{\mathrm{TV}} = 1$ throughout. For the lower bound, symmetric palindromes $\pi_j = \pi_{n-1-j}$ achieve $d_{\mathrm{TV}} = 0$ on all of $[1/n, 1/2]$, and $\pi = (\frac{1+d}{2}, 0, \dots, 0, \frac{1-d}{2})$ achieves $r = (1+d^2)/2$ and $d_{\mathrm{TV}} = d$ on all of $[1/2, 1]$. $\square$

*(Connection to the Barato–Seifert TUR.)* For finite driving affinity $\mathcal{A}$, the thermodynamic uncertainty relation constrains $\mathrm{Var}(N(t))/\mathbb{E}[N(t)]^2 \ge 2/(\mathcal{A}\,\mathbb{E}[N(t)])$; in the strictly irreversible limit ($\mathcal{A} \to \infty$), the unicyclic structural bound $F = c_2/c_1 = r \ge 1/n$ governs precision ($n = 8 \implies r \ge 1/8$).

**(b) Exact $\mathrm{LogNormal}(0, a^2)$ moments and throughput sandwich.** If $h_j = e^{a Z_j}$ i.i.d. ($Z_j \sim \mathcal{N}(0,1)$), then $\mathbb{E}[h^p] = e^{p^2 a^2 / 2}$, yielding:
$$
\mathbb{E}[T] = n e^{a^2/2},\qquad \mathrm{Var}(T) = n e^{a^2}(e^{a^2}-1),\qquad
\mathbb{E}[V] = n e^{2a^2},\qquad \mathrm{Var}(V) = n e^{4a^2}(e^{4a^2}-1),
$$
with single-draw coefficient of variation $\mathrm{CV}(V) = \sqrt{(e^{4a^2}-1)/n}$ and single-term excess kurtosis $\mathrm{Kurt}_{\mathrm{exc}}(h^2) = e^{16a^2} + 2e^{12a^2} + 3e^{8a^2} - 6$. Moreover, Jensen's inequality ($x \mapsto 1/x$ convex) and AM–GM ($T \ge n(\prod_j h_j)^{1/n}$) yield the exact throughput sandwich:
$$
\frac{1}{n} e^{-a^2/2} \;\le\; \mathbb{E}\!\left[\frac{1}{T}\right] \;\le\; \frac{1}{n} e^{a^2/(2n)}.
$$

| $a$ | $\mathbb{E}[T]$ | $\mathrm{SD}(T)$ | $\mathbb{E}[V]$ | $\mathrm{SD}(V)$ | $\mathrm{CV}(V)$ | Analytic $\mathrm{RSE}(\bar V_{8192})$ | Analytic $\mathrm{RSE}(\bar V_{2\mathrm{M}})$ | $N$ for 1% RSE | $\mathrm{Kurt}_{\mathrm{exc}}(h^2)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 9.0652 | 1.7081 | 13.1898 | $6.1128$ | 0.4634 | 0.51% | 0.03% | $2.15\times 10^3$ | $1.109\times 10^2$ |
| 1.0 | 13.1898 | 6.1128 | 59.1124 | $1.5301\times 10^2$ | 2.5884 | 2.86% | 0.18% | $6.70\times 10^4$ | $9.221\times 10^6$ |
| 1.5 | 24.6417 | 25.3818 | 720.1371 | $2.2918\times 10^4$ | 31.8239 | 35.16% | 2.20% | $1.01\times 10^7$ | $4.312\times 10^{15}$ |
| 2.0 | 59.1124 | 153.0061 | 23,847.6639 | $2.5134\times 10^7$ | 1,053.9277 | **1,164.44%** | **72.78%** | **$1.11\times 10^{10}$** | **$6.235\times 10^{27}$** |

*Verification (`verify.py`):* 18 exact extremal witnesses saturate both bounds to residual `0.000e+00` at 80 decimal digits; all `32,768` archived rows satisfy both bounds with `0` violations (`3,517` rows have $r > 1/2$, activating the lower bound strictly).

---

## Theorem 3 — Branched 8-Electron Lowe–Thorneley Network, Obligate $\mathrm{H}_2/\mathrm{N}_2$ Law, Degeneracy Breaking, and `PMC13398036` Eyring Gap

Consider the minimal 8-state Lowe–Thorneley catalytic cycle $E_0 \xrightarrow{k_0} E_1 \xrightarrow{k_1} E_2 \xrightarrow{k_2} E_3 \xrightarrow{k_3} E_4 \xrightarrow{k_4} E_5 \xrightarrow{k_5} E_6 \xrightarrow{k_6} E_7 \xrightarrow{k_7} E_0$ (each main-cycle edge delivers $1\,\mathrm{e}^-/\mathrm{H}^+$), where $E_4 \xrightarrow{k_4} E_5$ models reductive elimination of **one obligate $\mathrm{H}_2$** coupled to $\mathrm{N}_2$ binding ($k_4 = k_4^0 p_{\mathrm{N}_2}$), augmented by the three canonical unproductive $\mathrm{H}_2$-evolution leaks $E_2 \xrightarrow{\gamma_2} E_0$, $E_3 \xrightarrow{\gamma_3} E_1$, $E_4 \xrightarrow{\gamma_4} E_2$ (each liberating $1\,\mathrm{H}_2$ and returning two states upstream).

**(a) Exact steady-state solution and obligate stoichiometry.** Define $r_j := \gamma_j / k_j$ ($j = 2, 3, 4$), $A := 1 + r_4$, $B := (1 + r_3)A$, $C := (1 + r_2)B$. Setting the normalized productive flux $J_{\mathrm{N}_2} = 1$, Kirchhoff balance at nodes $7,6,5,4,3,2,1,0$ yields the exact relative fluxes $f_i := k_i \pi_i / J_{\mathrm{N}_2}$:
$$
f_4 = f_5 = f_6 = f_7 = 1,\qquad f_3 = A,\qquad f_2 = B,\qquad f_1 = C - r_4,\qquad f_0 = 1 + r_2 B.
$$
Check node $0$: inflow $f_7 + r_2 f_2 = 1 + r_2 B = f_0$. Check node $1$: inflow $f_0 + r_3 f_3 = 1 + r_2 B + r_3 A = 1 + (r_2 + r_2 r_3 + r_3)A = (1+r_2)(1+r_3)A - r_4 = C - r_4 = f_1$. Hence the exact steady-state turnover flux and $\mathrm{H}_2/\mathrm{N}_2$ stoichiometry are:
$$
J_{\mathrm{N}_2} = \left(\sum_{i=0}^{7} \frac{f_i}{k_i}\right)^{-1},
\qquad
R_{\mathrm{H}_2/\mathrm{N}_2} := \frac{J_{\mathrm{N}_2} + \sum_{j=2}^{4} \gamma_j \pi_j}{J_{\mathrm{N}_2}} = (1 + r_2)(1 + r_3)(1 + r_4) \;\ge\; 1.
$$
Electron conservation holds identically: $J_e := \sum_{i=0}^{7} k_i \pi_i = 8 J_{\mathrm{N}_2} + 2 J_{\mathrm{H}_2}^{\mathrm{leak}} = 6 J_{\mathrm{N}_2} + 2 J_{\mathrm{H}_2}^{\mathrm{tot}}$, matching $\mathrm{N}_2 + 8\mathrm{H}^+ + 8\mathrm{e}^- \to 2\mathrm{NH}_3 + \mathrm{H}_2$ when $\gamma_2 = \gamma_3 = \gamma_4 = 0$ ($R = 1$).

**(b) Exact hyperbolic $p_{\mathrm{N}_2}$ law and partial degeneracy breaking.** Substituting $k_4 = k_4^0 p_{\mathrm{N}_2}$ yields
$$
R_{\mathrm{H}_2/\mathrm{N}_2}(p_{\mathrm{N}_2}) = \underbrace{\left(1 + \frac{\gamma_2}{k_2}\right)\!\left(1 + \frac{\gamma_3}{k_3}\right)}_{A_\infty \ge 1} + \frac{A_\infty\,\gamma_4 / k_4^0}{p_{\mathrm{N}_2}},
$$
so the intercept/slope ratio uniquely identifies $\gamma_4 / k_4^0$, while $R_{\mathrm{H}_2/\mathrm{N}_2}$ remains **invariant** under all $5! = 120$ permutations and arbitrary rescalings of the non-branching rates $(k_0, k_1, k_5, k_6, k_7)$. Moreover, because $f_5 = f_6 = f_7 = 1 < f_0 < f_1$ (for $\gamma_2, \gamma_3 > 0$), all $3! = 6$ permutations of $(k_5, k_6, k_7)$ preserve **both** $R_{\mathrm{H}_2/\mathrm{N}_2}$ and $J_{\mathrm{N}_2}$, whereas exchanging $\{k_0, k_1\}$ with $\{k_5, k_6, k_7\}$ preserves $R_{\mathrm{H}_2/\mathrm{N}_2}$ while altering $J_{\mathrm{N}_2}$ ($5 \times 4 = 20$ distinct values for generic rates).

**(c) Exact Eyring ceiling vs. `PMC13398036` (Dance, *ChemBioChem* 2026).** For any irreversible unicyclic cycle with rate constants $k_j = \frac{k_B T}{h} e^{-\beta \Delta G_j^\ddagger}$ and observed flux $J_{\mathrm{obs}} = (\sum_{j=0}^{n-1} k_j^{-1})^{-1}$, if $m \ge 1$ steps attain the maximal barrier $\Delta G_{\max}^\ddagger$, then $J_{\mathrm{obs}}^{-1} \ge m \frac{h}{k_B T} e^{\beta \Delta G_{\max}^\ddagger}$, giving
$$
\Delta G_{\max}^\ddagger \;\le\; k_B T \ln\!\left(\frac{k_B T}{h\,m\,J_{\mathrm{obs}}}\right).
$$
Using exact CODATA-2022 constants ($k_B = 1.380649\times 10^{-23}\,\mathrm{J\,K}^{-1}$, $h = 6.62607015\times 10^{-34}\,\mathrm{J\,s}$, $N_A = 6.02214076\times 10^{23}\,\mathrm{mol}^{-1}$, $1\,\mathrm{kcal} = 4184\,\mathrm{J}$, $RT_{298.15} = 0.592485\,\mathrm{kcal/mol}$):

| Observable / Step (`PMC13398036`, Sec. 7.3) | Reported barrier (kcal/mol) | $k_{\mathrm{Eyring}}(298.15\,\mathrm{K})$ ($\mathrm{s}^{-1}$) | Excess over $1\,\mathrm{s}^{-1}$ ceiling ($17.4532$) | Excess over $0.5\,\mathrm{s}^{-1}$ ceiling ($17.8638$) | Suppression vs. $1\,\mathrm{s}^{-1}$ |
|---|---:|---:|---:|---:|---:|
| Experimental $\mathrm{NH}_3$ rate ($\sim 1\,\mathrm{s}^{-1}$; $T = 303.15\,\mathrm{K}$: $17.7559$) | $\approx 18$ (quoted) | $1.00$ | $0$ | — | $1$ |
| $m = 2$ equal bottlenecks at $1\,\mathrm{s}^{-1}$ ($298.15\,\mathrm{K}$) | — | $2.00$ each | $-0.4107$ | — | — |
| $\mathrm{N}_2$ capture (`pre-capture -> Fe2-brNH-NH-Fe6`) | $26\text{–}29$ | $5.434\times 10^{-7}$ to $3.436\times 10^{-9}$ | $+8.55\text{ to }+11.55$ | $+8.14\text{ to }+11.14$ | $1.84\times 10^6$ to $2.91\times 10^8$ |
| N–N cleavage (`S2BH-Fe2-brNH-NH2-Fe6H -> S2BH-Fe2-brNH-Fe6NH3`) | $32\text{–}36$ | $2.173\times 10^{-11}$ to $2.541\times 10^{-14}$ | $+14.55\text{ to }+18.55$ | $+14.14\text{ to }+18.14$ | $4.60\times 10^{10}$ to $3.94\times 10^{13}$ |

Even if the `~4 kcal/mol` H-atom tunneling lowering estimated by Dance (Sec. 6.6) for a *different* step (`Fe2-brNH2-Fe6H -> Fe6NH3`) also acted on N–N cleavage, a **`10.1–14.5 kcal/mol` discrepancy** ($> 10^7\times$ in rate) would remain; moreover, including translational association entropy $T\Delta S_{\mathrm{N}_2} \approx -4\text{ to }-6\,\mathrm{kcal/mol}$ (Sec. 6.5) *increases* the free-energy barrier $\Delta G^\ddagger = \Delta H^\ddagger - T\Delta S^\ddagger$ for $\mathrm{N}_2$ capture.

*Verification (`verify.py`):* Exact `Fraction` linear-system check confirms $R = 322/143$, electron conservation, $120/120$ permutation invariance of $R$, `20` distinct $J_{\mathrm{N}_2}$ values, and the hyperbolic $p_{\mathrm{N}_2}$ law with zero residual.

---

## Theorem 4 — Kozuch–Shaik Reversible Flux Identity, $n$-Independent Uncertainty Bound, and `PC-5040` $\leftrightarrow$ Eyring Dictionary

Consider any driven reversible unicyclic $n$-state cycle with intermediate free energies $G_i$, symmetric transition-state free energies $G^\ddagger_k$ on edge $(k, k+1)$, and step driving affinities $\Delta\mu_k$ summing to $\mathcal{A} = \sum_{k=0}^{n-1}\Delta\mu_k > 0$, so $k_k^+ = \nu e^{-\beta(G^\ddagger_k - G_k - \Delta\mu_k)}$ and $k_k^- = \nu e^{-\beta(G^\ddagger_k - G_{k+1})}$.

**(a) Exact Kozuch–Shaik formula and $n$-independent uncertainty bound.** By Kirchhoff's Matrix-Tree theorem, each spanning tree $\mathcal{T}_{i,k}$ rooted at state $i$ omits exactly one edge $(k, k+1)$, taking forward edges along $(k+1 \to \dots \to i)$ and backward edges along $(k \to \dots \to i)$. Dividing each tree weight by $\Pi_+ = \prod_{m=0}^{n-1} k_m^+$, all intermediate energies $G_k$ along the backward arc telescope and cancel, yielding:
$$
\frac{w(\mathcal{T}_{i,k})}{\Pi_+} = \nu^{-1}\exp\!\left(\beta\big(G^\ddagger_k - G_i - M_{i,k}\big)\right),
\qquad M_{i,k} := \sum_{s=0}^{(k-i)\bmod n} \Delta\mu_{(i+s)\bmod n},
$$
and therefore the exact steady-state turnover flux
$$
J = \frac{\nu\left(1 - e^{-\beta\mathcal{A}}\right)}{\sum_{i=0}^{n-1}\sum_{k=0}^{n-1}\exp\!\left(\beta(G^\ddagger_k - G_i - M_{i,k})\right)}.
$$
Consequently, if every species and transition-state energy carries bounded error $|\hat G_i - G_i| \le \delta$ and $|\hat G^\ddagger_k - G^\ddagger_k| \le \delta$ (at fixed $\Delta\mu_k$), **every single term** in the denominator shifts by a factor inside $[e^{-2\beta\delta}, e^{+2\beta\delta}]$, giving the **sharp, $n$-independent bound**
$$
e^{-2\beta\delta} \;\le\; \frac{\hat J}{J} \;\le\; e^{+2\beta\delta},
$$
strictly attained when all wells shift by $\mp \delta$ and all transition states shift by $\pm \delta$. Moreover, keeping only the maximal term in the denominator gives the exact energetic-span ceiling $\delta E := \max_{i,k}(G^\ddagger_k - G_i - M_{i,k}) \le k_B T \ln\!\big(\nu(1-e^{-\beta\mathcal{A}})/J\big)$.

**(b) Pathway selectivity, Gaussian bias, and `PC-5040` dictionary ($T = 298.15\,\mathrm{K}$).**
- *10:1 Boltzmann selectivity:* $f_A = (1 + e^{-\beta\Delta\Delta G^\ddagger})^{-1} \ge 10/11 \iff \Delta\Delta G^\ddagger \ge k_B T \ln 10 = \mathbf{1.3642\,\mathrm{kcal/mol}}$.
- *Deterministic rank preservation:* requires $\Delta\Delta G^\ddagger > 2\delta$ (at chemical accuracy $\delta = 1.0\,\mathrm{kcal/mol}$, pathways within $2\,\mathrm{kcal/mol}$ cannot be deterministically ranked).
- *Single-rate accuracy tolerances:* factor of $2$ requires $|\delta_{\Delta G^\ddagger}| \le k_B T \ln 2 = \mathbf{0.4107\,\mathrm{kcal/mol}}$; $10\%$ requires $\le k_B T \ln 1.1 = \mathbf{0.0565\,\mathrm{kcal/mol}}$.
- *Chemical accuracy $\delta = 1.0\,\mathrm{kcal/mol}$:* $e^{2\beta\delta} = \mathbf{29.2422}$ (per-rate range $[0.0342, 29.24]$; ratio range spanning $855\times$).
- *Gaussian error $\hat\Delta G^\ddagger - \Delta G^\ddagger \sim \mathcal{N}(0, \sigma^2)$:* rank-flip probability is $\Phi(-\Delta\Delta G^\ddagger / (\sqrt{2}\sigma))$, and the induced log-normal rate bias is $\mathbb{E}[\hat k / k] = e^{+\beta^2\sigma^2/2}$ (`4.1551×` at $\sigma = 1.0\,\mathrm{kcal/mol}$). At the 10:1 selectivity gap $\Delta\Delta G^\ddagger = 1.3642\,\mathrm{kcal/mol}$, the rank-flip probability is **22.1%** at $\sigma = 1.255\,\mathrm{kcal/mol}$, **16.7%** at $\sigma = 1.0\,\mathrm{kcal/mol}$, **5.2%** at $\sigma = 0.5925\,\mathrm{kcal/mol}$, and **0.11%** at $\sigma = 0.3138\,\mathrm{kcal/mol}$.
- *Exact dictionary to `PC-5040` and `arXiv:2601.04621v2`:* The `PC-5040` holding times $h_j = e^{a Z_j}$ are literally Eyring lifetimes under Gaussian barrier uncertainty $\sigma_G = a k_B T$:
  - $a = 0.5 \iff \sigma_G = \mathbf{0.2962\,\mathrm{kcal/mol}}$ (near `Zhai2026` consensus LLDUC `±0.0005 Ha = ±0.3138 kcal/mol`, reported `±0.31`).
  - $a = 1.0 \iff \sigma_G = \mathbf{0.5925\,\mathrm{kcal/mol}}$.
  - $a = 1.5 \iff \sigma_G = \mathbf{0.8887\,\mathrm{kcal/mol}}$ (just below `1 kcal/mol` chemical accuracy).
  - $a = 2.0 \iff \sigma_G = \mathbf{1.1850\,\mathrm{kcal/mol}}$ (near `Zhai2026` conservative LLDUC `±0.0020 Ha = ±1.2550 kcal/mol`, reported `±1.25`, and `BS7-C` `±0.0021 Ha = ±1.3178 kcal/mol`, reported `±1.29` [likely pre-rounding]).
  - `Zhai2026` (404o, 277e) low-lying `UCCSD` gap `~1.6 kcal/mol` lies below `2 × 1.25 = 2.5 kcal/mol`, and `UCCSD` ordering uncertainty `~5 kcal/mol` corresponds to $e^{5\beta} = \mathbf{4{,}624.1}$ (a **7.33-decade** multiplicative rate band!).
  - From the `Zhai2026` post-Q Table (`BS7-C = -22140.410812 Ha`, `BS8-E = -22140.411097 Ha`, `BS8-F = -22140.409875 Ha`), the predicted gaps relative to `BS8-E` are `+0.1788 kcal/mol` (`BS7-C`) and `+0.7668 kcal/mol` (`BS8-F`), both inside the `±1.25 kcal/mol` uncertainty band.

*Verification (`verify.py`):* Exact Kozuch–Shaik formula matches 80-digit Gaussian elimination on an $n = 8$ driven reversible cycle to relative error `1.228e-78`, and extremal $\pm 1.0\,\mathrm{kcal/mol}$ shifts saturate $e^{\pm 2\beta\delta}$ to $< 10^{-70}$.

---

## Theorem 5 — Exact $C_{3v}$ vs. $C_3$ Burnside Counting and Bipartite Heisenberg Bias for FeMo-co $E_0$

**(a) Exact Burnside count of `BS1`–`BS10` (subtle $C_3$ vs. $C_{3v}$ note in `arXiv:2601.04621v2`).** On the seven Fe sites labeled $1, \dots, 7$ (with $C_3$ axis through Fe1–Mo generating $(2,3,4)(5,6,7)$, and axial inter-cubane pairs $(2,6), (3,7), (4,5)$ as in `Zhai2026` Table `tab:sm-heis-j`), choosing 3 minority-spin ($\beta$) Fe sites yields $\binom{7}{3} = 35$ broken-symmetry spin isomers.
- Under pure $C_3$ rotational symmetry ($|C_3| = 3$), each nontrivial rotation fixes only the two 3-cycles $\{2,3,4\}$ and $\{5,6,7\}$, so Burnside's lemma gives $\frac{1}{3}(35 + 2 + 2) = \mathbf{13}$ orbits (sizes `[1, 1, 3×11]`), keeping chiral pairs inside `BS5`, `BS8`, and `BS10` unmerged (e.g., `BS8-236` vs. `BS8-237`).
- Adding the three $C_{3v}$ mirror planes containing $(1,4,5)$, $(1,2,6)$, and $(1,3,7)$ (e.g., $\sigma_v = (2,3)(6,7)$ fixes $\{1,4,5\}$ and pairs $\{2,3\}, \{6,7\}$), each reflection fixes $1 + 3 \times 2 = 7$ subsets of size 3. Burnside's lemma yields $\frac{1}{6}(35 + 2\cdot 2 + 3\cdot 7) = \frac{60}{6} = \mathbf{10}$ orbits with sizes **`[1, 1, 3, 3, 3, 3, 3, 6, 6, 6]`**, matching `BS1`–`BS10` in `Zhai2026` Table `tab:sm-bs-naming` exactly.

Thus, the main-text phrase *"3-fold symmetry through the Fe1-Mo axis"* in `arXiv:2601.04621v2` implicitly includes the three $\sigma_v$ reflections of **$C_{3v}$**. Furthermore, fixing $M_S$ with 4 $\alpha$-Fe, 3 $\beta$-Fe, 4 $\mathrm{Fe}^{3+}$, and 3 $\mathrm{Fe}^{2+}$ yields $\binom{4}{2}\binom{3}{1} = 18$ localized charge assignments per spin isomer; placing one extra $d$-electron into any of 5 $d$-orbitals on each of the 3 $\mathrm{Fe}^{2+}$ sites yields $35 \times 18 \times 5^3 = \mathbf{78{,}750}$ localized initial UHF configurations, reproducing `Zhai2026` verbatim.

**(b) Exact bipartite Heisenberg broken-symmetry energy bias vs. Landé tower gap.** For any uniform bipartite antiferromagnetic Heisenberg Hamiltonian $\hat H = J\,\hat{\mathbf S}_A \cdot \hat{\mathbf S}_B$ ($J > 0$) with total sublattice spins $S_A, S_B$, the exact eigenenergies are $E(S) = \frac{J}{2}[S(S+1) - S_A(S_A+1) - S_B(S_B+1)]$ with ground-state spin $S_0 = |S_A - S_B|$. The collinear broken-symmetry product state $|S_A, +S_A\rangle|S_B, -S_B\rangle$ has variational expectation $E_{\mathrm{BS}} = -J S_A S_B$, yielding:
$$
E_{\mathrm{BS}} - E_0 = J\,\min(S_A, S_B), \qquad \Delta_{\text{Landé}} := E(S_0 + 1) - E(S_0) = J\,(S_0 + 1).
$$
- For the mixed-valence $\mathrm{Fe}^{3+}$–$\mathrm{Fe}^{2+}$ dimer ($S_1 = 5/2, S_2 = 2 \implies S_0 = 1/2$): $E_{\mathrm{BS}} - E_0 = \mathbf{2J}$ and $\Delta_{\text{Landé}} = \mathbf{\frac{3}{2}J}$.
- For the uniform bipartite limit of the `Zhai2026` toy $\mathrm{Fe}_7\mathrm{Mo}$ model (7 Fe with $S=2$, 1 Mo with $S=1/2$, partitioned as $S_A = 4\cdot 2 = 8$, $S_B = 3\cdot 2 + 1/2 = 13/2 \implies S_0 = 3/2$): $E_{\mathrm{BS}} - E_0 = \mathbf{\frac{13}{2}J}$ and $\Delta_{\text{Landé}} = \mathbf{\frac{5}{2}J}$.

---

## 6. Repaired Solver (`data/solve_fixed.cpp.gz`) and Slurm CPU Convergence Audit

The repaired C++17 solver (`data/solve_fixed.cpp.gz`, compiled with `g++ 14.3.0 -O3 -std=c++17 -Wall -Wextra -fopenmp`) was executed on a dedicated Slurm interactive CPU compute node (single task, 32 OpenMP threads; full summary in `data/fixed_summary.json`):

1. **Compiler-flag replay test of `archive/solve.cpp`:** Recompiling the original source reproduces columns **`A, B, C, D, F` identically (`4/4` tasks, `32,768/32,768` rows, `max_abs = 0.0`)**. Only column `E = |T - R|` differs on **`4,494 / 32,768` rows** (`844, 1207, 1214, 1229` for `t = 0..3`; max `|E_arch - E_repl|` = `3.553e-15`, `1.421e-14`, `2.842e-14`, `1.137e-13`, all within Higham's `2*gamma_7 * T`). This directly demonstrates empirically that column `E` is non-reproducible IEEE-754 non-associativity noise across compiler/code-gen builds.
2. **Neumaier summation, `setprecision(17)`, and CLI guards:** `solve_fixed.cpp` rejects invalid CLI inputs (`id != 5040`, `task > 3`, missing args, non-numeric args; `4/4` negative tests rejected), achieves **`32,768 / 32,768`** exact zero reversal discrepancy (`exact_rev_zero_neumaier = 8192` per task; `max_neumaier_err_rel = 1.110e-16`), and cuts `max |J * T - 1|` from `5.396e-11` to **`1.109e-16`** (~$4.87\times 10^5\times$ tighter).
3. **Full `7! = 5040` permutation & `S_8` (`40,320`) audit (`N = 8,192` per task):** All `5,039` non-identity origin-fixed cyclic orderings satisfy `max_perm_minus_rearr_viol = 0` on all `32,768` rows; exhaustive $S_8$ checks on `256` rows (`10.3M` permutations) confirm **Theorem 1(c)** (`max_s8_rearr_err <= 1.691e-16`, `max_s8_min_err = 0`). Crucially, the mean *minimum nonzero* $d_{\mathrm{TV}}$ over the `5,039` cyclic orderings is only `0.0030`–`0.0051` (two orders of magnitude smaller than $d_{\mathrm{TV}}(\pi, \pi^{\mathrm{rev}})$).
4. **Newton-identity ill-conditioning warning (64-bit mantissa):** Although Theorem 1(b) guarantees unique algebraic multiset recovery from $(\kappa_1, \dots, \kappa_8)$, evaluating $P(h_j)$ via Newton's identities in 80-bit `long double` suffers severe cancellation once $a \ge 0.5$: `max_newton_rel_first8192` reaches `0.234` ($a=0.5$), `0.849` ($a=1.0$), `0.979` ($a=1.5$), and **`1.000`** ($a=2.0$; total precision loss).
5. **Large-sample convergence (`10,780,672` total 8-state cycles across $N = 8{,}192$ to $2{,}097{,}152$):** Zero Theorem-2 envelope violations across all `10,780,672` draws (`0/10,780,672`) and `100%` exact zero Neumaier reversal residuals.

| $N$ per task | $a=0.5$: $\bar V$ (err) | $a=1.0$: $\bar V$ (err) | $a=1.5$: $\bar V$ (err) | $a=2.0$: $\bar V$ (err) | $a=2.0$ top-1 share | Envelope viols |
|---:|---:|---:|---:|---:|---:|---:|
| 8,192 | 13.21 (+0.15%) | 60.20 (+1.84%) | 581.36 (−19.27%) | 52,388.36 (+119.68%) | 74.96% | 0 |
| 65,536 | 13.22 (+0.20%) | 59.00 (−0.20%) | 658.31 (−8.59%) | 22,603.54 (−5.22%) | 21.72% | 0 |
| 524,288 | 13.21 (+0.12%) | 58.87 (−0.42%) | 736.27 (+2.24%) | 20,302.60 (−14.87%) | 3.02% | 0 |
| 2,097,152 | 13.19 (+0.02%) | 59.07 (−0.07%) | 732.71 (+1.75%) | 22,644.59 (−5.05%) | **3.74%** | 0 |

Even at $N = 2{,}097{,}152$ (`256×` the archived sample size), a single draw at $a = 2.0$ holds **3.74%** of the entire sum $\sum V$, and $\bar V$ remains **−5.05%** from the exact $\mathbb{E}[V] = 23{,}847.66$ — empirically confirming Theorem 2(b)'s heavy-tail breakdown ($N \approx 1.11 \times 10^{10}$ required for 1% RSE).
