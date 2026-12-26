# PC-5040 — Forensic Audit, Repaired Solver, and Exact Kinetic / Uncertainty Theorems for the 8-State Nitrogenase Markov-Cycle Benchmark

**Problem:** [PC-005040 · Catalytic reaction mechanism and intermediate energetics of nitrogenase dinitrogen reduction at the FeMo-cofactor](https://openrsi.foundation/openrsi-physics/#commons/p/PC-005040)

**Claim:** **`partial result`** — This submission does **not** perform ab initio electronic-structure or QM/MM calculations of FeMo-cofactor reaction intermediates ($E_1$–$E_8$), does **not** compute competing protonation/hydride/sulfide-binding barriers to chemical accuracy ($\sim 1\,\mathrm{kcal/mol}$), and does **not** resolve the catalytic mechanism of Mo-nitrogenase.

Instead, this repository delivers:
1. A **complete forensic audit** of the archived 32,768-row 8-state Markov-cycle identifiability benchmark (`archive/solve.cpp`, `archive/results_0..3.json.gz`), including byte-identical original replay, column-`F` ambiguity diagnosis, `setprecision(11)` truncation quantification, IEEE-754 rounding analysis of column `E`, and heavy-tail sampling collapse analysis at $a = 1.5, 2.0$.
2. **Five rigorously proved and verified theorems** (**Theorems 1–5** in [`proof.md`](proof.md)), certified with zero-dependency 80-digit `Decimal` and exact `Fraction` arithmetic in [`verify.py`](verify.py).
3. A **repaired C++17 solver** (`data/solve_fixed.cpp.gz`) with strict CLI/I/O validation, explicit `id == 5040` guard, `setprecision(17)`, Neumaier compensated summation, explicit variance separation, full `7! = 5040` inequivalent cyclic-permutation TV diagnostics, and Slurm CPU large-sample convergence runs (`N = 8,192` to `2,097,152`).
4. **Verbatim primary-source reconciliations** with Reiher et al. (`arXiv:1605.03590v2`), Zhai et al. (`arXiv:2601.04621v2`, including exact $C_{3v}$ vs. $C_3$ Burnside orbit counting), and Dance (*ChemBioChem* 2026, `PMC13398036`, quantifying the exact Eyring gap of reported DFT barriers).

## Summary of Key Findings

### Archive Audit (`32,768` rows across $a \in \{0.5, 1.0, 1.5, 2.0\}$)
- **Column-`F` ("dwell variance") ambiguity:** $V = \sum_{j=0}^{7} h_j^2$ equals the Markov cycle-time variance $\mathrm{Var}(T_{\mathrm{cyc}})$ for exponential holding times, **not** the empirical dwell variance $\mathrm{Var}_{\mathrm{pop}}(h) = V/8 - (T/8)^2$ (off by $V/\mathrm{Var}_{\mathrm{pop}}(h) = 64r/(8r-1) \ge 64/7 \approx 9.142857$; archived minimum `9.149383`).
- **`setprecision(11)` truncation:** Loses ~6 digits of binary64 precision (`max |C * B - 1| = 5.396428e-11`).
- **Column `E = |T - R|` is pure rounding noise:** `16,516 / 32,768` (`50.4%`) rows are exact `0`; all remaining entries satisfy Higham's forward-error bound (`max E/T = 5.722390e-16 <= 2*gamma_7 = 1.554312e-15`).
- **Heavy-tail sampling collapse at $a = 2.0$:** Exact $\mathbb{E}[V] = 8e^8 = 23{,}847.66$, while the archived sample mean is `52,388.36` (**+119.7%** error); a **single row** accounts for **74.96%** of $\sum V$, the top 10 rows account for **84.06%**, and the empirical RSE (`0.750`) underestimates the true analytic RSE (`11.644`, requiring $N \approx 1.11 \times 10^{10}$ draws for 1% RSE) by **15.5×**.

### Theorems 1–5 (details and full proofs in [`proof.md`](proof.md))
- **Theorem 1:** Exact tilted-generator SCGF $\sum_{m=1}^{n} e_m(h)\mu(\lambda)^m = e^\lambda - 1$, explicit $c_1, c_2, c_3$ and Fano factor $c_2/c_1 = V/T^2 = r$, unique multiset recovery via Taylor inversion / Newton's identities, sharp $(n-1)!$ (`7! = 5040` for $n=8$) cyclic non-identifiability, exact $S_n$ TV extrema, and Higham IEEE-754 rounding bound $0 \le |\hat T - \hat R| \le 2\gamma_{n-1} T$.
- **Theorem 2:** Sharp two-sided envelope $\sqrt{\max(0, 2r-1)} \le d_{\mathrm{TV}}(\pi, \pi^{\mathrm{rev}}) \le \min(1, \sqrt{nr-1})$ (`0` violations across all 32,768 archived rows; `3,517` rows activate the lower bound strictly; 18 extremal witnesses residual `0.000e+00` at 80 digits), plus exact $\mathrm{LogNormal}(0, a^2)$ moments and throughput sandwich $\frac{1}{n}e^{-a^2/2} \le \mathbb{E}[1/T] \le \frac{1}{n}e^{a^2/(2n)}$.
- **Theorem 3:** Exact branched 8-state Lowe–Thorneley solution $R_{\mathrm{H}_2/\mathrm{N}_2} = (1+\gamma_2/k_2)(1+\gamma_3/k_3)(1+\gamma_4/k_4) \ge 1$ with exact electron conservation $J_e = 6J_{\mathrm{N}_2} + 2J_{\mathrm{H}_2}^{\mathrm{tot}}$, `120/120` permutation invariance of $R$ (`20` distinct $J_{\mathrm{N}_2}$), hyperbolic $p_{\mathrm{N}_2}$ law, and exact CODATA-2022 Eyring gaps for `PMC13398036` (`26–29` and `32–36 kcal/mol` vs. $17.4532\,\mathrm{kcal/mol}$ at $1\,\mathrm{s}^{-1}, 298.15\,\mathrm{K}$: suppression $1.84\times 10^6$ to $3.94\times 10^{13}\times$).
- **Theorem 4:** Exact Kozuch–Shaik reversible unicyclic flux identity (`1.228e-78` rel. err. at 80 digits), sharp $n$-independent bound $e^{-2\beta\delta} \le \hat J / J \le e^{+2\beta\delta}$ (`29.2422` at $\delta = 1\,\mathrm{kcal/mol}, 298.15\,\mathrm{K}$), Gaussian log-normal rate bias `4.1551×`, and exact `PC-5040` $\leftrightarrow$ `arXiv:2601.04621v2` uncertainty dictionary ($a = \beta\sigma_G$).
- **Theorem 5:** Exact Burnside counting on $\binom{7}{3}=35$ FeMo-co $E_0$ spin isomers: $C_3$ yields `13` orbits, whereas $C_{3v}$ yields **`10`** orbits `[1,1,3,3,3,3,3,6,6,6]` matching `BS1`–`BS10` in `arXiv:2601.04621v2` Table `tab:sm-bs-naming`; $35 \times \binom{4}{2}\binom{3}{1} \times 5^3 = 78{,}750$ UHF configs; exact bipartite Heisenberg bias $E_{\mathrm{BS}} - E_0 = J\min(S_A, S_B)$ vs. Landé gap $J(S_0+1)$.

## Verification & Reproduction

- **Original replay (`archive/solve.cpp`):** Recompiling on a Slurm interactive CPU node (`g++ 14.3.0 -O3`, 32 OpenMP threads) matches columns `A, B, C, D, F` identically across all `32,768` archived rows (`4/4` tasks); only column `E = |T - R|` differs on `4,494 / 32,768` rows (`844, 1207, 1214, 1229`), directly proving `E` is compiler-dependent IEEE-754 non-associativity noise.
- **Repaired solver (`data/solve_fixed.cpp.gz`):** Rejects bad CLI arguments (`4/4`), yields `32,768 / 32,768` exact zero Neumaier reversal residuals (`max_neumaier_err_rel = 1.110e-16`), cuts `max |J * T - 1|` from `5.396e-11` to `1.109e-16`, audits all `7! = 5040` cyclic permutations per row (`mean min nonzero d_TV = 0.0030–0.0051`) plus exhaustive `S_8` (`40,320`) checks on `256` rows, detects 80-bit Newton-identity catastrophic cancellation (`max_newton_rel = 0.234` at $a=0.5$ to `1.000` at $a=2.0$), and runs `10,780,672` total cycles (`N = 8,192` to `2,097,152`) with `0` Theorem-2 envelope violations (`a = 2.0` still `-5.05%` off $\mathbb{E}[V]$ at `2.1M` draws, top-1 row `3.74%`).

Run the zero-dependency verifier (requires only Python 3 standard library):
```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```
Output is deterministic and byte-identical to [`check_output.txt`](check_output.txt).

## Repository Layout

- `archive/` — Original `problem.json`, `README.md`, `solve.cpp`, and lossless `gzip -9 -n` copies of `results_0..3.json`. (Original Slurm submission script and logs are omitted to avoid publishing cluster account/path metadata.)
- `data/archive_manifest.json` — Raw and compressed SHA-256 digests for `archive/`.
- `data/fixed_summary.json` — Summary outputs from the Slurm CPU replay, `7! = 5040` permutation audit, and `N = 65,536..2,097,152` convergence checks.
- `data/literature_params.json` — Verbatim primary-source parameters and CODATA-2022 SI constants.
- `data/solve_fixed.cpp.gz` — Repaired C++17 solver (`gzip -9 -n`).
- `proof.md` — Complete proofs of Theorems 1–5 and forensic audit tables.
- `verify.py`, `verify.sh` — Self-contained zero-dependency verification suite.
- `summary.json`, `manifest.json`, `check_output.txt`, `log.md`, `trace/events.jsonl` — Canonical summary, SHA-256 manifest, reference output, run log, and redacted provenance trace.
