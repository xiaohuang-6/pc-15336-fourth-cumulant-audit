# PC-015336: Forensic Archive Audit, Exact Theorems, and Nonequilibrium Fourth-Cumulant Benchmarks

## Scope and Honest `partial result` Boundary

This work is a **partial result** toward **PC-015336** (*Nonequilibrium survival of the fourth proton factorial-cumulant dip*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-015336`). It does **not** solve the full open problem restated in `arXiv:2608.01957v2` Sec. 5: coupled $3+1\mathrm{D}$ conserved $(\epsilon, n, \pi)$ fluctuating hydrodynamics (or confluent four-point kinetic hierarchy beyond `arXiv:2604.14110v1`) with a realistic lattice-QCD regular pressure, 3D-Ising critical equation of state, inhomogeneous freeze-out hypersurface, resonance feed-down, and maximum-entropy particlization into proton counts.

Instead, this submission provides:

1. A complete forensic audit, full `36,864`-row bit-level PRNG replay, and portable ISO C++17 repair (`src/solve_fixed.cpp`) of the archived 4-shard sextic Model-A reference calculation (`archive/solve.cpp`, `archive/results_0..3.json.gz`), including a positivity-preserving, mass-conserving implicit Chang–Cooper 1D Fokker–Planck PDE solver.
2. **Theorem 1** — Exact equilibrium properties of the archived sextic potential: strict global uniform convexity (no barrier, no phase transition), exact $\mathbb{Z}_2$ parity, SymPy-derived tree + 1-loop saddle-point expansion for $\kappa_4$, Arb-certified sign-change cubic locus, pure-quartic finite-size scaling limit ($V_* = a^{-2} = 2500$), and fixed-potential Bakry–Émery spectral-gap / log-Sobolev upper bound (explicitly not used to claim lag under the time-dependent quench).
3. **Theorem 2** — Exact finite-sample bias and unbiased Fisher $k_4$ correction for the fourth-cumulant estimator across arbitrary distributions, exact Gaussian-null SNR audit over all `36,864` archived rows, zero-Monte-Carlo-noise Fokker–Planck decomposition isolating Monte Carlo noise, plug-in bias, Euler–Maruyama $O(\Delta t)$ discretization error, critical slowing down ($\Gamma_j$) versus a no-slowing-down control ($\Gamma_j \equiv 1$, $T_{\mathrm{eff}} = 30.72$), direct equilibrium lag ($|\kappa_4^{\mathrm{FP}} - \kappa_4^{\mathrm{eq}}|$, $|\langle z\rangle_{\mathrm{FP}} - \langle z\rangle_{\mathrm{eq}}|$, $D_{\mathrm{KL}}(\rho_{\mathrm{FP}}\|\rho_{\mathrm{eq}})$), and a $2 \times 2$ $(z(0), \text{field ramp})$ parity-breaking ablation.
4. **Theorem 3** — Exact Faà di Bruno continuous-to-discrete Poisson-mixture mapping from order-parameter cumulants $\kappa_k$ to proton factorial cumulants $C_k$, exact 2D non-diagonal relativistic HRG verification of `arXiv:2508.19237v2` `eq:hatH4` (contrasted with the raw-$\Delta H_3$ substitution error), and a controlled 1D cooling benchmark comparing exact Fokker–Planck evolution against the Mukherjee–Venugopalan–Yin (2015) `arXiv:1506.00645v2` tree-level and repaired sextic $O(\epsilon^2)$ cumulant ODE closures.
5. **Theorem 4** — Exact symbolic verification of the Schofield parametric 3D-Ising scaling EoS (`arXiv:2508.19237v2` Appendix A), exact closed-form parametric computation of the universal $g^{(4)}(x)$ dip-zero-peak curve, and a verified 16-item verbatim primary-source audit spanning `arXiv:1506.00645v2` Appendix A, `arXiv:2508.19237v2`, and `arXiv:2603.23635v1`.

All numerical claims are reproduced deterministically by `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (see `check_output.txt`) and guarded by 16 independent `--tamper` tests.

---

## 0. Forensic Audit and Portable Repair of the Archived Reference Model

The archived solver (`archive/solve.cpp`) evaluates a dimensionless 1D sextic potential with $b = 1$, $c = 0$:

$$U(z; a, b, c, h) = \frac{a}{2} z^2 - \frac{c}{3} z^3 + \frac{b}{4} z^4 + \frac{1}{6} z^6 - h z$$

on four volume shards $V_t = 32 \cdot 2^t \in \{32, 64, 128, 256\}$ ($t \in \{0,1,2,3\}$), each covering a $96 \times 96$ midpoint grid $x_p = (p + 1/2)/96$, $y_q = (q + 1/2)/96$ (`36,864` total rows), with:

$$a(x) = 0.02 + 0.3 (2x - 1)^2 \in [0.02, 0.32], \qquad h(x) = 0.22 (x - 1/2) \in [-0.11, +0.11].$$

### Model Scope, Modeling Choices, and Numerical/Statistical Issues Found

1. **Non-physical model class:** The archived column `extra` evolves the non-conserved 1D overdamped Langevin equation $dz_t = -U'(z_t, u_t)\,dt + \sqrt{2/V}\,dW_t$ (Model A) and reports the ordinary fourth cumulant $\kappa_4(z)$, with no baryon/energy conservation, no 3D-Ising EoS, no maximum-entropy particlization, and no conversion to discrete proton factorial cumulants $C_4$.
2. **Critical-slowing-down relaxation-rate factor (not a shrinking-ramp defect) and separate $(1 + t)$ volume-coupling modeling choice:** The loop executes `256` steps ($u_j = j/255$, $j = 0, \dots, 255$) with $a_j = a + 0.6(1-u_j)^2$, $h_j = h - 0.25(1-u_j)$, and
   $$\Delta t_j = \Gamma(a_j, y, t)\,\Delta\tau = \frac{0.12}{1 + (1 + t)\,y / (a_j + 0.05)}, \qquad \Delta\tau = 0.12, \qquad \Gamma(a_j, y, t) = \frac{1}{1 + (1 + t)\,y / (a_j + 0.05)} \in (0, 1].$$
   In overdamped Langevin dynamics, this is identically equivalent to keeping a **fixed ramp duration** $T_{\mathrm{ramp}} = 256 \times 0.12 = 30.72$ (step $\Delta\tau = 0.12$) while implementing **critical slowing down** through the relaxation-rate (mobility) factor $\Gamma_j$:
   $$dz = \Gamma_j\,\big(-U'(z; a_j, h_j)\big)\,d\tau + \sqrt{\frac{2\Gamma_j}{V}}\,dW_\tau,$$
   which preserves the fluctuation–dissipation relation (instantaneous stationary measure $\propto e^{-V U}$) at every step. The sum $T_{\mathrm{eff}}(x,y,t) = \sum_{j=0}^{255} \Delta t_j = \sum_{j=0}^{255} \Gamma_j\,\Delta\tau \in [1.904692, 30.412035]$ is therefore the **effective integrated relaxation time** $\int_0^{30.72}\Gamma(\tau)\,d\tau$, not a shrinking ramp duration; setting uniform $\Delta t = 0.12$ ($T_{\mathrm{eff}} = 30.72$, i.e. $\Gamma_j \equiv 1$) **switches critical slowing down off**. **Retraction (rev-2):** we retract our earlier characterization of $\Delta t_j$ as a "shrinking, volume-coupled quench duration" defect and retract calling the positive $V = 32$ fourth cumulant (`+8.856e-04`) "spurious" or a "shrinking-quench artifact". Separately, the explicit shard-index factor $(1 + t) = \log_2(V/16)$ inside $\Gamma_j$ couples the relaxation rate to the system volume $V = 32 \cdot 2^t$ (lowering $T_{\mathrm{eff}}$ at the slowest corner from `6.105413` at $V = 32$ to `1.904692` at $V = 256$), which we note strictly as a **modeling-choice question** (whether volume-dependent slowing down is intended across a finite-size scaling scan), not a bug.
3. **Dynamic $\mathbb{Z}_2$-parity breaking (field ramp as main cause, plus asymmetric IC and MC sampling noise):** Both the time-dependent field ramp $h_j = h - 0.25(1 - u_j)$ and the initial condition $z(0) = -0.55$ break the exact $x \mapsto 1 - x$ ($h \mapsto -h$) parity of the final potential. Across the archive, equilibrium $\kappa_4$ obeys parity to `1.000e-14` (`setprecision(11)` formatting floor), while dynamic `extra` shows a maximum parity difference `max_z2_ex = 1.002e-02` (at $V = 32$, $q_x = 24$, $q_y = 31$, $x = 0.25521$, $y = 0.32812$). Crucially, this quoted `1.002e-02` **includes $n = 512$ Monte Carlo sampling noise**: at that exact mirror pair, noise-free Chang–Cooper Fokker–Planck evolution yields `5.439e-03`, leaving a signed MC residual of `+4.581e-03` (`2.51 SE`, Gaussian-null difference $\mathrm{SE} = 1.827\times 10^{-3}$). At $V = 256$, the archive peak `3.510e-04` (at $q_x = 39$, $q_y = 0$) is almost entirely MC noise (noise-free FP gives `1.229e-05`, residual `+3.387e-04 = 3.77 SE`, $\mathrm{SE} = 8.989\times 10^{-5}$). Moreover, the noise-free $2 \times 2$ ablation in Theorem 2 establishes that the **field ramp is the main cause** of dynamic parity breaking: with the ramp on, $z(0) = 0$ produces essentially the same asymmetry as $z(0) = -0.55$ (`5.441e-03` vs. `5.439e-03` at the $V = 32$ archive peak; identical `12×12` grid maxima `5.637e-03` at $V = 32$ and `2.913e-04` at $V = 256$), whereas turning the ramp off at $z(0) = -0.55$ drops the asymmetry to `1.738e-05` at that point (and reduces the `12×12` grid maxima by `8.0×` at $V = 32$ and `4.8×` at $V = 256$).
4. **Severely under-sampled, biased plug-in estimator:** Using only `n = 512` trajectories and the biased plug-in estimator $m_4 - 3 m_2^2$ leaves **`36,864 / 36,864` (100.0%)** archived rows below Gaussian-null $\mathrm{SNR} = 5$ (maximum required $n_{\min} = 23{,}524{,}752$; median $n_{\min}$ by volume `[2703.6, 48974.9, 7591.8, 4457.9]`), causing `18,590 / 36,864` (`50.43%`) sign flips between `extra` and equilibrium $\kappa_4$.
5. **Uncentered moments, raw Binder cumulant, and hygiene issues:** Equilibrium `k4` uses uncentered moment subtraction (vulnerable to cancellation at large $V$); `Binder` records $1 - \langle z^4\rangle/(3\langle z^2\rangle^2)$, which differs from the centered kurtosis measure $1 - \mu_4/(3\mu_2^2)$ by up to `0.692644` because $\langle z\rangle \neq 0$; `solve.cpp` relies on non-portable `<bits/stdc++.h>`, unguarded `argv`, `using namespace std;`, undocumented `argc > 4` downsampling, dead `switch` cases for nine unrelated problems, and `setprecision(11)` output truncation.

### Bit-Level Replay and Portable Repair (`src/solve_fixed.cpp`)

Replaying `archive/solve.cpp`'s exact `std::mt19937_64` seed and `std::normal_distribution<double>` sequence across **all `36,864` rows** yields `replay_max_eq_diff = 4.960e-11` and `replay_max_ex_diff = 2.767e-13`, matching the `setprecision(11)` output precision floor.

The repaired ISO C++17 solver (`src/solve_fixed.cpp`) compiles cleanly under `-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror` with zero warnings and provides centered-moment log-shifted quadrature on $[-4, 4]$ with `4096` bins (17-digit output), both centered and raw Binder cumulants, a configurable Langevin mode (`archive` critical slowing down or `noCSD` uniform-step control) with Fisher's unbiased $k_4$ and Gaussian-null standard error, and an implicit backward-Euler Chang–Cooper 1D Fokker–Planck PDE solver with optional `[z0] [ramp_amp]` controls, exact mirror-symmetric `fp-grid` index rounding, and exact discrete relative entropy $D_{\mathrm{KL}}(\rho_{\mathrm{FP}}\|\rho_{\mathrm{eq}})$ (strict M-matrix: `fp_max_mass_err = 8.882e-15`, `fp_min_p = 0.000e+00`, `fp_max_edge_mass = 0.000e+00`). Across 12 extreme/interior points checked against 80-digit `mpmath` quadrature, `mpmath_max_rel_err = 1.346e-13`, and `solve_fixed` agrees with the archived equilibrium values to `4.959e-11` (`4.995e-12` on raw Binder).

---

## Theorem 1 (Strict Convexity, $\mathbb{Z}_2$ Parity, Saddle-Point Sign-Change Locus, Quartic Crossover, and Fixed-Potential Bakry–Émery Upper Bound)

**Statement.** Consider $U(z) = \frac{a}{2} z^2 + \frac{1}{4} z^4 + \frac{1}{6} z^6 - h z$ with $a > 0$ and $V > 0$, equipped with Gibbs density $\rho_{\mathrm{eq}}(z) \propto e^{-V U(z)}$ and overdamped Langevin dynamics $dz_t = -U'(z_t, t)\,dt + \sqrt{2/V}\,dW_t$.

1. **Global strict convexity & uniqueness.** $U''(z) = a + 3 z^2 + 5 z^4 \ge a > 0$ for all $z \in \mathbb{R}$. Hence $U$ admits a unique global minimizer $z_*(a, h)$ solving $a z_* + z_*^3 + z_*^5 = h$, with no double well, barrier, or phase transition. For `PC-015336`, $a(x) \ge 0.02 > 0$ everywhere.
2. **Exact $\mathbb{Z}_2$ parity.** Since $a(1 - x) = a(x)$ and $h(1 - x) = -h(x)$, $U(-z; 1 - x) = U(z; x)$, implying $\langle z \rangle$ is odd in $x - 1/2$ while $\chi = V\kappa_2$, $\kappa_4$, and both Binder cumulants are even.
3. **Tree and 1-loop saddle-point expansion.** Writing $g_k = U^{(k)}(z_*)$, the cumulant expansion of $\ln\int e^{-V(U(z)-U(z_*)) + t z}\,dz$ yields an exact vanishing $O(V^{-7/2})$ term and:
   $$\kappa_4(z) = \frac{3 g_3^2 - g_2 g_4}{g_2^5\,V^3} + \frac{1}{g_2^2\,V^4}\left(-\frac{g_6}{2 g_2^3} + \frac{11 g_3 g_5}{2 g_2^4} + \frac{7 g_4^2}{2 g_2^4} - \frac{59 g_3^2 g_4}{2 g_2^5} + \frac{24 g_3^4}{g_2^6}\right) + O(V^{-5}).$$
   For the sextic potential ($b=1, c=0$), the tree-level numerator simplifies identically to
   $$3 g_3^2 - g_2 g_4 = 900 z_*^6 + 510 z_*^4 + (90 - 60 a) z_*^2 - 6 a.$$
   Let $s = z_*^2 \ge 0$ and $P_a(s) = 900 s^3 + 510 s^2 + (90 - 60a) s - 6a$. For every $0 < a < 3/2$, $P_a(0) = -6a < 0$, $P_a'(s) > 0$ for all $s \ge 0$, and $P_a(s) \to +\infty$, so $P_a(s)$ has a **unique** positive root $s_0(a)$. Thus $V^3 \kappa_4^{(0)}$ exhibits a negative dip at $h = 0$ ($-6 / a^4$, equal to $-3.75 \times 10^7$ at $a = 0.02$), crosses zero once, reaches a positive peak, and decays as $36 / (125 z_*^{14})$ for $|z_*| \to \infty$.
4. **Certified quadrature truncation bound.** For any $L > 0$, convexity implies $U(z) \ge U(L) + U'(L)(z - L)$ for $z \ge L$. Taking $\tilde{U}(z) = \frac{a}{2} z^2 + \frac{1}{4} z^4 + \frac{1}{6} z^6 - |h| z$, the normalized two-tail mass satisfies
   $$\frac{\int_{|z|>L} e^{-V U(z)}\,dz}{\int_{\mathbb{R}} e^{-V U(z)}\,dz} \le \frac{2\,e^{-V \tilde{U}(L)}}{V \tilde{U}'(L)\,Z_{\mathrm{lb}}}, \qquad Z_{\mathrm{lb}} = 0.2\,\exp\!\left(-V \sup_{z \in [0, 0.2]} \tilde{U}(z)\right).$$
5. **Pure-quartic finite-size crossover.** Near $x = 1/2$ ($a = 0.02$), the dimensionless quartic coupling $6/(a^2 V) \gg 1$ for $V \le 256$; the Gaussian-to-quartic crossover volume is $V_* = a^{-2} = 2500$. In the pure-quartic limit ($a = h = 0$, omitting $z^6/6$), substituting $t = z^4/4$ gives exact Gamma-function values:
   $$V \kappa_4 = 1 - 12\left(\frac{\Gamma(3/4)}{\Gamma(1/4)}\right)^2 = -0.3708397431, \qquad B = 1 - \frac{\Gamma(1/4)^2}{12\,\Gamma(3/4)^2} = 0.2705201283.$$
6. **Fixed-potential Bakry–Émery spectral-gap and KL upper bound.** For a *fixed* (time-independent) potential $U(z)$ satisfying $U''(z) \ge a > 0$ globally, the Gibbs measure $\rho_{\mathrm{eq}}(z) \propto e^{-V U(z)}$ obeys a log-Sobolev inequality with constant $\rho_{\mathrm{LSI}} \ge V a$ (and Poincaré gap $\ge V a$). Along the fixed-potential Fokker–Planck equation $\partial_t \rho = \partial_z(U'\rho + V^{-1}\partial_z\rho)$, differentiating the relative entropy $D_{\mathrm{KL}}(\rho_t \| \rho_{\mathrm{eq}})$ gives $\frac{d}{dt} D_{\mathrm{KL}} = -V^{-1} I(\rho_t \| \rho_{\mathrm{eq}}) \le -2 a D_{\mathrm{KL}}$ (independent of $V$), so $D_{\mathrm{KL}}(\rho_T \| \rho_{\mathrm{eq}}) \le e^{-2 a T} D_{\mathrm{KL}}(\rho_0 \| \rho_{\mathrm{eq}})$. Because this is solely an *upper* bound for a fixed potential, it cannot lower-bound or prove any remaining distance from equilibrium, and it does not apply directly when $U(z, t)$ varies in time.

**Proof and verification.** Parts (1)–(2) follow directly by differentiating $U$ and substituting $z \mapsto -z$. Part (3) is verified symbolically in `SymPy` (`scripts/audit_and_prove.py`): the $O(u^2)$ tree term, vanishing $O(u^3)$ term, $O(u^4)$ 1-loop term, and sextic numerator all match identically. At $x = 95.5/96$, `tree_v3k4_x95 = 113.663388` and `loop_v4k4_x95 = -7346.328415`; against 80-digit `mpmath` integration on $V \in \{256, 1024, 4096, 16384\}$, the relative remainder drops to `1.591e-05` at $V = 16384$ with scaling ratio `15.7131` between $V = 4096$ and $V = 16384$ (matching asymptotic $O(V^{-2})$ ratio $16$). Arb interval bisection certifies `s_0(0.02) = 0.0013409990`, `s_0(0.17) = 0.0118636217`, `s_0(0.32) = 0.0231134134`, and the `PC-015336` tree-level zero crossing `x_+ = 0.5035566260`. For Part (4) at the worst-case edge $(V = 32, x = 95.5/96)$, `python-flint` certifies tail bounds `<1e-713` ($L = 2.5$) and `<1e-10409` ($L = 4.0$). Part (5) agrees with 80-digit `mpmath` quadrature of $e^{-z^4/4}$ to $< 10^{-30}$ and explains why `V^3 * k4_min` scales as `[-285.39, -1134.516, -4359.621, -16062.576]` (nearly $4\times$ per doubling of $V$, i.e., $\kappa_4 \propto V^{-1}$ rather than $V^{-3}$). For Part (6), **we explicitly withdraw our earlier statement that the Bakry–Émery factor $e^{-2\cdot 0.633128} \approx 0.282$ proves incomplete relaxation**: the inequality is only a relative-entropy *upper* bound derived for a *fixed* potential, so it cannot demonstrate that any nonzero distance from equilibrium remains and does not govern the time-dependent quench (where both $a_j$ and $h_j$ vary in time). We retain $\min_{x,y} \int_0^{30.72} \Gamma(\tau)\,a(\tau)\,d\tau = \min_{x,y} \int_0^{T_{\mathrm{eff}}} a(s)\,ds = 0.633128$ (at $V = 256, x = 47.5/96, y = 95.5/96, T_{\mathrm{eff}} = 1.904692$) purely as a descriptive schedule integral; actual relaxation lag is established directly in Theorem 2 by comparing the time-dependent Fokker–Planck distribution and cumulants with equilibrium. $\square$

---

## Theorem 2 (Exact Finite-Sample Bias/Variance of $\hat{\kappa}_4^{\mathrm{plug}}$ and Fokker–Planck Error Decomposition)

**Statement.** Let $X_1, \dots, X_n$ be i.i.d. draws from any distribution with finite fourth moment, sample mean $\bar{X}$, and central sample moments $m_r = n^{-1}\sum_{i=1}^n (X_i - \bar{X})^r$. Define the archived plug-in estimator $\hat{\kappa}_4^{\mathrm{plug}} = m_4 - 3 m_2^2$ and Fisher's $k$-statistic $k_4 = \frac{n^2}{(n-1)(n-2)(n-3)}[(n+1)m_4 - 3(n-1)m_2^2]$ ($n \ge 4$). Then:

$$\mathbb{E}\big[\hat{\kappa}_4^{\mathrm{plug}}\big] = \frac{(n - 1)(n^2 - 6n + 6)}{n^3}\,\kappa_4 - \frac{6(n - 1)}{n^2}\,\kappa_2^2,$$

$$\mathrm{Bias}\big[\hat{\kappa}_4^{\mathrm{plug}}\big] = -\frac{7n^2 - 12n + 6}{n^3}\,\kappa_4 - \frac{6(n - 1)}{n^2}\,\kappa_2^2, \qquad \mathbb{E}[k_4] = \kappa_4.$$

Under a Gaussian null ($\kappa_r = 0$ for $r \ge 3$), $\mathrm{Var}_G(k_4) = \frac{24 n(n+1)}{(n-1)(n-2)(n-3)}\,\kappa_2^4$.

**Proof and verification.** Expanding $m_4$ and $m_2^2$ in power sums $S_p = \sum_{i=1}^n X_i^p$ (without loss of generality assuming $\mu_1 = 0$, $\mu_2 = \kappa_2$, $\mu_3 = \kappa_3$, $\mu_4 = \kappa_4 + 3\kappa_2^2$) and summing over all set partitions of summation indices yields:
$$\mathbb{E}[m_4] = \frac{3(n-1)^2}{n^2}\kappa_2^2 + \frac{(n-1)(n^2 - 3n + 3)}{n^3}\kappa_4, \qquad \mathbb{E}[m_2^2] = \frac{(n-1)(n+1)}{n^2}\kappa_2^2 + \frac{(n-1)^2}{n^3}\kappa_4.$$
Taking $\mathbb{E}[m_4] - 3\mathbb{E}[m_2^2]$ and $\frac{n^2}{(n-1)(n-2)(n-3)}[(n+1)\mathbb{E}[m_4] - 3(n-1)\mathbb{E}[m_2^2]]$ gives the identities exactly (verified symbolically in `SymPy`). At $n = 512$, the plug-in coefficients are $c_4 = 0.98637386$ and $c_{22} = -1.169586 \times 10^{-2}$. Note that for Gaussian fluctuations $\kappa_4 = 0$ the bias scales as $-6\kappa_2^2/n = O(V^{-2}/n)$, dominating true $O(V^{-3})$ cumulants whenever $V \gtrsim n$.

To separate every error source in `archive/results_0..3.json.gz` without Monte Carlo noise — and to measure equilibrium lag directly rather than via a fixed-potential upper bound — we evaluate our implicit backward-Euler Chang–Cooper 1D Fokker–Planck PDE solver (`src/solve_fixed.cpp fp-grid`) on exact mirror-symmetric $12 \times 12$ grids (`qx = (ix * 95 + 5) // 11`, giving exact pairs `qx + qx' = 95`) at $V = 32$ and $V = 256$ (`nz = 320`, `L = 3.5`, `substeps = 2`), comparing the archived critical-slowing-down schedule (`archive`, mobility $\Gamma_j$) against a **no-slowing-down control** (`noCSD`, $\Gamma_j \equiv 1$, uniform $\Delta t = 0.12$, $T_{\mathrm{eff}} = 30.72$, which switches critical slowing down **off**):

| Quantity | $V = 32$ | $V = 256$ |
|---|---|---|
| RMSE: archived MC (`n=512`) vs FP (archive, $\Gamma_j$ on) | `9.087e-04` | `2.043e-05` |
| RMSE: FP (archive, $\Gamma_j$ on) vs equilibrium $\kappa_4$ | `4.059e-03` | `2.334e-04` |
| RMSE: FP (`noCSD`, $\Gamma_j \equiv 1$, slowing down off) vs equilibrium $\kappa_4$ | `1.619e-03` | `2.955e-04` |
| Max $|\kappa_4^{\mathrm{FP}} - \kappa_4^{\mathrm{eq}}|$ (archive / `noCSD`) | `9.071e-03` / `2.970e-03` | `6.341e-04` / `6.368e-04` |
| Max $|\langle z\rangle_{\mathrm{FP}} - \langle z\rangle_{\mathrm{eq}}|$ (archive, $\Gamma_j$ on) | `2.741e-01` | `5.458e-01` |
| $D_{\mathrm{KL}}(\rho_{\mathrm{FP}}\|\rho_{\mathrm{eq}})$ median / max (archive, nats) | `0.089972` / `0.401028` | `1.5233` / `8.015722` |
| $D_{\mathrm{KL}}(\rho_{\mathrm{FP}}\|\rho_{\mathrm{eq}})$ median / max (`noCSD`, nats) | `0.016592` / `0.033039` | `0.208499` / `1.42207` |
| Bias-corrected residual $z$-score mean / std | `0.0399` / `0.9663` | `0.1974` / `1.4415` |
| FP $\mathbb{Z}_2$ parity break in $\kappa_4$ (archive, $\Gamma_j$ on) | `5.637e-03` | `2.913e-04` |
| FP $\mathbb{Z}_2$ parity break in $\kappa_4$ (`noCSD`, $\Gamma_j \equiv 1$) | `4.187e-03` | `3.162e-04` |
| FP $\kappa_4$ range (archive, $\Gamma_j$ on) | `[-7.626e-03, +8.856e-04]` | `[-2.593e-04, +1.142e-04]` |
| FP $\kappa_4$ range (`noCSD`, $\Gamma_j \equiv 1$, slowing down off) | `[-7.654e-03, -1.744e-04]` | `[-2.810e-04, +1.169e-04]` |

**Direct equilibrium-lag comparison at the slowest corner** ($x = 47.5/96$, $y = 95.5/96$, $a = 0.020033$, $h = -0.001146$, verified under grid refinement from `nz=320, substeps=2` to `nz=640, substeps=4`):

| Quantity | $V = 32$ ($T_{\mathrm{eff}} = 6.105413$) | $V = 256$ ($T_{\mathrm{eff}} = 1.904692$) |
|---|---|---|
| Equilibrium $\langle z\rangle_{\mathrm{eq}}$ / $\kappa_4^{\mathrm{eq}}$ | `-3.740e-03` / `-8.709e-03` | `-1.048e-02` / `-9.574e-04` |
| FP $\langle z\rangle_{\mathrm{FP}}$ / $\kappa_4^{\mathrm{FP}}$ (`320, sub=2`) | `-2.573e-01` / `+4.965e-04` | `-3.857e-01` / `+2.352e-06` |
| FP $\kappa_4^{\mathrm{FP}}$ (`640, sub=4`) | `+4.948e-04` | `+2.024e-06` |
| Lag $|\kappa_4^{\mathrm{FP}} - \kappa_4^{\mathrm{eq}}|$ (`320, sub=2`) | **`9.206e-03`** (sign flip) | **`9.598e-04`** (sign flip) |
| Actual $D_{\mathrm{KL}}(\rho_{\mathrm{FP}}\|\rho_{\mathrm{eq}})$ (`320` / `640`) | **`0.343661`** / `0.343328` | **`2.875954`** / `2.858327` |
| Initial $D_{\mathrm{KL}}(\rho_0\|\rho_{\mathrm{eq}})$ | `3.735573` | `9.91237` |
| Fixed-potential BE ref. $e^{-2\int \Gamma a\,d\tau} D_{\mathrm{KL}}(\rho_0\|\rho_{\mathrm{eq}})$ | `0.078928` ($\int \Gamma a\,d\tau = 1.928562$) | `2.794151` ($\int \Gamma a\,d\tau = 0.633128$) |

At both volumes the time-dependent quench leaves substantial directly measured lag — `D_KL = 0.343661` (`4.35×` *larger* than the fixed-potential Bakry–Émery reference `0.078928`) at $V = 32$ and `D_KL = 2.875954` (exceeding `2.794151`) at $V = 256$, with $\kappa_4$ even flipped from negative to positive at both corners — illustrating concretely why the fixed-potential Bakry–Émery factor is neither a valid bound nor a proof of lag for a time-dependent quench.

**Noise-free $2 \times 2$ parity-breaking ablation** (archived critical-slowing-down schedule $\Gamma_j$, exact mirror-symmetric $12 \times 12$ grid, `nz = 320`, `substeps = 2`):

| Condition $(z(0), \mathrm{ramp})$ | $V = 32$ max $|\Delta_{\mathbb{Z}_2}\kappa_4|$ | $V = 32$ max $|\Delta_{\mathbb{Z}_2}\langle z\rangle|$ | $V = 32$ $\kappa_4$ max | $V = 256$ max $|\Delta_{\mathbb{Z}_2}\kappa_4|$ | $V = 256$ max $|\Delta_{\mathbb{Z}_2}\langle z\rangle|$ |
|---|---|---|---|---|---|
| `(-0.55, 0.25)` (archived) | **`5.637e-03`** | `5.055e-01` | `+8.856e-04` | **`2.913e-04`** | `7.658e-01` |
| `( 0.00, 0.25)` (ramp only) | **`5.637e-03`** | `4.877e-01` | `+8.281e-04` | **`2.913e-04`** | `6.513e-01` |
| `(-0.55, 0.00)` (IC only) | `7.020e-04` | `4.826e-02` | `-4.370e-04` | `6.023e-05` | `4.485e-01` |
| `( 0.00, 0.00)` (symmetric) | `5.898e-17` | `4.163e-16` | `-4.370e-04` | `4.770e-18` | `3.331e-16` |

This ablation demonstrates cleanly that the field ramp $h_j = h - 0.25(1 - u_j)$ is the **main cause** of dynamic parity breaking: with the ramp on, $z(0) = 0$ and $z(0) = -0.55$ yield identical grid-maximum $\kappa_4$ asymmetries (`5.637e-03` at $V = 32$, `2.913e-04` at $V = 256$), while disabling the ramp at $z(0) = -0.55$ cuts asymmetry by `8.0×` at $V = 32$ and `4.8×` at $V = 256$ (and the symmetric control hits machine zero `5.898e-17` / `4.770e-18`, enforced by a dedicated tamper test). At the exact archive `max_z2_ex = 1.002e-02` mirror pair ($V = 32, q_x = 24, q_y = 31$), noise-free FP yields `5.439e-03` (`5.441e-03` with $z(0)=0$, `1.738e-05` without ramp), leaving `+4.581e-03` (`2.51 SE`) of $n = 512$ MC sampling noise. At $V = 32$, all `9,216` equilibrium rows are negative (`max = -4.254e-04`), the `noCSD` run ($\Gamma_j \equiv 1$, critical slowing down switched off) stays negative (`max = -1.744e-04`), and the ramp-off runs with critical slowing down on stay negative (`max = -4.370e-04`), whereas the archived run with both critical slowing down ($\Gamma_j < 1$) and the field ramp on reaches a positive maximum **`+8.856e-04`** (`+8.281e-04` even from $z(0) = 0$). **Retraction (rev-2):** we do **not** classify `+8.856e-04` as "spurious" or a "shrinking-quench artifact" — it is a genuine dynamical outcome of the archived model's critical-slowing-down relaxation-rate factor $\Gamma_j$ together with the field ramp over the fixed ramp duration $256 \times 0.12 = 30.72$ (while the `noCSD` control merely measures what happens when slowing down is switched off; note at $V = 256$ both `archive` and `noCSD` reach positive maxima `+1.142e-04` / `+1.169e-04`). Whether $\Gamma_j$ should also carry the explicit shard-volume factor $(1 + t) = \log_2(V/16)$ remains a separate modeling-choice question (not a bug). Direct Euler–Maruyama validation at $(V=32, x=71.5/96, y=4.5/96)$ compares `fp_sub1_k4 = -5.47334e-03` and `fp_sub4_k4 = -5.46035e-03` ($\Delta t$ weak-error shift `1.29895e-05`) against a `60,000`-sample Langevin MC estimate `-5.33013e-03` (Gaussian SE `1.57065e-04`, agreeing with `fp_sub1` within `0.91 SE`). $\square$

---

## Theorem 3 (Poisson-Mixture Factorial-Cumulant Mapping, 2D IRC Exactness, and 1D Cumulant-Closure Benchmark)

### 3A. Exact Faà di Bruno Mapping to Proton Factorial Cumulants

Suppose $N_p \mid \sigma \sim \mathrm{Poisson}(\lambda(\sigma))$ with $\lambda(\sigma) = \lambda_0 + g_1 \sigma + \frac{1}{2} g_2 \sigma^2$, where $\sigma$ has mean zero and cumulants $\kappa_2, \kappa_3, \dots$. The factorial cumulant generating function is $\ln \langle (1 + z)^{N_p} \rangle = \lambda_0 z + \ln \langle e^{z(g_1\sigma + g_2\sigma^2/2)} \rangle$. Expanding to $O(z^4)$ (verified symbolically in `SymPy`) yields:

- **Linear mapping ($g_2 = 0$):** $C_k(N_p) = g_1^k \kappa_k(\sigma)$ for all $k \ge 2$ — sign, zero-crossings, and dip-to-peak ordering are strictly preserved.
- **Quadratic mapping ($g_2 \neq 0$):**
  $$C_4(N_p) = g_1^4 \kappa_4 + g_1^3 g_2 (12\kappa_2\kappa_3 + 2\kappa_5) + g_1^2 g_2^2 \!\left(12\kappa_2^3 + 18\kappa_2\kappa_4 + 12\kappa_3^2 + \tfrac{3}{2}\kappa_6\right) + O(g_2^3).$$
  For a pure Gaussian mode ($\kappa_n = 0$ for $n \ge 3$), $C_4(N_p) = 12 g_1^2 g_2^2 \kappa_2^3 + 3 g_2^4 \kappa_2^4 \ge 0$ identically.
- **Explicit sign-reversal witness:** Even at symmetric $h = 0$ ($\kappa_3 = 0$) with $\kappa_2 = 0.05$, $\kappa_4 = -5.0 \times 10^{-4}$, $\kappa_{5..8} = 0$, $\lambda_0 = 1$, $g_1 = 1.0$: linear coupling gives $C_4 = -5.0000 \times 10^{-4} < 0$, whereas quadratic coupling $g_2 = 1.5$ ($\lambda(\sigma) > 0$ everywhere) flips the sign to $C_4 = +1.9030 \times 10^{-3} > 0$.

### 3B. Exact 2D Non-Diagonal Verification of `arXiv:2508.19237v2` `eq:hatH4`

For any generating function $W(\mu_1, \mu_2) = \bar{W}(\mu_1, \mu_2) + \Delta W(\mu_1, \mu_2)$ where $\Delta W(\mu) = f(\alpha(\mu))$ with $\alpha_a = (\bar{H}^{-1})^{ab}(\partial_b \bar{W}(\mu) - \partial_b \bar{W}(0))$, repeated chain-rule differentiation recovers the iterative irreducible relative cumulants (IRCs) of `arXiv:2508.19237v2` Eqs. `(eq:hatH2)`–`(eq:hatH4)`:

$$\widehat{\Delta} H_{abcd} = \Big[\Delta H_{abcd} - 6\,\widehat{\Delta} H_{abf}\bar{H}^f_{cd} - 4\,\widehat{\Delta} H_{af}\bar{H}^f_{bcd} - 3\,\widehat{\Delta} H_{ef}\bar{H}^e_{ab}\bar{H}^f_{cd}\Big]_{\overline{abcd}}.$$

Testing this symbolically in `SymPy` on a generic non-diagonal two-species Boltzmann HRG $\bar{W}(\mu_1, \mu_2) = \frac{3}{2} e^{\frac{7}{5}\mu_1 + \mu_2} + \frac{5}{3} e^{\frac{11}{3}\mu_1}$ with arbitrary rational tensors $c_2, c_3, c_4$ yields **exact zero residual** (`hatH4_2d_exact_residual = 0`). Thus `eq:hatH4` as written is algebraically exact; substituting raw $\Delta H_{abf}$ in place of $\widehat{\Delta} H_{abf}$ breaks the identity severely.

### 3C. Physical 1D Critical-Slowing-Down Cooling Scan: Exact Fokker–Planck vs MVM-2015 Closure

To benchmark the genuine physical mechanism (fixed horizon $T_{\mathrm{phys}} = 8.0$, equilibrium initial state at $a(0) = 0.80$ cooling via $a(u) = 0.12 + 0.68(1-u)^2$ down to $a(1) = 0.12$, $V = 256$, $h \in [0, 0.28]$) with a volume-independent relaxation-rate prescription and no field ramp, we compare exact Chang–Cooper Fokker–Planck evolution against both the leading-order tree-level `arXiv:1506.00645v2` `eq:kappa_evo` closure and our SymPy-generated full sextic $O(\epsilon^2)$ Gaussian-truncated ($K_5 = K_6 = 0$) closure, under Model A ($\gamma = 2.0$, effective rate $\gamma a \propto \xi^{-2}$, $z_{\mathrm{dyn}} = 2$) and a 1-mode Model-H rate proxy ($\gamma = 2.0\sqrt{a/0.80}$, effective rate $\gamma a \propto \xi^{-3}$, $z_{\mathrm{dyn}} = 3$):

| Model / Dynamics | Dip $V^3\kappa_4$ (at $h$) | Peak $V^3\kappa_4$ (at $h$) | Max rel. err vs exact FP (`modelH_proxy`) |
|---|---|---|---|
| Equilibrium ($a = 0.12$) | `-3442.5` (`0.00`) | `+834.09` (`0.06`) | — |
| Exact FP, Model A ($z_{\mathrm{dyn}} = 2$) | `-2505.93` (`0.00`) | `+726.55` (`0.06`) | — |
| Exact FP, Model-H proxy ($z_{\mathrm{dyn}} = 3$) | `-1408.06` (`0.00`) | `+442.22` (`0.10`) | `0` |
| Tree-level `eq:kappa_evo` closure | — | — | **`1.2238`** (`122.4%`) |
| Repaired sextic $O(\epsilon^2)$ closure | — | — | **`0.1030`** (`10.3%`) |

Under critical slowing down in this 1-mode benchmark, memory suppresses both dip and peak amplitudes and shifts the peak outward from $h = 0.06$ to $h = 0.10$ under $z_{\mathrm{dyn}} = 3$. Leading-order tree-level cumulant closure breaks down by `122.4%`, while the repaired sextic $O(\epsilon^2)$ closure reduces the error by `11.9×` to `10.3%`. $\square$

---

## Theorem 4 (3D-Ising Parametric Scaling EoS and Verbatim Primary-Source Audit)

### 4A. Exact Thermodynamic Consistency and Universal $g^{(4)}(x)$ Curve

For the Schofield parametric 3D-Ising equation of state quoted in `arXiv:2508.19237v2` Appendix A (`Eq. IsingEoS`), with $r = R(1 - \theta^2)$, $h = h_0 R^{\beta\delta}\tilde{h}(\theta)$, $\tilde{h}(\theta) = \theta(1 + a\theta^2 + b\theta^4)$, $M = M_0 R^\beta \theta$, and $G_{\mathrm{Ising}} = h_0 M_0 R^{2-\alpha} g(\theta) - M h$, symbolic differentiation along constant $r$ ($\partial R/\partial\theta|_r = 2 R \theta/(1 - \theta^2)$) verifies **exact zero residuals** for both the Helmholtz relation $\partial(R^{2-\alpha}g)/\partial\theta|_r = \tilde{h}\,\partial(R^\beta\theta)/\partial\theta|_r$ and the Gibbs relation $\partial G_{\mathrm{Ising}}/\partial\theta|_r = -M\,\partial h/\partial\theta|_r$ (`schofield_F_G_residual = 0`).

Using exact closed-form parametric chain-rule differentiation (no root finding or finite differences) at $\beta = 0.326$, $\delta = 4.8$, $a = -0.76201$, $b = 0.00804$, $h_0 = 0.364$, $M_0 = 0.605$ along $h = 1$ ($\theta \in [0.10, 1.12]$), the universal fourth-order scaling function $g^{(4)}(x) = -\partial^4 G_{\mathrm{Ising}}/\partial h^4|_r$ exhibits:

- Value at $x = 0$ ($r = 0, \theta = 1$): `+0.29555`
- Positive peak: **`+0.62383`** at $x = 1.12856$
- Zero crossing: **`x = 3.25523`**
- Negative dip: **`-0.02350`** at $x = 4.13130$

reproducing the equilibrium dip (larger $x$, lower $\mu_B$) followed by peak (smaller $x$, higher $\mu_B$) along constant-$h$ freeze-out curves (`arXiv:2508.19237v2`, Fig. 8).

### 4B. Verbatim Primary-Source Audit (`data/source_audit.json`, 16 Items)

Direct LaTeX inspection of all seven sources listed on `PC-015336` identifies **16 verbatim typographical / algebraic discrepancies** (`9` in `arXiv:1506.00645v2` Appendix A `eq:kappa_evo_Full` and `7` in `arXiv:2508.19237v2`, two replicated in `arXiv:2603.23635v1`):

- **`arXiv:1506.00645v2` (`cumulants_v2.tex`, `eq:kappa_evo_Full`, L1672–L1725):** Symbolic Taylor expansion of $\partial_\tau \ln\langle e^{\lambda\delta\sigma}\rangle$ proves that L1708 (`eq:kappa4`) omits the overall factor $(\epsilon^2 b^4)$ (compare `eq:kappa_evo` L748); L1717–L1718 writes `3(k_3/(\epsilon b^3))^3` instead of squared `3(\kappa_3/(\epsilon b^3))^2`; five lines (L1678, L1687, L1696, L1699, L1710) write `b^2` instead of `b^3` in $\kappa_3/(\epsilon b^3)$; L1721–L1722 has a duplicate `+` sign; and L1696, L1713, L1717 use bare `k_2`/`k_3` instead of `\k_2`/`\k_3`. (The leading-order main-text system `eq:kappa_evo` at L705–L760 is algebraically exact.)
- **`arXiv:2508.19237v2` (`main.tex`):** L297 omits the comma in `G_{\rm{Ising}}(r(\mu,T)\, h(\mu,T))` (replicated in `2603.23635v1` L136, L402); L752 mixes order indices `k` and `n` in `Eq:IRCGAsToIRCH` (replicated in `2603.23635v1` L365); L908 has spurious superscript `^k`; L921 writes `\Gamma_{B_2\rightarrow p} P^{a_k}_{B_k}` instead of `B_k \to p`; L1015 writes `\mu_B = 600` instead of `\mu_c = 600`; L1244–L1245 and L1301–L1302 write `\Delta H_{kp}` instead of `\Delta H_{kn}`; and Appendix C (L1658 vs. L1671, L1689, L1725, L1732) omits the binomial factor $\binom{k}{j}$ between $1 + \sum_{j=1}^k R_{j\epsilon(k-j)n}$ and the single-correlator ratios $R_{j\epsilon(k-j)n}$. For $k = 4$ and $R_{\epsilon n} = -0.18$ at $\mu_c = 600\,\mathrm{MeV}$, the $j = 1$ mixed term is $4(-0.18) = -0.72$ (not $-0.18$) and the net multiplicative factor is $(1 - 0.18)^4 = 0.452122$ — a **`54.79%`** reduction relative to pure baryon-density fluctuations. $\square$
