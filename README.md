# PC-015336: Forensic Archive Audit, Exact Theorems, and Nonequilibrium Fourth-Cumulant Benchmarks

Partial result for **OpenRSI Physics Commons [PC-015336](https://openrsi.foundation/openrsi-physics/#commons/p/PC-015336)** (*Nonequilibrium survival of the fourth proton factorial-cumulant dip*).

> **Honest scope:** This submission does **not** solve coupled $3+1\mathrm{D}$ conserved $(\epsilon, n, \pi)$ fluctuating hydrodynamics with maximum-entropy particlization, a lattice-QCD regular pressure, resonance decays, or experimental collision data (the full open problem restated in `arXiv:2608.01957v2`, Sec. 5). The archived `solve.cpp` and `results_0..3.json.gz` represent a dimensionless 1D non-conserved sextic Model-A toy model recording the ordinary fourth cumulant $\kappa_4(z)$ rather than discrete proton factorial cumulants $C_4(N_p)$.

## Highlights

- **Archive audit & repair (`36,864` rows, `V = 32, 64, 128, 256`):** Bit-level PRNG replay of `archive/solve.cpp` matches all `36,864` rows (`replay_max_eq_diff = 4.960e-11`, `replay_max_ex_diff = 2.767e-13`). Documents the critical-slowing-down mobility factor $\Gamma_j = 1 / (1 + (1+t)y/(a_j+0.05))$ applied over the fixed ramp duration $256 \times 0.12 = 30.72$ (effective integrated relaxation time $T_{\mathrm{eff}} = \sum_j \Gamma_j\,\Delta\tau \in [1.904692, 30.412035]$; explicit $(1+t)$ volume factor noted separately as a modeling-choice question, not a bug), $\mathbb{Z}_2$-breaking field ramp $h_j = h - 0.25(1 - u_j)$ (main cause) together with asymmetric initial condition $z(0) = -0.55$ (archived `max_z2_ex = 1.002e-02`, which includes $n = 512$ Monte Carlo sampling noise, vs. equilibrium `1.000e-14`), biased `n = 512` plug-in estimator leaving `36,864 / 36,864` rows below Gaussian-null $\mathrm{SNR} = 5$, and `18,590` sign flips. Repaired ISO C++17 solver (`src/solve_fixed.cpp`) compiles cleanly with `-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror` and includes centered moments, Fisher's unbiased $k_4$, and an implicit Chang–Cooper 1D Fokker–Planck solver with exact discrete $D_{\mathrm{KL}}(\rho_{\mathrm{FP}}\|\rho_{\mathrm{eq}})$ output (`fp_max_mass_err = 8.882e-15`).
- **Theorems 1–2 (exact equilibrium, estimator bias, FP lag & parity ablation):** Proves global strict convexity, exact tree + 1-loop saddle-point $\kappa_4$ expansion (ratio `15.7131` vs. $O(V^{-2})$ target `16.0`), Arb-certified zero-crossing `x_+ = 0.5035566260`, pure-quartic limit $V\kappa_4 = -0.3708397431$ ($V_* = 2500$), fixed-potential Bakry–Émery KL upper bound ($\rho_{\mathrm{LSI}} \ge V a$; explicitly not used to claim lag under the time-dependent quench), exact plug-in $\hat{\kappa}_4^{\mathrm{plug}}$ bias, direct time-dependent Fokker–Planck vs. equilibrium lag ($D_{\mathrm{KL}} = 2.875954$, $|\Delta \kappa_4| = 9.598\times 10^{-4}$ at the slowest $V = 256$ corner), $2\times 2$ $(z(0), \mathrm{ramp})$ parity ablation (`5.898e-17` / `4.770e-18` exact symmetric controls), and comparison against the no-slowing-down control (`noCSD`, $\Gamma_j \equiv 1$, $T_{\mathrm{eff}} = 30.72$, which switches slowing down off): the positive $V = 32$ maximum (`+8.856e-04`) reflects the model's critical-slowing-down relaxation-rate factor together with the field ramp (retracting the earlier "spurious" / "shrinking-quench artifact" label).
- **Theorem 3 (Poisson-mixture mapping, 2D `eq:hatH4` exactness, & closure benchmark):** Proves Faà di Bruno conversion from $\kappa_k$ to $C_k$ with an explicit symmetric-$h=0$ sign-reversal witness, verifies `arXiv:2508.19237v2` `eq:hatH4` identically (`residual = 0`) on a non-diagonal 2D HRG, and benchmarks exact Fokker–Planck vs. `arXiv:1506.00645v2` tree-level (`122.4%` error) and repaired sextic $O(\epsilon^2)$ (`10.3%` error) closures under $z_{\mathrm{dyn}} = 3$ critical slowing down.
- **Theorem 4 (3D-Ising scaling EoS & 16-item primary-source audit):** Verifies both Helmholtz and Gibbs identities of the Schofield parametric EoS (`residual = 0`), computes exact universal $g^{(4)}(x)$ (`dip = -0.02350`, `zero = 3.25523`, `peak = +0.62383`), and catalogs `16` verbatim LaTeX discrepancies across `arXiv:1506.00645v2`, `arXiv:2508.19237v2`, and `arXiv:2603.23635v1` (including the missing $\binom{k}{j}$ binomial factor in `2508.19237v2` App. C giving $(1 - 0.18)^4 = 0.452122$, a `54.79%` reduction at $k = 4$).

## Repository Layout

- `archive/` — verbatim `problem.json`, `README.md`, `solve.cpp`, `stage.txt`, and lossless `gzip -9 -n` `results_0..3.json.gz`. Original cluster submission scripts and scheduler logs are omitted; the archived run used 4 array tasks (`V = 32, 64, 128, 256`), `96×96` grid, `2048` equilibrium bins on `[-2.5, 2.5]`, `512` Euler–Maruyama trajectories, and `256` steps per trajectory.
- `src/solve_fixed.cpp` — portable ISO C++17 repaired solver & implicit Chang–Cooper 1D Fokker–Planck PDE solver.
- `scripts/audit_and_prove.py` — complete archive verifier, symbolic/Arb/mpmath theorem checker, Fokker–Planck benchmark, and 16-test `--tamper` suite.
- `data/archive_manifest.json` — SHA-256 digests of archived files (compressed and decompressed).
- `data/source_audit.json` — 16 verbatim primary-source discrepancies with arXiv IDs, line numbers, and labels.
- `proof.md` — full self-contained proofs and tables.
- `log.md` — iteration log and caught errors.
- `verify.sh` — builds `src/solve_fixed.cpp` in a temporary directory and runs `scripts/audit_and_prove.py` (with optional `--tamper`).
- `check_output.txt` — canonical output of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`.
- `manifest.json` — repository file SHA-256 manifest and metadata.
- `trace/events.jsonl` — chronological research and verification log.

## Reproduction

Requires `g++` (C++17), `python3` with `numpy`, `scipy`, `sympy`, `mpmath`, and `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
diff -u check_output.txt <(PYTHONDONTWRITEBYTECODE=1 bash verify.sh)
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```

Expected: zero diff against `check_output.txt` and `TAMPER_TESTS_REJECTED=16/16`.

## License

- Code (`src/`, `scripts/`, `verify.sh`): Apache-2.0.
- Text, proofs, and data (`README.md`, `proof.md`, `log.md`, `data/`, `archive/` metadata): CC BY 4.0.
