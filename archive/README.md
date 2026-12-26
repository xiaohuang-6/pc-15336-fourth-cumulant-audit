# PC-15336. Nonequilibrium survival of the fourth proton factorial-cumulant dip

Estimate the fourth connected cumulant in 512 stochastic cooling trajectories per point and compare to the equilibrium quadrature. Extra records the dynamic value. This order parameter needs a separate mapping to proton yields.

Dimensionless finite-volume reference model with weight exp[−V(a z²/2 − c z³/3 + b z⁴/4 + z⁶/6 − h z)]. Use four volumes for estimator tests. The coefficients specify controlled scenarios. No QCD gauge ensembles, quark-mass matching or experimental collision data enter. Results cannot determine the physical QCD phase diagram or critical exponents.

See run.sbatch for all parameters. Each task writes results_<index>.json with separate Slurm logs. Check convergence and run length before using any estimates. These are exploratory calculations.
