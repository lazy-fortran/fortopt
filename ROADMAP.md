# fortopt roadmap

`fortopt` owns optimizer state and iteration algorithms. It consumes objective
values, gradients, JVPs, and VJPs through small procedure interfaces and uses
`fortnum` for shared kinds, statuses, and linear algebra. Model definitions and
probabilistic inference remain in `fortml`.

## Completion rules

Every algorithm has an independent behavioral oracle before it is marked done.
The oracle is a hand-derived update, a convergence result for a known convex or
nonlinear problem, a finite-difference gradient check, an adjoint identity, or
a high-precision reference. Tests that only inspect files or state fields do
not count.

Each performance gate records compiler, flags, CPU/GPU model, precision,
problem size, iteration count, wall time, peak memory, build time, and generated
code size. CPU and GPU workloads are matched against pinned reference programs
from the relevant GPyTorch/PyTorch or SciPy implementation. The target is
within 30% of the reference runtime where the operation and precision are
comparable. Raw data and plots are committed or published with the benchmark
report.

The accelerator gate requires an `nvfortran` build and execution on the
cluster's NVIDIA GPU environment. The benchmark scripts accept `FC=nvfortran`
and record compiler, CUDA, GPU, and math-library versions. A CPU-only result
does not close the GPU gate.

Every completed plot is reported to Chris in the agreed Zulip DM with a public
plot URL, exact workload, correctness result, and comparison table. The report
is part of the completion evidence.

## Work order

- [x] Establish the package, MIT license, local `fortnum` dependency, oracle
  rules, performance metadata, and cluster `nvfortran` gate.
- [x] Implement Adam with validated hyperparameters and persistent first and
  second moments.
- [x] Implement AdamW with decoupled weight decay and explicit persistent
  moments.
- [x] Implement Adagrad with a validated accumulated-square recurrence and
  explicit checkpointable state. Its update is value-only; optimizer-trajectory
  derivatives remain an explicit FortML boundary until a differentiable state
  product is added.
- [x] Add objective/gradient procedure interfaces and a reusable convergence
  harness. `fortopt_objective` validates callback dimensions and centralizes
  gradient/step/objective stopping reasons for every downstream optimizer.
- [x] Add limited-memory BFGS with the bound-constrained L-BFGS-B line-search
  contract and independent convergence cases. `fortopt_lbfgsb` keeps a
  caller-owned box-feasible parameter vector, projected-gradient stopping,
  Armijo backtracking, and safeguarded limited-memory curvature pairs. Its
  bounded quadratic and Rosenbrock tests check active bounds, convergence,
  finite iterates, and curvature updates against hand-derived objectives.
- [x] Add Levenberg-Marquardt and Gauss-Newton using `fortnum` JVP/VJP and
  linear-solve derivative boundaries. `fortopt_least_squares` assembles a
  dense normal system from residual products, solves it through
  `fortnum_linalg`, and exposes separate LM and GN entry points. Independent
  linear-residual tests check both convergence and the JVP/VJP adjoint identity.
- [x] Add trust-region and Newton-Krylov methods using HVPs from `fortad`.
  `fortopt_trust_region` solves the subproblem of a `smooth_problem_t` either
  nearly exactly (More-Sorensen, with the application's factorization) or by
  Steihaug truncated conjugate gradients on the Hessian action, preconditioned
  by that factorization where it exists. Quadratic, Rosenbrock, saddle and
  domain cases check convergence, the hard case and negative-curvature exits.
- [ ] Add deterministic, threaded CPU benchmarks and pinned external baselines.
- [ ] Add `nvfortran`/CUDA builds, device correctness tests, and CPU/GPU plots.
- [ ] Publish the repository and benchmark artifacts under the MIT license.

## Research record

The ignored `.provenance/` tree contains exact upstream revisions, open-access
papers, checksums, and the survey manifest. Non-redistributable books and
papers are represented by citation and DOI metadata.
