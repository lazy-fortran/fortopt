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
- [x] Add equality-constrained trust-region SQP (Byrd-Omojokun) with an
  augmented-Lagrangian merit. Positive definiteness is required on the null
  space of the constraint Jacobian only, and the tangential subproblem
  handles the hard case.
- [x] Add trust-region Levenberg-Marquardt (Moré) on a residual and its dense
  Jacobian. Steps come from QR factors, never from the normal equations.
- [ ] Add deterministic, threaded CPU benchmarks and pinned external baselines.
- [ ] Add `nvfortran`/CUDA builds, device correctness tests, and CPU/GPU plots.
- [ ] Publish the repository and benchmark artifacts under the MIT license.

## Constrained, state-constrained and design optimization

fortopt is to cover every method that single-stage and multi-stage design
loops, parameter estimation and inverse problems need, at least as well as
the established packages. Problems define states, designs, objectives and
constraints through the callback interfaces. fortopt never contains a
physics model. Every item follows the completion rules above, states its
convergence result in fortopt-proofs where one exists, and is benchmarked
against the external baseline named with it, run out of process under
[licensing](docs/user/licensing.md).

- [ ] Interior point for inequality constraints c(x) >= 0: logarithmic barrier
  with the barrier parameter driven to zero, primal-dual steps on the KKT
  system through the application's factorization, trust-region or filter
  globalisation (Nocedal and Wright, ch. 19). Oracle: KKT residual and
  complementarity on problems with known active sets. Baseline: Ipopt.
- [ ] Bound constraints for trust-region Newton and Levenberg-Marquardt by
  affine scaling of the trust region. Baseline: SciPy `least_squares`
  (`trf`).
- [ ] Reduced-space state-constrained problems: state u, design c, state
  equation F(u, c) = 0 solved by any fortopt method, objective gradient by the
  adjoint equation with the state's factorization, Hessian action by the
  second-order adjoint. Oracle: adjoint identity and Taylor remainder orders.
- [ ] Full-space SQP for the same problems on the KKT system in state, design
  and multiplier, with reduced-Hessian or Schur-complement solves (Nocedal and
  Wright, ch. 18). Oracle: agreement with the reduced-space solution.
  Measure: state solves per design step against the reduced space.
- [ ] Continuation: a parameter path from a solved to a target problem,
  tangent or secant predictor, any fortopt solver as corrector, step length
  from the corrector's iteration count.
- [ ] Multistart: seeds from a low-discrepancy sequence or the caller, local
  solves, minima deduplicated by distance and value, each with its
  first- and second-order certificate.
- [ ] Multi-objective: weighted sum, epsilon-constraint and normal boundary
  intersection, giving a Pareto front with a KKT certificate per point.
- [ ] Objective composition: named terms with weights, targets and scales,
  value, gradient and Hessian action by the chain rule over the terms, each
  term behind the smooth or residual interface.
- [ ] Derivative-free methods for few unknowns and black boxes: Nelder-Mead,
  DIRECT and CMA-ES. Baselines: NLopt and pycma.
- [ ] Sample-average objectives for robustness against parameter
  perturbations.

The common benchmark set is a CUTEst subset plus application problems, run
against Ipopt, SciPy, Ceres, NLopt and Optim.jl with the metadata of the
completion rules.

## Research record

The ignored `.provenance/` tree contains exact upstream revisions, open-access
papers, checksums, and the survey manifest. Non-redistributable books and
papers are represented by citation and DOI metadata.
