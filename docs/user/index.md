---
title: User guide
ordered_subpage: local-methods.md
                 licensing.md
---

## Installation

With [fpm](https://fpm.fortran-lang.org), add fortopt to `fpm.toml`:

```toml
[dependencies]
fortopt = { git = "https://github.com/lazy-fortran/fortopt.git" }
```

With CMake:

```cmake
include(FetchContent)
FetchContent_Declare(fortopt
  GIT_REPOSITORY https://github.com/lazy-fortran/fortopt.git
  GIT_TAG main)
FetchContent_MakeAvailable(fortopt)
target_link_libraries(my_app PRIVATE fortopt::fortopt)
```

Both builds fetch [fortnum](https://github.com/lazy-fortran/fortnum), which
supplies kinds, status codes and dense linear algebra.

## Modules

| Method | Module | Type |
| --- | --- | --- |
| Adam | `fortopt_adam` | `adam_t` |
| AdamW | `fortopt_adamw` | `adamw_t` |
| Adagrad | `fortopt_adagrad` | `adagrad_t` |
| RMSprop | `fortopt_rmsprop` | `rmsprop_t` |
| SGD | `fortopt_sgd` | `sgd_t` |
| L-BFGS-B | `fortopt_lbfgsb` | `lbfgsb_t` |
| [Dense BFGS](local-methods.html) | `fortopt_bfgs` | `bfgs_minimize` |
| [Stationary-point refinement](local-methods.html) | `fortopt_stationary` | `stationary_refine` |
| Levenberg-Marquardt, Gauss-Newton | `fortopt_least_squares` | `levenberg_marquardt_t`, `gauss_newton_t` |
| Levenberg-Marquardt as a trust-region method (More 1978) on a dense Jacobian | `fortopt_levenberg_marquardt` | `levenberg_marquardt` on `residual_problem_t` |
| Trust-region Newton, exact or Steihaug-CG subproblem | `fortopt_trust_region` | `trust_region_newton` on `smooth_problem_t` |
| Dense Hessian for trust-region Newton | `fortopt_dense_problem` | `dense_problem_t` |
| Equality constraints $c(x)=0$: trust-region SQP (Byrd-Omojokun) on the application's factor and solve | `fortopt_equality_trust_region` | `equality_trust_region` on `constrained_problem_t` |
| Equality constraints with a retraction onto $c(x)=0$: Riemannian trust region (Absil, Baker and Gallivan) | `fortopt_equality_trust_region` | `equality_trust_region` on `constrained_problem_t` with `retract` |
| [Newton-MR](local-methods.html) | `fortopt_newton_mr` | `newton_mr_problem_t` |
| Objective and convergence interfaces | `fortopt_objective` | `objective_t` |

Every call with a `status` argument returns a `fortnum_status_t`.
