---
title: Verification
---

| Method | Independent checks in the test suite |
| --- | --- |
| Adam, AdamW, Adagrad, RMSprop, SGD | hand-derived updates and recurrences, a quadratic minimized by Adam, invalid hyperparameters and state |
| Objective interface | callbacks and convergence reasons, invalid shapes, caller context |
| L-BFGS-B | bounded quadratic and Rosenbrock problems, invalid bounds |
| Levenberg-Marquardt, Gauss-Newton | linear residual convergence, JVP/VJP adjoint identity, invalid problems |
| Trust-region Levenberg-Marquardt | Rosenbrock and helical valley zeros, invariance under scaling of x, a nonzero-residual minimiser against Newton with the full Hessian, divergent Gauss-Newton (atan) and a domain exit (log), rank-one Jacobian, invalid options |
| BFGS, stationary refinement | exact quadratic, Rosenbrock minimiser, exponential observations with a finite-difference gradient, invalid callbacks and budgets |
| Newton-MR | Rosenbrock, double-well and Lagrangian saddle points |
| Trust-region Newton | one Newton step on scaled quadratics, Rosenbrock, saddle escape, domain rejection, gradients only at accepted points, a reference that follows the iterate (stationary for the last function, within the rebase distance of the minimiser) |
| Trust-region Newton-Krylov (Steihaug CG) | convex quadratic from Hessian-vector products, preconditioned Rosenbrock, negative curvature near a saddle |

An algorithm counts as done only with such an oracle ([ROADMAP.md](https://github.com/lazy-fortran/fortopt/blob/main/ROADMAP.md)).
The tests do not cover performance or GPU builds.
