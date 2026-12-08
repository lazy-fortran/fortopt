---
title: Verification
---

| Method | Independent checks in the test suite |
| --- | --- |
| Adam, AdamW, Adagrad, RMSprop, SGD | hand-derived updates and recurrences, a quadratic minimized by Adam, invalid hyperparameters and state |
| Objective interface | callbacks and convergence reasons, invalid shapes, caller context |
| L-BFGS-B | bounded quadratic and Rosenbrock problems, invalid bounds |
| Levenberg-Marquardt, Gauss-Newton | linear residual convergence, JVP/VJP adjoint identity, invalid problems |
| Newton-Krylov | convex quadratic with hand-derived Hessian-vector products, trust-step acceptance |

An algorithm counts as done only with such an oracle ([ROADMAP.md](https://github.com/lazy-fortran/fortopt/blob/main/ROADMAP.md)).
The tests do not cover performance or GPU builds.
