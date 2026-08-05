# fortopt

`fortopt` contains differentiable optimization algorithms for modern Fortran.
It is a separate dependency of `fortml`, so model code can depend on stable
optimizer interfaces without moving optimization state into numerical kernels.

The first implemented algorithm is Adam. L-BFGS-B, Levenberg-Marquardt, trust
region methods, and Gauss-Newton solvers are gated in [ROADMAP.md](ROADMAP.md).
