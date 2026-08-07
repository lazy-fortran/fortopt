# fortopt

`fortopt` contains differentiable optimization algorithms for modern Fortran.
It is a separate dependency of `fortml`, so model code can depend on stable
optimizer interfaces without moving optimization state into numerical kernels.

Adam, AdamW, Adagrad, bound-constrained L-BFGS-B, Levenberg-Marquardt,
Gauss-Newton, and a trust-region Newton–Krylov method are implemented.
Least-squares models
provide residual value, JVP, and VJP callbacks; the dense normal system is
solved through `fortnum`. Newton–Krylov consumes an objective HVP callback and
uses truncated conjugate gradients.
