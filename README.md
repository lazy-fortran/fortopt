# fortopt

**Documentation: <https://lazy-fortran.github.io/fortopt/>**

`fortopt` contains differentiable optimization algorithms for modern Fortran.
It is a separate dependency of `fortml`, so model code can depend on stable
optimizer interfaces without moving optimization state into numerical kernels.

Adam, AdamW, Adagrad, dense BFGS, bound-constrained L-BFGS-B,
Levenberg-Marquardt, Gauss-Newton, a trust-region Newton–Krylov method and
Newton-MR are implemented.
Least-squares models
provide residual value, JVP, and VJP callbacks; the dense normal system is
solved through `fortnum`. Trust-region Newton needs the Hessian action and,
for its exact subproblem, the application's factorization; without one it
uses Steihaug truncated conjugate gradients. Trust-region
Levenberg-Marquardt takes a residual and its dense Jacobian.

## Installation

```toml
[dependencies]
fortopt = { git = "https://github.com/lazy-fortran/fortopt.git" }
```

CMake consumers use `FetchContent_MakeAvailable(fortopt)` and link
`fortopt::fortopt` ([user guide](https://lazy-fortran.github.io/fortopt/page/user/index.html)).

## Licence

fortopt is MIT licensed ([LICENSE](LICENSE)) and links no third-party code.
The rules for optional external solver backends are in
[licensing](https://lazy-fortran.github.io/fortopt/page/user/licensing.html).
Changes follow [CONTRIBUTING.md](CONTRIBUTING.md).
