---
title: BFGS, stationary refinement and Newton-MR
---

## BFGS

`fortopt_bfgs` exports `bfgs_options_t`, `bfgs_result_t`, and:

```fortran
call bfgs_minimize(objective, x, context, result, options)
```

`x(:)` is updated to the last accepted iterate. `options` is optional.
`objective` matches the public `fortnum_ad_interfaces::grad_fn` callback:
`objective(n,x,f,g,context,status)`, with scalar value `f`, gradient `g(n)`,
caller-owned `class(*)` context, and `fortnum_ad_status_t` status. Supply a
consistent value and gradient. Nonsmooth or failed derivative status is rejected.

The dense BFGS inverse metric starts at identity and uses Armijo backtracking.
Storage is quadratic in the number of variables. Defaults are 500 iterations,
50 trials per line search, absolute Euclidean gradient tolerance `1e-8`,
relative step tolerance `1e-14`, Armijo coefficient `1e-4`, and contraction `0.5`.
These are the fields `max_iterations`, `max_line_search`, `gradient_tolerance`,
`step_tolerance`, `armijo`, and `contraction`. Scale variables and the objective
so that the absolute gradient tolerance has the intended meaning.

`result` reports `status`, `converged`, accepted `iterations`, `function_calls`
(counting joint value/gradient calls), last accepted `value`, and `gradient_norm`.
Only reaching the gradient tolerance sets `converged` and `FORTNUM_OK`.
Invalid input or an invalid initial callback returns `FORTNUM_DOMAIN_ERROR`.
During line search, a callback reporting `FORTNUM_DOMAIN_ERROR` or returning
nonfinite values is a rejected trial: the step contracts within the same finite
trial budget. Other callback failures and nonsmooth derivative status terminate
immediately with `FORTNUM_DOMAIN_ERROR`. Exhausted iterations, exhausted line
search, a nonfinite search direction, or step stagnation return
`FORTNUM_CONVERGENCE_ERROR`. The message identifies the cause. A rejected trial
does not replace the last accepted point, value or gradient norm.
With zero iterations an initially stationary point can still converge.
No valid callback value is available on an initial failure, so value and gradient
norm retain their `huge` sentinels. The routine does not impose bounds and does
not establish global optimality or posterior uncertainty.

## Stationary-point refinement

When scalar objective differences lose resolution near a candidate minimum,
`fortopt_stationary` refines its gradient root with the same callback:

```fortran
call stationary_refine(objective, x, context, result, options)
```

This is a separate opt-in local operation, and BFGS never invokes it
automatically. Both objective and gradient must remain consistent and finite. Absolute Euclidean gradient tolerance applies to the objective as
supplied, including any normalization.

`stationary_options_t` supplies `max_steps` (default 8, allowed 0–8),
`gradient_tolerance` (default `1e-6`), `hessian_step` (`1e-4`),
`curvature_tolerance` (`5e-4`), and `relative_radius` (`1e-3`). Real options must
be finite and positive. Each iteration uses one `fortnum_multiroot::multiroot_hybrid`
iteration on the gradient. Central differences of the analytical gradient use
steps `hessian_step*max(1,abs(x(j)))` and half that value. Their Hessians must
agree in relative maximum norm, be symmetric to `curvature_tolerance`, and both
be strictly positive definite without regularization. This is a numerical local
curvature check, not a proof of convexity.

Both the predicted Newton step and the returned step must fit within
`relative_radius*(1+norm2(x))`. A trial replaces `x` only if its Euclidean gradient
norm strictly decreases and its curvature passes the same checks. A root solver
iteration-limit status can therefore supply a useful accepted step. Success still
requires the caller's explicit gradient tolerance and positive curvature. Zero or
unresolvable steps alone never establish convergence.

`stationary_result_t` reports `status`, `converged`, `accepted_steps`,
`function_calls` (all joint callback evaluations, including failed probes),
`initial_gradient_norm`, last accepted `gradient_norm` and `value`,
`last_root_status`, `last_step_norm`, `curvature_valid`, `hessian_difference`,
and `minimum_eigenvalue`. Curvature diagnostics describe the most recent check.
the point, value and gradient describe the last accepted iterate. Rejected trials
leave that iterate unchanged. Invalid inputs and nonfinite callbacks return a
domain error. Explicit callback failures preserve their status code. Unsafe
curvature, nonlocal steps, nondecreasing trials and exhausted step budgets return
a convergence error. No global minimum, likelihood model or uncertainty
calculation is implied. Dense storage is quadratic in the variable count. Each
two-resolution Hessian costs four gradient calls per variable.

## Newton-MR

`fortopt_newton_mr` exports `newton_mr_problem_t`, `newton_mr_options_t`,
`newton_mr_report_t` and:

```fortran
call newton_mr_solve(problem, x, options, report)
```

The problem extends `newton_mr_problem_t` (itself a fortnum `real_linear_operator_t`)
and implements `evaluate(x, f, g, status)`. `linearize(x, status)` (default:
nothing) prepares the Hessian action `apply` at x and the SPD preconditioner
`precondition(r, z, status)` (default: identity). Each iteration solves
`H d = -g` by fortnum's `real_minres` to the forcing `eta = min(forcing_max,
(|g|/|g0|)^(1/2))` (or the fixed `forcing_max`), bounded below by half the
stopping gradient. Convergence: `|g| <= max(tolerance |g0|,
absolute_tolerance)`.

The default merit `NEWTON_MR_MERIT_OBJECTIVE` is Newton-MR of Liu and Roosta
(2022): with `npc_exit` (default on) a nonpositive-curvature MINRES exit gives
the direction, which is tracked forward while the Armijo rule holds. A
solution direction backtracks from one. Inside the roundoff band of f the
trapezoidal change `(g(x) + g(x + s)).s/2` ranks the step.
`NEWTON_MR_MERIT_GRADIENT` is for stationary points that are not minimizers
(saddle points of a Lagrangian): the merit is `g^T M g / 2` with the
preconditioner of the current linearization held fixed across the line
search, whose slope `(H d)^T M g` is negative for every MINRES iterate
without a curvature condition. The curvature exit is not used.

`report` gives the status (`NEWTON_MR_OK`, `_MAX_ITERATIONS`, `_BREAKDOWN`,
`_LINE_SEARCH`, `_EVALUATION`, `_INVALID_ARGUMENT`), Newton and MINRES
iteration counts, the largest MINRES count, curvature steps, backtracks,
evaluations, the last objective and gradient norms, and wall seconds of
linearization, MINRES and evaluation. A MINRES iterate at its cap or after
stagnation is used as an inexact step. A failed trial evaluation is a
rejected trial.
