# Contributing to fortopt

Start with the [developer guide](docs/developer/index.md) and
[verification](docs/developer/verification.md). Keep each change focused and
preserve existing optimizer state, callback and status-code contracts.

Both builds compile every file in `src/` and every `test/test_*.f90`:

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Debug
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
fpm test
```

Use `fpm test --target NAME` for affected tests. fortnum is pinned to one
commit in both `CMakeLists.txt` and `fpm.toml`; move both pins together.

Every algorithm has an independent behavioral oracle before it is marked
done: a hand-derived update, a convergence result for a known convex or
nonlinear problem, a finite-difference gradient check, an adjoint identity or
a high-precision reference. Tests that only inspect files or state fields do
not count. Performance gates record the metadata listed in
[ROADMAP.md](ROADMAP.md). Do not weaken these checks.

The library is MIT licensed and links no third-party code. Never vendor an
external solver or enable one by default. Weak-copyleft backends are loaded at
run time only, and GPL code runs only in a separate helper process; see
[licensing](docs/user/licensing.md).

Use explicit imports and argument intents, allocatable ownership and the
existing four-space style. Keep `.and.` and `.or.` expressions independent of
short-circuit evaluation.

Submit a focused pull request on GitHub. It lands through the merge queue as
one squashed commit once the checks of `.github/ci/check` pass.
