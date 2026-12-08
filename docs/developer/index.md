---
title: Developer guide
ordered_subpage: verification.md
---

## Build and test

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Debug
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

```sh
fpm test
```

Both builds compile every file in `src/` and every `test/test_*.f90`, so a new
module or test needs no build-file edit. fortnum is pinned to the same commit
in `CMakeLists.txt` and `fpm.toml`.

The merge queue runs [.github/ci/check](https://github.com/lazy-fortran/fortopt/blob/main/.github/ci/check):
`fo test` on the tests a change affects and the full CTest suite. The nightly
run tests everything with `fo test --all`.

## Documentation

This site is built by `fo doc` with [fdoc](https://github.com/lazy-fortran/fdoc)
from `docs/` and the doc comments in `src/`. The configuration is
`[extra.fdoc]` in `fpm.toml`.

## Contributing

Rules for changes, tests and licences are in
[CONTRIBUTING.md](https://github.com/lazy-fortran/fortopt/blob/main/CONTRIBUTING.md).
