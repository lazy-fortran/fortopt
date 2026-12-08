# Contributor guidance

Read [CONTRIBUTING.md](CONTRIBUTING.md), [ROADMAP.md](ROADMAP.md) and
[verification](docs/developer/verification.md) before changing the library.

- Keep optimizer state in the optimizer types and the callback interfaces of
  `fortopt_objective`. Use fortnum kinds, status codes and linear algebra.
- Every algorithm needs an independent behavioral oracle before it is marked
  done, following the completion rules in ROADMAP.md.
- Keep the library MIT and free of linked third-party code
  ([licensing](docs/user/licensing.md)).
- Use the CMake/CTest checks and affected fpm tests; do not weaken gates.
- Preserve unrelated edits and state unsupported paths and verification limits.
