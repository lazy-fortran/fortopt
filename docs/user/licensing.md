---
title: Licensing
---

fortopt is MIT licensed and links no third-party code. Its only dependency,
fortnum, is MIT licensed as well.

Optional external solver backends are never vendored and never enabled by
default. Their licence decides how fortopt may reach them:

| Backend licence | Examples | Allowed form |
| --- | --- | --- |
| Permissive | MIT, BSD, Apache-2.0 | optional in-process backend |
| Weak copyleft | EPL-2.0 (Ipopt), LGPL, MPL-2.0, CeCILL-C | optional backend loaded at run time with `dlopen` from a shared library the user supplies, never linked at build time |
| Strong copyleft | GPL-2.0, GPL-3.0 | separate helper process only |

The GPL rule follows fortsparse, which reaches UMFPACK through a separate
helper executable ([fortsparse licensing](https://lazy-fortran.github.io/fortsparse/page/user/licensing.html)).
