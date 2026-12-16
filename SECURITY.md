# Security policy

## Reporting a vulnerability

Please report security problems privately, through GitHub's
[private vulnerability reporting](https://github.com/intellecat/ephemera/security/advisories/new)
(the repository's Security tab, "Report a vulnerability"), not in a public
issue.  Include the version, the platform, and a data file or input that
shows the problem if you have one.

We aim to acknowledge a report within a week and to agree a disclosure date
with you once a fix is ready.

## What counts

Ephemera reads data files and numbers from its callers, so the most likely
problems are:

- memory errors, crashes or hangs caused by a crafted or damaged data file;
- memory errors or crashes caused by unusual input values (NaN, infinite or
  huge dates, out-of-range ids);
- a binding that passes input to the native library unsafely.

Wrong astronomical results are bugs, not security issues: please open a
normal issue for those.

## Supported versions

Security fixes go into the latest 1.x release, published as a patch
version on every channel (npm, PyPI, Swift Package Manager, JitPack).  Before
1.0, only the latest 0.x release is supported.

## Hardening

Every data file is checked against a CRC-32 and bounds-checked section by
section before use.  CI fuzzes the data loader and runs hostile-input tests
under AddressSanitizer and UBSan, and a multi-threaded test under
ThreadSanitizer (see `.github/workflows/sanitizers.yml`).
