## New version submission

This release returns mmcif to CRAN after its archival on 2025-11-07.
Version 0.1.2 requires R 4.1.0 or later for the example syntax and adds
the missing package anchor to the `alabama::auglag()` link.

## Test environments

All R package checks reported zero errors and warnings. The sanitizer
checks reported no sanitizer diagnostics. The sanitizer and Valgrind
results are from an earlier 0.1.2 candidate.

- **Archive NOTE.** The CRAN incoming check identified a new submission
  from the archive.
- **PDF size NOTE.** The GCC sanitizer check lacked Ghostscript for the
  PDF size check.
- **OpenMP worker storage.** Valgrind reported possibly lost worker
  thread-local storage at exit. A standalone OpenMP program reproduced
  the trace.

**Test environment**

- Debian 13 (x86_64), R 4.5.3, GCC and GNU Fortran 15.3.0.
  `R CMD check --as-cran`. **Archive NOTE**.
- The following checks used `--no-manual --as-cran` with CRAN incoming
  checks disabled. Zero NOTEs.
  - Ubuntu 26.04.1 LTS (x86_64), R 4.5.3, R 4.6.2, and R-devel
    (2026-11-26 r90998), GCC and GNU Fortran 15.2.0.
  - macOS Tahoe 26.7.2 (arm64), R 4.6.2, Apple Clang 21.0.0, and GNU
    Fortran 14.2.0.
  - Windows Server 2025 (x86_64, build 26100), R 4.6.2 (UCRT),
    GCC and GNU Fortran 14.3.0.
- Ubuntu 26.04.1 LTS (x86_64), R-devel (2026-11-25 r90991), Clang and
  Flang 23.1.6. Both checks used `--no-manual --no-stop-on-test-error`.
  Zero NOTEs or sanitizer diagnostics.
  - The combined AddressSanitizer and UndefinedBehaviorSanitizer check
    disabled leak detection, allocation and deallocation mismatch checks,
    alignment checks, and floating-point division-by-zero checks.
  - The separate UndefinedBehaviorSanitizer check disabled function type
    checks.
- Fedora 44 (x86_64), R-devel (2026-11-25 r90991), GCC and GNU Fortran 16.2.1.
  - AddressSanitizer, UndefinedBehaviorSanitizer, and strict bounds checks
    with leak detection disabled. `--no-manual --no-build-vignettes --as-cran`.
    **PDF size NOTE**.
  - Valgrind 3.27.1 with `--track-origins=yes --leak-check=full` and one OpenBLAS
    thread. `--no-manual --use-valgrind --no-stop-on-test-error`. Zero NOTEs
    from the R package check. **OpenMP worker storage**.
