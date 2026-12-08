# tests/mumps — TODO

Resolved items have moved to `CHANGELOG.md`. The original 2026-04-29
"deferred test implementation plan" is closed: tests/CMakeLists.txt
ships, all 26 mumps ctests pass on every target under
`cmake --preset=linux-impi`, and `README.md` documents the run flow.

## D1 — MUMPS 5.8.2 doesn't validate bad inputs (sidestepped, monitoring)

Upstream MUMPS 5.8.2 crashes (SIGSEGV inside analysis or factorization)
on inputs the manual claims are rejected via `INFOG(1) < 0`:

- `id%N = -1` → SIGSEGV before any diagnostic.
- `id%IRN(1) = N + 5` or `id%JCN(1) = N + 3` → SIGSEGV inside
  `qmumps_validate_input_` or callees.
- Mismatched `NNZ` (e.g. `NNZ = 0` with non-empty IRN/JCN/A) → SIGSEGV
  during reformatting.

`target_mumps` exports `check_dmumps_input` / `check_zmumps_input`
plus `MIC_*` codes (see `tests/mumps/common/target_mumps_body.fypp`).
The wrapper layers above MUMPS without touching `id%INFOG(1)`. Tests
at `tests/mumps/fortran/test_{d,z}mumps_errors.f90` exercise BAD_N
(neg + zero), BAD_NNZ, BAD_IRN/JCN (high + zero), SIZE_MISMATCH, plus
a final valid-input pass that reaches MIC_OK and factors via JOB=6.

**Reopen condition**: when MUMPS upstream tightens validation and
returns the documented `INFOG(1) = -16` / `-6` codes, drop the wrapper
and let the tests check `INFOG(1)` directly.

**2026-12-08 — condition met on 5.9.1 for the configuration probed.**
The migrated kind16 real solver built from the vendored MUMPS 5.9.1
returns a code for every case above instead of crashing (`N = -1` /
`0` → `-16`; `NNZ = -1` / `0` → `-2`; `NNZ` too large → `-22`;
out-of-range `IRN(1)` / `JCN(1)` → warning `+1`, entry ignored), under
`libmpiseq` and Intel MPI np = 1, 2. Table and scope in
`doc/upstream-bugs/mumps.md`. Still to do before the wrapper can go:
repeat for the complex solver and for kind10 / multifloats, then
rewrite `test_{d,z}mumps_errors.f90` to assert these `INFOG` values.
