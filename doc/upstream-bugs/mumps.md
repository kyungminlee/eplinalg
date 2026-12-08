# Upstream bugs: MUMPS

*Last catalogued: 2026-05-11. See [`README.md`](README.md) for the cross-library
index, audit methodology, bug summary table, and how fixes are carried.*

This file collects MUMPS bugs. They were found in MUMPS 5.8.2, the
version vendored at the time; the tree now vendors 5.9.2
(`extern/MUMPS_5.9.2/`). The one entry below was re-checked against
5.9.1 on 2026-12-08 and **does not reproduce there**, nor on 5.9.2 —
see "Status on 5.9.1" in the entry. The 5.8.2 source is in git history. LAPACK and ScaLAPACK bugs are
catalogued in [`lapack.md`](lapack.md) and
[`scalapack.md`](scalapack.md) respectively.

## MUMPS 5.8.2: bad-input cases SIGSEGV instead of returning `INFOG(1) < 0`

**Status on 5.9.1 (re-checked 2026-12-08): not reproduced.** Each case
below was fed to the migrated kind16 real solver (`qmumps`, built from
the vendored 5.9.1) on the 4×4 dense problem the error tests use, as a
single `JOB=6` call after `JOB=-1`, in three configurations:
sequential (`libmpiseq`), Intel MPI `np=1`, and Intel MPI `np=2`.
No run crashed, and the three configurations agree:

| input                         | `INFOG(1)` | `INFOG(2)` |
|-------------------------------|-----------:|-----------:|
| valid                         |          0 |          0 |
| `N = -1`                      |        -16 |         -1 |
| `N = 0`                       |        -16 |          0 |
| `NNZ = -1`                    |         -2 |          0 |
| `NNZ = 0`                     |         -2 |          0 |
| `NNZ` = actual + 100          |        -22 |          1 |
| `IRN(1) = N + 5`              |         +1 |          1 |
| `IRN(1) = 0`                  |         +1 |          1 |
| `JCN(1) = N + 3`              |         +1 |          1 |
| `JCN(1) = 0`                  |         +1 |          1 |

An out-of-range `IRN`/`JCN` entry is a warning (`+1`, one entry
ignored), not the `-6` this entry originally expected.

The same codes hold for the real and complex solvers of all three
targets (kind16, kind10, multifloats), under Intel MPI and `libmpiseq`:
`test/integration/mumps/fortran/test_{d,z}mumps_errors.f90` now hand
each bad input to the solver and assert `INFOG(1)` (they also cover
`IRN` one entry shorter than `NNZ`, which gives `-22`). The test-side
validation wrapper described under "Workaround" has been removed. Not
probed: the genuine `dmumps`/`zmumps`, other `JOB` sequences, and 5.8.2
itself — the original crash was not re-observed, only its absence on
5.9.1 is established.

**5.9.2 (2026-12-08):** the same error tests pass unchanged against the
vendored 5.9.2 on all three targets, so the codes above hold there too.
The sequential / `np=1` / `np=2` probe was not repeated.

The rest of this entry is the original 5.8.2 report, unchanged.

**Symptom.** The MUMPS user guide documents that input-validation
failures populate `id%INFOG(1)` with a negative error code (e.g.
`-16` for an invalid `N`, `-6` for IRN/JCN out of range) and return
control to the caller. In practice, MUMPS 5.8.2 SIGSEGVs on every
invalid-input case the differential-precision suite tried, before
any diagnostic is written. Concretely:

- `id%N = -1` (or `id%N = 0`) at JOB=1 — SIGSEGV inside analysis,
  no `INFOG(1)` set.
- `id%NNZ = -1` (negative count) — SIGSEGV during pattern setup.
- `id%IRN(1) = N + 5` (out-of-range row index, high) — SIGSEGV
  inside the input-reformatting path.
- `id%IRN(1) = 0` (out-of-range row index, low — zero is invalid
  under 1-based indexing) — same crash signature.
- `id%JCN(1) = N + 3` / `id%JCN(1) = 0` — symmetric to IRN.
- `id%NNZ` mismatched against the actual `IRN/JCN/A` sizes
  (e.g. `NNZ = 0` with non-empty arrays, or `NNZ` larger than
  what the arrays hold) — SIGSEGV during reformatting.

The crashes are unconditional: the analysis / pattern-setup code
doesn't bounds-check the user's IRN/JCN/N/NNZ before indexing into
internal work arrays sized from those same values, so a wrong value
either dereferences past the end of a fresh allocation or hits an
arena boundary.

**Root cause (inferred — not from upstream).** `*MUMPS_ANA_DRIVER`
and the IRN/JCN reformatters trust the assembled-format inputs the
user sets in the `id` struct. There is a `MUMPS_ANA_F_CHECK` (and
similar) helper internally, but it isn't invoked early enough — by
the time it would run, the analysis code has already indexed past
end-of-buffer using N or IRN values it never validated. So the
manual's promised `INFOG(1) < 0` return is a documented-but-unwired
contract: the validation pass exists in name but doesn't gate the
indexing it's supposed to protect.

**Affected files.** Symptom is observed at the `?MUMPS` driver
entry point; the actual crashing site varies per case (analysis
driver, IRN/JCN reformatter, pattern-set work-array sizing). All
under the MUMPS `src/` directory. Not narrowed to a specific
file because the workaround sidesteps the issue at the caller
rather than patching MUMPS internals.

**Workaround (removed 2026-12-08; described as it was).** Per
`test/integration/mumps/TODO.md` D1, the differential-precision wrapper at
`test/integration/mumps/common/target_mumps_body.fypp` exports
`check_dmumps_input` / `check_zmumps_input` that mirror the
documented validation contract before any `?MUMPS` call. They
return integer codes (`MIC_BAD_N`, `MIC_BAD_NNZ`, `MIC_BAD_IRN`,
`MIC_BAD_JCN`, `MIC_SIZE_MISMATCH`, `MIC_OK`). Tests at
`test/integration/mumps/fortran/test_{d,z}mumps_errors.f90` exercise each
class plus a final valid-input pass that reaches `MIC_OK` and
factors via `JOB=6` to confirm the wrapper isn't over-rejecting.
This is a *test-side* contract simulator — it lets us assert the
documented behavior without crashing the test harness, but does
not modify MUMPS itself. A real caller still has to pre-validate
their inputs externally to avoid the SIGSEGV.

**Why upstream's tests miss it.** MUMPS's own test drivers
(`*examples/`) feed valid matrices only. The validation contract
documented in the user guide is asserted by the prose, not by any
shipped test that passes a deliberately bad `id` struct and
checks `INFOG(1)`. So the gap between "documented" and "wired" is
invisible to the upstream test cycle.

**Upstream report.** Not yet filed.
