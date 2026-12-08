"""Tests for ``fortran.params.CppGuardStack`` — the cpp conditionals in
effect at a source line. cpp allows blanks between ``#`` and the
directive name, and MUMPS uses that spelling for nested conditionals.
"""

from migrator.fortran.params import CppGuardStack


def _wrap_after(*lines):
    guards = CppGuardStack()
    for line in lines:
        guards.feed(line + '\n')
    return guards.wrap('      X = 1\n')


def test_no_guard_leaves_the_assignment_alone():
    assert _wrap_after('      Y = 2') == '      X = 1\n'


def test_plain_if_wraps():
    assert _wrap_after('#if defined(A)') == (
        '#if defined(A)\n      X = 1\n#endif\n')


def test_spaced_if_wraps():
    assert _wrap_after('#   if defined(A)') == (
        '#if defined(A)\n      X = 1\n#endif\n')


def test_spaced_ifdef_else():
    assert _wrap_after('#  ifdef A', '#  else') == (
        '#if !((defined(A)))\n      X = 1\n#endif\n')


def test_spaced_endif_closes_a_plain_if():
    assert _wrap_after('#if defined(A)', '#  endif') == '      X = 1\n'


def test_nested_spaced_inside_plain():
    assert _wrap_after('#if defined(A)', '#  if defined(B)') == (
        '#if defined(A)\n#if defined(B)\n      X = 1\n#endif\n#endif\n')
