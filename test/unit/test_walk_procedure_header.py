"""walk_procedure_header: where a procedure header ends relative to CPP."""

from migrator.fortran.lex import walk_procedure_header
from migrator.fortran.use_inject import insert_use_multifloats
from migrator.target_mode import load_target


def _end(src: str) -> int:
    return walk_procedure_header(src.splitlines(keepends=True), 0)


def test_guard_after_a_complete_header_is_not_part_of_it():
    src = ('      SUBROUTINE FOO(A, B)\n'
           '#if defined(_OPENMP)\n'
           '      use omp_lib\n'
           '#endif\n'
           '      INTEGER A, B\n')
    assert _end(src) == 1


def test_header_split_across_cpp_branches_is_consumed():
    src = ('      SUBROUTINE FOO(A,\n'
           '#if defined(metis)\n'
           '     &     B,\n'
           '#endif\n'
           '     &     C)\n'
           '      INTEGER A\n')
    assert _end(src) == 5


def test_continuation_resuming_after_a_directive_is_consumed():
    src = ('      INTEGER FUNCTION FOO(A)\n'
           '#if defined(X)\n'
           '     &     RESULT(R)\n'
           '#endif\n'
           '      INTEGER A\n')
    assert _end(src) == 4


def test_free_form_ampersand_before_a_directive_is_consumed():
    src = ('subroutine foo(a, &\n'
           '#if defined(X)\n'
           '    b, &\n'
           '#endif\n'
           '    c)\n'
           '  integer a\n')
    assert _end(src) == 5


def test_trailing_directive_at_end_of_file():
    assert _end('      SUBROUTINE FOO(A)\n#if defined(X)\n') == 1


def test_use_is_inserted_before_the_guard():
    src = ('      SUBROUTINE FOO(A)\n'
           '#if defined(_OPENMP)\n'
           '      use omp_lib\n'
           '#endif\n'
           '      DOUBLE PRECISION A\n'
           '      END\n')
    out = insert_use_multifloats(src, load_target('multifloats')).splitlines()
    assert out[0].strip() == 'SUBROUTINE FOO(A)'
    assert out[1].strip().upper().startswith('USE MULTIFLOATS')
    assert out[2] == '#if defined(_OPENMP)'
