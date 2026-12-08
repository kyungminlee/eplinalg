"""The generated MUMPS C headers follow the vendored upstream headers."""
import re
from pathlib import Path

import pytest

from migrator.mumps_c_headers import (
    _ctypes, bridge_callbacks, consumer_header, extended_types_header,
    write_mumps_c_headers)
from migrator.target_mode import load_target

ROOT = Path(__file__).resolve().parents[2]
MUMPS = ROOT / 'extern' / 'MUMPS_5.9.2'
TARGETS = ('kind10', 'kind16', 'multifloats')


def _struct_fields(text: str, struc: str) -> list[str]:
    """Declarator text of the struct ending in ``} <struc>;``, comments dropped."""
    end = text.index('} ' + struc + ';')
    start = text.rindex('typedef struct {', 0, end)
    code = re.sub(r'/\*.*?\*/', '',
                  text[start + len('typedef struct {'):end], flags=re.S)
    return [' '.join(stmt.split()) for stmt in code.split(';') if stmt.strip()]


@pytest.mark.parametrize('target', TARGETS)
@pytest.mark.parametrize('arith', ['d', 'z'])
def test_consumer_struct_is_upstream_struct_renamed(target, arith):
    tm = load_target(target)
    prefix = tm.prefix_map['R' if arith == 'd' else 'C']
    upstream = (MUMPS / 'include' / f'{arith}mumps_c.h').read_text()
    out = consumer_header(upstream, arith, prefix, _ctypes(tm),
                          f'{arith}mumps_c.h')

    A, P = arith.upper(), prefix.upper()
    want = [f.replace(f'{A}MUMPS_', f'{P}MUMPS_')
            for f in _struct_fields(upstream, f'{A}MUMPS_STRUC_C')]
    assert _struct_fields(out, f'{P}MUMPS_STRUC_C') == want
    assert f'{prefix.lower()}mumps_c(' in out
    # Self-contained: no upstream types header, no leftover upstream prefix.
    assert '#include "mumps_c_types.h"' not in out
    assert not re.search(rf'\b{A}MUMPS_|\b{arith}mumps_c\(', out)


def test_consumer_header_rejects_reshaped_upstream():
    tm = load_target('kind16')
    upstream = (MUMPS / 'include' / 'dmumps_c.h').read_text()
    for gone in ('#include "mumps_c_types.h"', '} DMUMPS_STRUC_C;',
                 '#define MUMPS_VERSION'):
        with pytest.raises(ValueError):
            consumer_header(upstream.replace(gone, ''), 'd', 'q',
                            _ctypes(tm), 'dmumps_c.h')


def test_bridge_callbacks_cover_every_f_sym_arith_use():
    src = (MUMPS / 'src' / 'mumps_c.c').read_text()
    names = bridge_callbacks(src)
    # Every use outside the comment and the macro's own definitions.
    used = set(re.findall(r'F_SYM_ARITH\(\s*(\w+)\s*,', src))
    assert set(names) == used - {'f77', 'set_tmp_ptr', 'lower_case', 'xxx'}
    assert len(names) == 13
    header = extended_types_header(_ctypes(load_target('kind16')),
                                   'q', 'x', names, '5.9.2')
    for n in names:
        assert f'#define dmumps_{n}_' in header
        assert f'#define zmumps_{n}_' in header
    with pytest.raises(ValueError):
        bridge_callbacks('int main(void) { return 0; }')


@pytest.mark.parametrize('target', TARGETS)
def test_write_mumps_c_headers(tmp_path, target):
    tm = load_target(target)
    (tmp_path / '_mumps_upstream_include').mkdir()
    (tmp_path / '_mumps_upstream_src').mkdir()
    for a in 'dz':
        (tmp_path / '_mumps_upstream_include' / f'{a}mumps_c.h').write_text(
            (MUMPS / 'include' / f'{a}mumps_c.h').read_text())
    for f in ('mumps_c.c', 'mumps_int_def32_h.in'):
        (tmp_path / '_mumps_upstream_src' / f).write_text(
            (MUMPS / 'src' / f).read_text())

    out = write_mumps_c_headers(tmp_path, tm)
    r, c = tm.prefix_map['R'].lower(), tm.prefix_map['C'].lower()
    assert sorted(p.name for p in out.iterdir()) == sorted(
        [f'{r}mumps_c.h', f'{c}mumps_c.h', 'mumps_c_types_extended.h',
         'mumps_int_def.h'])
    assert 'MUMPS_INTSIZE32' in (out / 'mumps_int_def.h').read_text()


def test_target_without_mumps_c_section_is_an_error():
    with pytest.raises(ValueError, match='mumps_c'):
        _ctypes(load_target('kind8'))
