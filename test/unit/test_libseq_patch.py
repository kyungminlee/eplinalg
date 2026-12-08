"""libseq_patch: the datatype sentinel agrees with the C side.

libmpiseq encodes a derived MPI datatype handle as
``MPISEQ_DTYPE_TAG | size_in_bytes``. The tag is defined in
``src/mpiseq/mpiseq_dtype_tag.h`` for C and again in
``migrator/libseq_patch.py``, which bakes the resulting integers into
the MUMPS_COPY dispatch it adds to MUMPS's ``libseq/mpi.f``. Nothing
else ties the two definitions together.
"""

import re
from pathlib import Path

from migrator import libseq_patch

_ROOT = Path(__file__).resolve().parents[2]
_HEADER = _ROOT / 'src' / 'mpiseq' / 'mpiseq_dtype_tag.h'
_MF_MPI = _ROOT / 'src' / 'multifloats-mpi' / 'multifloats_mpi.cpp'
_MPI_F = _ROOT / 'extern' / 'MUMPS_5.9.2' / 'libseq' / 'mpi.f'


def _c_tag() -> int:
    m = re.search(r'^#define\s+MPISEQ_DTYPE_TAG\s+(0x[0-9A-Fa-f]+)U?\s*$',
                  _HEADER.read_text(), re.M)
    assert m, f'no MPISEQ_DTYPE_TAG define in {_HEADER}'
    return int(m.group(1), 16)


def _c_sizes() -> dict[str, int]:
    """Byte counts the C++ bridge passes to MPISEQ_DTYPE_SENTINEL."""
    found = dict(re.findall(
        r'mf_mpi_(float64x2|complex64x2)_f\s*=\s*MPISEQ_DTYPE_SENTINEL\((\d+)\)',
        _MF_MPI.read_text()))
    assert set(found) == {'float64x2', 'complex64x2'}, found
    return {k: int(v) for k, v in found.items()}


def test_tag_matches_the_c_header():
    assert libseq_patch._MPISEQ_DTYPE_TAG == _c_tag()


def test_sizes_match_the_multifloats_mpi_bridge():
    sizes = _c_sizes()
    assert libseq_patch._FLOAT64X2_BYTES == sizes['float64x2']
    assert libseq_patch._COMPLEX64X2_BYTES == sizes['complex64x2']


def test_dispatch_carries_the_handles_the_c_side_produces():
    """The patched upstream mpi.f compares DATATYPE with the C values."""
    upstream = _MPI_F.read_text()
    patched = libseq_patch._patch_mumps_copy_dispatch(upstream)
    assert patched != upstream
    tag, sizes = _c_tag(), _c_sizes()
    for kind, helper in (('float64x2', 'MUMPS_COPY_FLOAT64X2'),
                         ('complex64x2', 'MUMPS_COPY_COMPLEX64X2')):
        assert (f'      ELSE IF ( DATATYPE .EQ. {tag | sizes[kind]} ) THEN\n'
                f'      CALL {helper}( SENDBUF, RECVBUF, CNT, SS, RS )\n'
                ) in patched
