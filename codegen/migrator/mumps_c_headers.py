"""Generate the MUMPS C-interface headers for an extended-precision target.

Upstream MUMPS ships ``dmumps_c.h`` / ``zmumps_c.h`` (the caller-facing
struct and prototype) and ``mumps_c.c`` (the bridge that copies that
struct into the Fortran one). For a migrated target the same bridge is
compiled with the arithmetic widened and the names moved to the target
prefix, so a C caller needs headers that describe exactly that layout.

These were once hand copies under ``test/integration/mumps/``; they
stayed at the MUMPS 5.8.2 struct layout after the vendored MUMPS moved to
5.9.1. They are now derived at stage time from the staged upstream
files, so the layout cannot drift from the bridge that is compiled.

Written into ``<staged>/_mumps_c_include/``:

  ``<r>mumps_c.h``, ``<c>mumps_c.h``
      Self-contained consumer headers (real and complex arithmetic):
      upstream ``dmumps_c.h`` / ``zmumps_c.h`` with the prefix renamed and
      ``#include "mumps_c_types.h"`` replaced by the few definitions the
      struct needs at the target's widths.
  ``mumps_c_types_extended.h``
      Force-included only into the ``mumps_c.c`` bridge objects. Includes
      upstream ``mumps_c_types.h`` and overrides the D/Z widths and the
      Fortran-callback symbol names.
  ``mumps_int_def.h``
      Upstream's 32-bit ``mumps_int_def32_h.in`` verbatim (upstream's own
      build generates this file from the template; the 64-bit variant is
      never built here).

Every anchor in the upstream text is checked: a MUMPS release that
reshapes these files makes staging fail instead of emitting a header
that silently disagrees with the bridge.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from .target_mode import TargetMode

STAGED_DIR = '_mumps_c_include'

_TYPES_INCLUDE = '#include "mumps_c_types.h"'
_VERSION_RE = re.compile(r'^#define\s+MUMPS_VERSION\s+"([^"]+)"', re.M)
_F_SYM_RE = re.compile(r'^\s*F_SYM_ARITH\(\s*(\w+)\s*,\s*(\w+)\s*\)', re.M)
# Bridge symbols cmake/EplinalgMumps.cmake already renames with -D on the
# bridge objects; everything else F_SYM_ARITH names is renamed here.
_RENAMED_BY_CMAKE = frozenset({'f77', 'set_tmp_ptr'})


@dataclass(frozen=True)
class _CTypes:
    """The ``mumps_c`` section of a target YAML."""
    description: str    # human text for comments
    guard: str          # include guard around the two typedefs
    real_name: str      # typedef name of the real scalar
    real_ctype: str     # C type expression the real typedef aliases
    complex_name: str   # typedef name of the {r, i} pair

    def typedefs(self) -> str:
        return (
            f'#ifndef {self.guard}\n'
            f'#define {self.guard}\n'
            f'typedef {self.real_ctype} {self.real_name};\n'
            f'typedef struct {{ {self.real_name} r, i; }} '
            f'{self.complex_name};\n'
            f'#endif\n'
        )


def _ctypes(target_mode: TargetMode) -> _CTypes:
    spec = target_mode.mumps_c
    if not spec:
        raise ValueError(
            f"target '{target_mode.name}' has no mumps_c section; it is "
            'required to generate the MUMPS C headers')
    try:
        return _CTypes(**{k: spec[k] for k in _CTypes.__dataclass_fields__})
    except KeyError as e:
        raise ValueError(
            f"target '{target_mode.name}': mumps_c lacks {e}") from None


def _replace_once(text: str, old: str, new: str, what: str) -> str:
    if text.count(old) != 1:
        raise ValueError(
            f'{what}: expected exactly one {old!r}, found {text.count(old)}')
    return text.replace(old, new)


def consumer_header(upstream: str, arith: str, prefix: str,
                    types: _CTypes, source_name: str) -> str:
    """Return ``<prefix>mumps_c.h`` derived from upstream ``<arith>mumps_c.h``.

    ``arith`` is ``'d'`` or ``'z'``; ``prefix`` the target's letter for
    that arithmetic. The struct body is upstream's, untouched apart from
    the prefix rename.
    """
    up, lo = prefix.upper(), prefix.lower()
    a_up, a_lo = arith.upper(), arith.lower()
    version = _VERSION_RE.search(upstream)
    if not version:
        raise ValueError(f'{source_name}: no MUMPS_VERSION define')
    for needed in (f'}} {a_up}MUMPS_STRUC_C;', f'{a_lo}mumps_c('):
        if needed not in upstream:
            raise ValueError(f'{source_name}: missing {needed!r}')

    scalar = types.real_name if a_lo == 'd' else types.complex_name
    widths = (
        '/* MUMPS_INT / MUMPS_INT8 as upstream mumps_c_types.h defines them\n'
        ' * (same mumps_int_def.h), without the S/C/D/Z widths, the\n'
        ' * mumps_complex typedefs or the MUMPS_ARITH_* flags. */\n'
        '#include <stdint.h>\n'
        '#include "mumps_int_def.h"\n'
        '#ifndef MUMPS_INT\n'
        '# ifdef MUMPS_INTSIZE64\n'
        '#  define MUMPS_INT int64_t\n'
        '# else\n'
        '#  define MUMPS_INT int\n'
        '# endif\n'
        '#endif\n'
        '#ifndef MUMPS_INT8\n'
        '# define MUMPS_INT8 int64_t\n'
        '#endif\n'
        '\n'
        f'/* Extended real / complex widths: {types.description}. */\n'
        f'{types.typedefs()}'
        f'#define {a_up}MUMPS_REAL    {types.real_name}\n'
        f'#define {a_up}MUMPS_COMPLEX {scalar}'
    )
    body = _replace_once(upstream, _TYPES_INCLUDE, widths, source_name)
    body = re.sub(rf'\b{a_up}MUMPS_', f'{up}MUMPS_', body)
    body = re.sub(rf'\b{a_lo}mumps_', f'{lo}mumps_', body)

    kind = 'real' if a_lo == 'd' else 'complex'
    banner = (
        '/*\n'
        f' * {lo}mumps_c.h — C interface of the migrated {lo}mumps archive\n'
        f' * ({types.description}; {kind} arithmetic).\n'
        ' *\n'
        f' * GENERATED by codegen/migrator/mumps_c_headers.py from MUMPS\n'
        f' * {version.group(1)} {source_name}; do not edit. The struct is\n'
        ' * upstream\'s with the prefix renamed, and its real / complex fields\n'
        ' * use the widths defined below, so it is ABI-identical to the bridge\n'
        ' * object (upstream mumps_c.c built with the same rename and\n'
        ' * mumps_c_types_extended.h force-included). Upstream\'s notice and\n'
        ' * license follow.\n'
        ' */\n'
    )
    return banner + body


def bridge_callbacks(mumps_c_source: str) -> list[str]:
    """Names ``mumps_c.c`` passes to ``F_SYM_ARITH`` that this header renames."""
    names = sorted({m.group(1) for m in _F_SYM_RE.finditer(mumps_c_source)}
                   - _RENAMED_BY_CMAKE)
    if not names:
        raise ValueError('mumps_c.c: no F_SYM_ARITH(...) uses found')
    return names


def extended_types_header(types: _CTypes, real_prefix: str,
                          complex_prefix: str, callbacks: list[str],
                          version: str) -> str:
    """Return ``mumps_c_types_extended.h`` (bridge-only force-include)."""
    r, c = real_prefix.lower(), complex_prefix.lower()
    width = max(len(n) for n in callbacks) + len('dmumps__') + 2
    renames = ''.join(
        f'#define {f"{a}mumps_{n}_":<{width}} {p}mumps_{n}_\n'
        for a, p in (('d', r), ('z', c)) for n in callbacks)
    return (
        '/*\n'
        ' * mumps_c_types_extended.h — widths and callback names for the\n'
        f' * migrated MUMPS C bridge ({types.description}).\n'
        ' *\n'
        ' * GENERATED by codegen/migrator/mumps_c_headers.py for MUMPS\n'
        f' * {version}; do not edit.\n'
        ' *\n'
        ' * Force-included (-include) only into the upstream mumps_c.c bridge\n'
        f' * objects, never by users of {r}mumps_c.h / {c}mumps_c.h. It pulls in\n'
        ' * upstream mumps_c_types.h (MUMPS_INT, MUMPS_ARITH_*), then overrides\n'
        ' * the plain-double D/Z widths so that upstream dmumps_c.h /\n'
        ' * zmumps_c.h, renamed by the build with -DDMUMPS_STRUC_C=..., lay out\n'
        ' * at the extended width.\n'
        ' */\n'
        '\n'
        '#ifndef MUMPS_C_TYPES_EXTENDED_H\n'
        '#define MUMPS_C_TYPES_EXTENDED_H\n'
        '\n'
        '#include "mumps_c_types.h"\n'
        '\n'
        f'{types.typedefs()}'
        '\n'
        '#undef  DMUMPS_REAL\n'
        '#undef  DMUMPS_COMPLEX\n'
        '#undef  ZMUMPS_REAL\n'
        '#undef  ZMUMPS_COMPLEX\n'
        f'#define DMUMPS_REAL    {types.real_name}\n'
        f'#define DMUMPS_COMPLEX {types.real_name}\n'
        f'#define ZMUMPS_REAL    {types.real_name}\n'
        f'#define ZMUMPS_COMPLEX {types.complex_name}\n'
        '\n'
        '/* Fortran-callback symbols. mumps_c.c defines these through\n'
        ' * F_SYM_ARITH(name,NAME), which with -DAdd_ pastes dmumps_name_ /\n'
        ' * zmumps_name_. The migrated Fortran calls them at the target\n'
        ' * prefix, and a pasted token is rescanned, so a #define on the final\n'
        ' * symbol retargets the definition. Both sets are defined for both\n'
        ' * bridge objects; the other arithmetic\'s set is never pasted. */\n'
        f'{renames}'
        '\n'
        '#endif /* MUMPS_C_TYPES_EXTENDED_H */\n'
    )


def write_mumps_c_headers(staging_dir: Path, target_mode: TargetMode) -> Path:
    """Generate the four headers into ``<staging_dir>/_mumps_c_include``.

    Reads the upstream files from the already staged
    ``_mumps_upstream_include`` / ``_mumps_upstream_src`` so the result
    matches what the staged tree compiles. Returns the output directory.
    """
    inc = staging_dir / '_mumps_upstream_include'
    src = staging_dir / '_mumps_upstream_src'
    types = _ctypes(target_mode)
    real_prefix = target_mode.prefix_map['R']
    complex_prefix = target_mode.prefix_map['C']

    out = staging_dir / STAGED_DIR
    out.mkdir(parents=True, exist_ok=True)
    version = None
    for arith, prefix in (('d', real_prefix), ('z', complex_prefix)):
        name = f'{arith}mumps_c.h'
        upstream = (inc / name).read_text()
        version = _VERSION_RE.search(upstream).group(1) \
            if _VERSION_RE.search(upstream) else None
        (out / f'{prefix.lower()}mumps_c.h').write_text(
            consumer_header(upstream, arith, prefix, types, name))
    callbacks = bridge_callbacks((src / 'mumps_c.c').read_text())
    (out / 'mumps_c_types_extended.h').write_text(
        extended_types_header(types, real_prefix, complex_prefix,
                              callbacks, version))
    (out / 'mumps_int_def.h').write_text(
        (src / 'mumps_int_def32_h.in').read_text())
    return out
