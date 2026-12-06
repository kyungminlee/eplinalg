"""BLACS-specific C migration: hardcoded d/z directory cloning,
Bdef.h ABI patching, and the MPI_REAL16 availability check module.
"""

import shutil
from pathlib import Path

from ..target_mode import TargetMode
from ..templates import build_sub_vars
from .clone import (
    classify_blacs_stem,
    clone_c_file,
    derive_routine_renames,
    logical_stem,
    rename_c_file,
)


def migrate_blacs_c_directory(src_dir: Path, output_dir: Path,
                              target_mode: TargetMode,
                              skip_files: set[str] | None = None) -> dict:
    """BLACS-specific C migration (original behavior).

    Reads from ``src_dir`` (the staged source tree, already patched).

    ``skip_files`` (uppercased logical stems, no trailing Fortran
    underscore) are dropped from the migrated output — used to remove the
    genuine S/C entry points (``sgesd2d_``, ``BI_cvvsum``, …) that the
    plain ``blacs`` standard archive and MKL already provide, so the
    migrated archive stays strictly extended-precision. Skipped stems
    are also never used as clone sources (they are S/C, not the D/Z the
    clone loops read), so dropping them cannot disturb the e/y clones.
    """
    _skip = skip_files or set()
    template_vars = build_sub_vars(target_mode)
    rp = template_vars['RP']
    cp = template_vars['CP']

    output_dir.mkdir(parents=True, exist_ok=True)

    sources = sorted(src_dir.iterdir())

    # Copy headers always; drop precision-prefixed .c originals (the
    # std archive owns the S/D/C/Z entry points); copy precision-
    # independent dispatcher .c files (BI_BlacsErr, BI_GetBuff,
    # blacs_setup_, ...). The
    # dispatchers ride in the migrated archive because callers reach
    # them through the BLACS-style symbol map; the std archive picks
    # them up too via the upstream source dir, but the linker only
    # ever pulls one definition (whichever resolves an undefined
    # symbol first), so duplication is benign and the migrated copies
    # match the precision the migrated bodies expect.
    def _is_blacs_precision_prefix(stem: str) -> bool:
        # Mirrors the d/z clone discovery in the loops below.
        return classify_blacs_stem(stem) is not None

    for f in sources:
        ext = f.suffix.lower()
        # ``skip_files`` drops genuine S/C sources from the migrated
        # output entirely (headers are never precision-specific, so they
        # are exempt). Match on the underscore-stripped, uppercased stem
        # to align with the recipe's logical-name convention.
        stem_upper = logical_stem(f.stem).upper()
        if ext == '.c' and stem_upper in _skip:
            continue
        if ext == '.h':
            shutil.copy2(f, output_dir / f.name)
        elif ext == '.c':
            if not _is_blacs_precision_prefix(f.stem):
                shutil.copy2(f, output_dir / f.name)

    cloned = []

    # d → real-extended, then z → complex-extended. The two passes are
    # kept in that order (rather than one interleaved pass) so the
    # ``cloned`` report lists every real clone before every complex one.
    for src_prefix, new_prefix in (('d', rp), ('z', cp)):
        for f in sources:
            if f.suffix.lower() != '.c':
                continue
            plan = classify_blacs_stem(f.stem)
            if plan is None or plan[0] != src_prefix:
                continue
            subs = plan[2]
            new_name = rename_c_file(f.name, src_prefix, new_prefix)
            if new_name == f.name:
                continue
            renames = derive_routine_renames(f.stem, Path(new_name).stem)
            clone_c_file(f, output_dir / new_name,
                         subs, template_vars, renames)
            cloned.append(f'{f.name} → {new_name}')

    # Patch Bdef.h with extended-precision type definitions and macros
    bdef_path = output_dir / 'Bdef.h'
    if bdef_path.exists():
        patch_bdef_header(bdef_path, target_mode, template_vars)

    return {
        'cloned': cloned,
        'divergences': [],
        'template_vars': template_vars,
        'split_headers': {},
    }


# The 11 BLACS user-facing routine suffixes (same for each type prefix).
_BLACS_ROUTINE_SUFFIXES = [
    'gesd2d', 'gerv2d', 'gebs2d', 'gebr2d',
    'trsd2d', 'trrv2d', 'trbs2d', 'trbr2d',
    'gsum2d', 'gamx2d', 'gamn2d',
]


def patch_bdef_header(bdef_path: Path, target_mode: TargetMode,
                      template_vars: dict[str, str]) -> None:
    """Add extended-precision type definitions and macros to Bdef.h."""
    rp = template_vars['RP']
    cp = template_vars['CP']
    real_type = template_vars['REAL_TYPE']      # e.g. QREAL / float64x2_t
    complex_type = template_vars['COMPLEX_TYPE']  # e.g. XCOMPLEX / complex128x2_t

    c_type = template_vars['C_REAL_TYPE']

    if target_mode.c_header_mode == 'include':
        # Module-based target: types come from an external header
        # (e.g. multifloats_bridge.h) which provides full operator
        # overloading via C++ templates.
        type_block = f"""
/*
 *  Companion types for migrated {rp}/{cp} routines.
 *  Provided by {target_mode.c_header}.
 */
#include "{target_mode.c_header}"

void BI_{rp}mvcopy(Int m, Int n, {real_type} *A, Int lda, {real_type} *buff);
void BI_{rp}vmcopy(Int m, Int n, {real_type} *A, Int lda, {real_type} *buff);
"""
    else:
        # typedef mode (KIND targets): emit primitive typedefs.
        type_block = f"""
/*
 *  Extended-precision types for migrated {{prefix}} routines.
 */
typedef {c_type} {real_type};
typedef struct {{{real_type} r, i;}} {complex_type};

void BI_{rp}mvcopy(Int m, Int n, {real_type} *A, Int lda, {real_type} *buff);
void BI_{rp}vmcopy(Int m, Int n, {real_type} *A, Int lda, {real_type} *buff);
""".replace('{prefix}', f'{rp}/{cp}')

    # --- Complex copy macros ---
    macro_block = f"""#define BI_{cp}mvcopy(m, n, A, lda, buff) \\
        BI_{rp}mvcopy(2*(m), (n), ({real_type} *) (A), 2*(lda), ({real_type} *) (buff))
#define BI_{cp}vmcopy(m, n, A, lda, buff) \\
        BI_{rp}vmcopy(2*(m), (n), ({real_type} *) (A), 2*(lda), ({real_type} *) (buff))
"""

    # --- Fortran name mangling defines ---
    def _mangling_block(prefix: str, transform) -> str:
        lines = []
        for suf in _BLACS_ROUTINE_SUFFIXES:
            src = f'{prefix}{suf}_'
            dst = transform(f'{prefix}{suf}')
            lines.append(f'#define {src:19s}{dst}')
        return '\n'.join(lines) + '\n'

    nochange_block = (_mangling_block(rp, lambda s: s) +
                      _mangling_block(cp, lambda s: s))
    upcase_block = (_mangling_block(rp, str.upper) +
                    _mangling_block(cp, str.upper))

    text = bdef_path.read_text(errors='replace')

    def _insert_after(text: str, anchor: str, addition: str) -> str:
        # A missing anchor would otherwise leave the header silently
        # unpatched and surface much later as a C compile error.
        if anchor not in text:
            raise ValueError(
                f'{bdef_path}: anchor not found, cannot patch: {anchor!r}')
        return text.replace(anchor, anchor + addition)

    # Insert type definitions after the DCOMPLEX/SCOMPLEX typedefs
    text = _insert_after(
        text, 'typedef struct {float r, i;} SCOMPLEX;\n', type_block)

    # Insert copy macros after the existing BI_zvmcopy macro
    zvmcopy_line = '#define BI_zvmcopy(m, n, A, lda, buff) \\\n        BI_dvmcopy(2*(m), (n), (double *) (A), 2*(lda), (double *) (buff))'
    text = _insert_after(text, zvmcopy_line, '\n' + macro_block)

    # Insert name mangling defines in NOCHANGE section (after zgamn2d)
    nochange_marker = '#define zgamn2d_   zgamn2d\n'
    text = _insert_after(text, nochange_marker, nochange_block)

    # Insert name mangling defines in UPCASE section (after ZGAMN2D)
    upcase_marker = '#define zgamn2d_   ZGAMN2D\n'
    text = _insert_after(text, upcase_marker, upcase_block)

    bdef_path.write_text(text)
