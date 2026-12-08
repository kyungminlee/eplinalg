"""Recipe configuration loader.

Recipes are YAML files that describe a library's source layout and
migration parameters. The engine reads a recipe and performs the
appropriate migration.
"""

import sys
from dataclasses import MISSING, dataclass, field
from pathlib import Path

from .cli_common import recipe_project_root

try:
    import yaml
except ImportError:
    yaml = None  # type: ignore[assignment]


@dataclass
class RecipeConfig:
    """Configuration for a single library migration."""
    library: str
    language: str                     # "fortran" or "c"
    source_dir: Path
    extensions: list[str]
    # Source stems (uppercase, no extension) dropped from the
    # migration. Set inline with ``skip_files:``, from a recipe-relative
    # sidecar manifest with ``skip_files_manifest:`` (one stem per line,
    # ``#`` comments — the spelling for generated bulk lists, e.g.
    # XBLAS's 402 mixed-input-precision stems), or both: the two are
    # unioned.
    skip_files: set[str] = field(default_factory=set)
    copy_files: set[str] = field(default_factory=set)  # Copy unchanged (multi-precision utilities)
    # Source stems (uppercase, no extension) forced into the ``_common``
    # (family-independent) archive regardless of what the symbol scanner
    # assigned them. Mirror of ``copy_files`` (which forces PRECISION):
    # this forces COMMON. Used by BLACS to fold the integer BLACS entry
    # points (``igamx2d_`` …, family-independent: one copy serves e/y,
    # q/x, m/w) and the type-agnostic driver files the scanner failed to
    # tag as independent (``blacs_init_``, ``sys2blacs_``, ``BI_GetBuff``,
    # …) into ``blacs_common`` instead of leaking into the prefixed
    # ``eyblacs`` archive. Takes priority over the PRECISION default.
    force_common: set[str] = field(default_factory=set)
    # Source stems (uppercase, no extension) whose migrated output
    # should win as canonical, overriding the default D/Z-first
    # preference. Used to route around upstream bugs that live only
    # in the D or Z half of a precision pair (e.g. ScaLAPACK's
    # PZUNGQL / PZUNML2 call PB_TOPGET where they should call
    # PB_TOPSET; PCUNGQL / PCUNML2 have the correct restore).
    prefer_source: set[str] = field(default_factory=set)
    patches: list[str] = field(default_factory=list)
    depends: list[Path] = field(default_factory=list)  # Dependency recipe paths
    extra_symbol_dirs: list[Path] = field(default_factory=list)  # Extra dirs to scan for symbols
    # Individual files (outside ``source_dir``) to migrate in the same
    # pass as ``source_dir``. Each entry is a project-root-relative
    # path to a single ``.f``/``.f90``/``.F90``/``.c``/``.h`` file.
    # Used to pull in targeted leaf sources from shared directories
    # whose other contents belong to a different library — e.g.
    # LAPACK migrates ``INSTALL/dlamch.f`` without swallowing the
    # timer variants and test programs that live alongside it
    # (``INSTALL/droundup_lwork.f`` is deliberately not migrated;
    # the engine's ``_strip_roundup_lwork`` post-pass elides every
    # call site — see ``codegen/recipes/lapack.yaml``); PTZBLAS pulls in
    # ``TOOLS/zzdotc.f`` and ``TOOLS/zzdotu.f`` without claiming
    # the rest of ScaLAPACK's TOOLS/. The YAML-only key
    # ``extra_migrate_dirs`` is the directory-level spelling — the
    # loader expands each listed directory (minus its ``exclude``
    # stems) into this field, so downstream consumers see exactly the
    # per-file list a hand enumeration would produce.
    extra_migrate_files: list[Path] = field(default_factory=list)
    # Additional C source directories to *migrate* (not just scan) in
    # the same generic-rename-map pass as ``source_dir``. Used by PBLAS
    # to pull in the PTOOLS/ helper sources alongside the SRC/ entry
    # points so the cloned ddgemm.c entry points have a real
    # PB_Cddtypeset implementation to call. Files are flat-copied into
    # ``output_dir`` (no subdirectory mirroring) so include resolution
    # stays simple.
    extra_c_dirs: list[Path] = field(default_factory=list)
    # Additional Fortran source directories whose files are migrated in
    # the same pass as ``source_dir``. Used by MUMPS to pull in the
    # per-arithmetic header files under ``extern/MUMPS_5.9.2/include/``
    # (``dmumps_struc.h`` etc.), which are Fortran content despite the
    # ``.h`` extension and must be migrated so the ``INCLUDE`` statements
    # in ``dmumps_struc_def.F`` resolve against the renamed target file.
    # Files are flat-copied into ``output_dir`` (no subdir mirroring).
    extra_fortran_dirs: list[Path] = field(default_factory=list)
    # Additional C return types to recognize when scanning for function
    # definitions, as regex fragments (e.g. ``r'PBTYP_T\s*\*'``). Used
    # only when ``language == 'c'``; the default set in
    # ``symbol_scanner._C_DEFAULT_RETURN_TYPES`` is always included.
    c_return_types: list[str] = field(default_factory=list)
    # Extra library-specific C typedef renames applied after the
    # built-in double/float/SCOMPLEX/DCOMPLEX substitutions. Each entry
    # has ``from`` (list of source identifiers) and ``to`` (target
    # identifier). Both the ``to`` field and the inserted text in
    # ``header_patches`` support template substitution with the C
    # migrator's template_vars (``{REAL_TYPE}``, ``{COMPLEX_TYPE}``,
    # ``{C_REAL_TYPE}``, ``{RP}``, ``{CP}``, ``{RPU}``, ``{CPU}``).
    c_type_aliases: list[dict] = field(default_factory=list)
    # Pointer-cast aliases applied to copy-original C sources (those
    # that are precision-independent dispatchers, e.g. PB_Cconjg.c uses
    # ``((double*)CALPHA)[REAL_PART] = …`` switched on TYPE->type).
    # Each entry has ``from`` (list of full cast strings like
    # ``(double*)``) and ``to`` (the replacement, with template
    # substitution). Distinct from ``c_type_aliases`` because the
    # broad ``double → REAL_TYPE`` substitution would clobber the
    # SCPLX/DCPLX dispatch labels in those originals; pointer-cast
    # rewriting is needed for the kind-correct stride but the bare
    # ``double``/``float`` keywords must stay.
    c_pointer_cast_aliases: list[dict] = field(default_factory=list)
    # Insert new content into migrated headers. Used to define
    # library-specific extended-precision typedefs referenced by
    # c_type_aliases targets. Applied by
    # ``c_migrator._apply_header_patches``, which reads these keys:
    #
    #   ``file``    - path relative to the migrated output directory
    #                 (missing file → entry skipped).
    #   ``insert``  - the text to insert (template-substituted; an
    #                 entry whose text is already present is skipped,
    #                 so patching is idempotent).
    #   ``when``    - target gate, one of ``kind`` (any KIND target),
    #                 ``multifloats``, or an exact target_mode name;
    #                 absent means always applied.
    #
    # plus exactly one insertion-point key, checked in this order:
    #
    #   ``at_bof: true``    - prepend at file start.
    #   ``at_eof: true``    - append at file end.
    #   ``before: <line>``  - insert on the line before the anchor.
    #   ``after: <line>``   - insert on the line after the anchor.
    #
    # ``before``/``after`` take a literal anchor; an entry whose anchor
    # is absent from the file is skipped.
    header_patches: list[dict] = field(default_factory=list)
    # Target-gated verbatim file overrides. Structure:
    #
    #     overrides:
    #       <target_name>:
    #         src_dir: <path relative to recipe file>
    #         files:
    #           - <filename>
    #           - ...
    #
    # For the active target, each listed file is copied verbatim from
    # ``<recipe_dir>/<src_dir>/<filename>`` to ``<output_dir>/<filename>``
    # after the main C migration has produced clones and header patches,
    # so the override wins. Used for hand-written replacement kernels
    # that cannot be produced by regex substitution (e.g. BI_*vv* for
    # multifloats double-double arithmetic).
    overrides: dict = field(default_factory=dict)
    # Directory containing the recipe file, used to resolve paths in
    # ``overrides`` and similar recipe-relative references.
    recipe_dir: Path | None = None
    # Per-line "keep-kind" manifest: for each source filename (basename,
    # not stem — e.g. ``dana_aux.F``), the set of 1-based line numbers
    # whose ``DOUBLE PRECISION`` declarations must NOT be promoted.
    # Used by MUMPS, where ``DOUBLE PRECISION`` overloads "working
    # precision" and "arithmetic-agnostic DP" (timing, flop counters,
    # MPI_WTIME buffers, Scotch ABI). Generated by
    # ``scripts/mumps_sweep_keep_kind.py``. See ``codegen/recipes/README.md``.
    keep_kind_lines: dict[str, frozenset[int]] = field(default_factory=dict)
    # Post-migration module name rewrites applied to migrated Fortran
    # files only (copy_files / skip_files are untouched). Each entry
    # maps ``OLD_MODULE`` → ``NEW_MODULE``; both ``USE OLD_MODULE`` and
    # ``USE OLD_MODULE, ONLY: ...`` are rewritten. Used by MUMPS to
    # redirect migrated callers from the upstream ``MUMPS_MEMORY_MOD``
    # (kept verbatim via copy_files) to a hand-written
    # ``MUMPS_MEMORY_MOD_EP`` that adds extended-precision reallocators
    # without collapsing the original S/D/C/Z generic interface.
    module_renames: dict[str, str] = field(default_factory=dict)
    # Recipe-level forced rename entries, appended to the classifier's
    # rename map after family discovery. Used for precision-prefixed
    # symbols whose S/C sibling does not exist in the upstream source
    # (so the prefix classifier cannot pair them — ScaLAPACK's
    # ``pdlaiectb_/pdlaiectl_`` are the canonical example: the IEEE
    # big/little-endian Sturm-sequence helpers exist only for double
    # precision because the bit-shift sign trick they rely on is a
    # 64-bit-double-only hack). Each entry maps an upstream upper-cased
    # identifier to a target template that may reference {RP}/{CP}/
    # {RPU}/{CPU} via target template_vars. Applied to migrated output
    # (clones + caller bodies) but NOT to copy-original sources, so
    # the upstream (un-migrated) entry points keep their original
    # symbol names and link cleanly alongside the renamed clones.
    #
    # Calls into the ``ep_``-privatized support engine are declared with
    # the ``ep_renames:`` key instead of spelled out here — see
    # ``_load_ep_renames``, which resolves them against the
    # privatization manifest and merges them into this field.
    extra_renames: dict[str, str] = field(default_factory=dict)
    # Post-migration call-site cast injections, applied to migrated
    # Fortran output only (after intrinsic rewriting, so the injected
    # cast is not itself promoted). Keyed by source filename; each value
    # is a list of ``(find, wrap)`` pairs that rewrite every occurrence
    # of the literal ``find`` in that file's migrated text to
    # ``wrap(find)``. Used by MUMPS to restore the ``dble()`` down-cast
    # the upstream s/c drivers perform at the COMPUTE_GLOBAL_GAINS call
    # site but the canonical d/z drivers omit (RINFOG is DOUBLE there,
    # working precision after migration) — letting MUMPS_LR_STATS stay
    # verbatim and retiring the per-target mumps_lr_stats_ep bridge.
    call_arg_casts: dict[str, list[tuple[str, str]]] = field(
        default_factory=dict)
    # Convergence-report whitelist. Each stem (uppercased, no extension)
    # names the canonical (D/Z) member of a co-family pair whose
    # divergence is expected — typically because the two upstream halves
    # genuinely differ (BLAS sdot line-swap, srotmg constants, MINRGP
    # tuning split between S and D, etc.) or because a patch covers only
    # one half by design. Pairs whose canonical stem appears here are
    # filtered out of the convergence report and do NOT cause CI to fail.
    # See doc/upstream-bugs/ for individual entries.
    expected_divergences: set[str] = field(default_factory=set)
    # Coarse-grained whitelist: when True, every divergence in this
    # library is filtered out. Used for libraries where convergence is
    # currently dominated by migrator-internal asymmetries (PBLAS K&R
    # re-emergence, MUMPS kind-promotion, scalapack_c TYPE rename gap)
    # tracked separately. The fix is migrator-side; once the migrator
    # gap closes, switch the recipe back to enumerated
    # ``expected_divergences``.
    defer_all_divergences: bool = False
    # Route this C recipe through the legacy hardcoded-pattern C
    # migrator instead of the generic rename-map-driven cloner. Only
    # BLACS sets it: it carries MPI typedef patches, Bdef.h rewrites,
    # MPI_REAL16 check generation, and BLACS-specific Cd*/BI_d* routine
    # patterns that have no analogue in other C libraries. Every other C
    # recipe (PBLAS / ScaLAPACK_C / XBLAS / future libraries) leaves this
    # False and uses the cloner, whose prefix classifier discovers slot
    # positions empirically and is naming-convention-agnostic.
    legacy_c_migrator: bool = False
    # Patches under ``codegen/recipes/<lib>/patches/`` that touch only one half
    # of a co-family pair because the upstream sibling carries a
    # genuinely different bug shape (or no analogous bug). Listed here,
    # the symmetric-patch CI check (``migrator verify-patches``) skips
    # them; otherwise it fails when a precision-prefixed file is touched
    # without its siblings. Use this field for "real bug, S/C may need
    # its own future patch with a different fix" — periodically review
    # entries to see whether the sibling situation has changed.
    asymmetric_patches: list[str] = field(default_factory=list)
    # Symbol-privatization manifest: exact linker-level symbol names to
    # rename ``name`` → ``ep_name`` throughout the migrated output at
    # the end of the migration pass (see ``privatize.py``). Loaded from
    # the recipe-relative file named by the ``privatize_symbols:`` YAML
    # key (one name per line, ``#`` comments) — the shared manifest is
    # ``codegen/recipes/privatize_ep_symbols.txt``. Gives the extended-precision
    # stack a hermetic support engine whose symbols never collide with
    # MKL's identically-named, ABI-incompatible BLACS/PBLAS/ScaLAPACK
    # internals (task 44). Baseline stagings never run the migration
    # pipeline, so they are unaffected by construction.
    privatize_symbols: frozenset[str] = frozenset()
    # Patches that close a D↔S or Z↔C *cosmetic* asymmetry by stripping
    # upstream dead code (unused PARAMETER blocks, redundant CMPLX
    # casts, dead INTRINSIC entries, literal-style mismatches). The
    # sibling half is already in the post-patch shape — no S/C patch
    # is or will be needed. Same CI semantics as ``asymmetric_patches``
    # (skipped by symmetric check), but the separate field communicates
    # intent so reviewers don't waste time hunting for missing siblings.
    one_sided_cleanup: list[str] = field(default_factory=list)


# Top-level keys recognized by load_recipe(): the RecipeConfig fields a
# recipe can set, plus YAML-only spellings the loader maps to a
# differently-named field (``keep_kind_manifest`` is read from disk into
# ``keep_kind_lines``). Unknown keys are warned on load so that a typo
# (``copy-files`` vs ``copy_files``) doesn't silently default to empty
# and produce a partially-migrated tree.
_LOADER_ONLY_FIELDS: frozenset[str] = frozenset({
    'recipe_dir', 'keep_kind_lines',
})
_KNOWN_RECIPE_KEYS: frozenset[str] = (
    frozenset(RecipeConfig.__dataclass_fields__) - _LOADER_ONLY_FIELDS
) | frozenset({'keep_kind_manifest', 'extra_migrate_dirs',
               'skip_files_manifest', 'ep_renames'})

# Recipe keys load_recipe() normalizes explicitly (path resolution, case
# folding, manifest reads, per-entry parsing). Every other key in
# _KNOWN_RECIPE_KEYS is populated generically by _passthrough_fields(),
# so a new no-normalization RecipeConfig field is picked up on load
# automatically — previously each one needed a hand-written constructor
# line, and a forgotten line silently dropped the key to its default.
_NORMALIZED_KEYS: frozenset[str] = frozenset({
    'library', 'language', 'source_dir', 'extensions', 'skip_files',
    'copy_files', 'force_common', 'prefer_source', 'depends',
    'extra_symbol_dirs', 'extra_migrate_files', 'extra_c_dirs',
    'extra_fortran_dirs', 'module_renames', 'extra_renames',
    'call_arg_casts', 'expected_divergences', 'privatize_symbols',
    'keep_kind_manifest', 'extra_migrate_dirs', 'skip_files_manifest',
    'ep_renames',
})


def _passthrough_fields(data: dict) -> dict:
    """Constructor kwargs for the no-normalization recipe keys.

    Values are coerced through the field's declared container (list /
    dict / bool) so downstream code owns an independent copy; a key
    present with a null YAML value (``patches:``) keeps the field
    default, matching the ``data.get(..., default)`` lines this
    replaces.
    """
    kwargs: dict = {}
    fields = RecipeConfig.__dataclass_fields__
    for name in _KNOWN_RECIPE_KEYS - _NORMALIZED_KEYS:
        value = data.get(name)
        if value is None:
            continue
        fdef = fields[name]
        default = (fdef.default_factory()
                   if fdef.default_factory is not MISSING else fdef.default)
        if isinstance(default, bool):
            kwargs[name] = bool(value)
        elif isinstance(default, list):
            kwargs[name] = list(value)
        elif isinstance(default, dict):
            kwargs[name] = dict(value)
        else:
            kwargs[name] = value
    return kwargs


def _parse_call_arg_casts(
        raw: object) -> dict[str, list[tuple[str, str]]]:
    """Normalize the ``call_arg_casts:`` recipe field.

    Accepts a list of ``{file, find, wrap}`` mappings and groups them by
    source filename into ``{filename: [(find, wrap), ...]}``. Each entry
    rewrites the literal ``find`` to ``wrap(find)`` in that file's
    migrated output (see :attr:`RecipeConfig.call_arg_casts`).
    """
    out: dict[str, list[tuple[str, str]]] = {}
    for entry in (raw or []):
        fname = str(entry['file'])
        find = str(entry['find'])
        wrap = str(entry['wrap'])
        out.setdefault(fname, []).append((find, wrap))
    return out


def _validate_recipe_data(data, recipe_path: Path) -> None:
    """Reject a recipe that is not a mapping or is missing a required key.

    Unknown keys are only warned about — recipes are hand-written and a
    stale key should not stop a build.
    """
    if not isinstance(data, dict):
        raise ValueError(
            f'{recipe_path}: top-level YAML must be a mapping, '
            f'got {type(data).__name__}'
        )

    for required in ('library', 'language', 'source_dir'):
        if required not in data:
            raise KeyError(
                f'{recipe_path}: missing required recipe key {required!r}'
            )

    # ``asymmetric_patches:`` and ``one_sided_cleanup:`` classify names
    # that ``patches:`` also lists; the two spellings are only
    # meaningful together (prepare.verify_patches unions them into a
    # skip set without ever checking membership in ``patches:``). A
    # name left behind after its patch is dropped would silently
    # weaken the symmetric-patch CI check, so reject it at load.
    known_patches = set(data.get('patches') or [])
    for key in ('asymmetric_patches', 'one_sided_cleanup'):
        stale = sorted(set(data.get(key) or []) - known_patches)
        if stale:
            raise ValueError(
                f'{recipe_path}: {key}: names not listed under patches: '
                f'{stale!r}'
            )

    unknown = sorted(set(data) - _KNOWN_RECIPE_KEYS)
    if unknown:
        print(
            f'  warning: {recipe_path.name}: unknown recipe key(s) '
            f'{unknown!r}; ignored. (Known keys: {sorted(_KNOWN_RECIPE_KEYS)})',
            file=sys.stderr,
        )


def _expand_extra_migrate(data, project_root: Path,
                          extensions: list[str]) -> list[Path]:
    """``extra_migrate_files`` plus the expansion of ``extra_migrate_dirs``.

    ``extra_migrate_dirs`` is the directory-level spelling of
    ``extra_migrate_files``. Each entry is either a
    project-root-relative directory path or a mapping ``{dir: <path>,
    exclude: [<stem>, ...]}``; every file in the directory whose
    extension matches the recipe ``extensions`` is migrated except the
    excluded stems (matched case-insensitively, without extension).
    Non-recursive, mirroring the pipeline's own directory walk.
    Expansion happens at load time so every consumer (migration
    pipeline, standard-precision sibling collector, symbol classifier)
    sees the exact list a hand enumeration would produce.
    """
    extra_migrate = [project_root / p
                     for p in (data.get('extra_migrate_files') or [])]
    for entry in data.get('extra_migrate_dirs') or []:
        if isinstance(entry, dict):
            entry_dir = project_root / entry['dir']
            excluded = {str(s).upper() for s in (entry.get('exclude') or [])}
        else:
            entry_dir = project_root / entry
            excluded = set()
        extra_migrate.extend(sorted(
            p for p in entry_dir.iterdir()
            if p.is_file() and p.suffix.lower() in extensions
            and p.stem.upper() not in excluded
        ))
    return extra_migrate


def _manifest_entries(path: Path):
    """Yield the significant lines of a manifest: stripped, with blank
    lines and ``#`` comment lines dropped."""
    for entry in path.read_text().splitlines():
        entry = entry.strip()
        if entry and not entry.startswith('#'):
            yield entry


def _load_keep_kind(recipe_path: Path,
                    manifest_rel) -> dict[str, frozenset[int]]:
    """Read the keep-kind manifest, if the recipe names one.

    The manifest is a plain text file with one ``<path>:<lineno>`` entry
    per line; the path is ignored (we key by basename) and the lineno is
    1-based.
    """
    keep_kind_lines: dict[str, set[int]] = {}
    if manifest_rel:
        manifest_path = recipe_path.parent / manifest_rel
        for entry in _manifest_entries(manifest_path):
            path_str, _, lineno_str = entry.rpartition(':')
            if not path_str or not lineno_str:
                continue
            basename = Path(path_str).name
            keep_kind_lines.setdefault(basename, set()).add(int(lineno_str))
    return {k: frozenset(v) for k, v in keep_kind_lines.items()}


def _load_ep_renames(recipe_path: Path, spec) -> dict[str, str]:
    """Resolve the ``ep_renames:`` key into ``extra_renames`` entries.

    ``{manifest: <recipe-relative file>, symbols: [<FORTRAN_NAME>, ...]}``
    — each name becomes ``NAME → EP_NAME``, the source-level form of the
    ``name → ep_name`` privatization ``privatize.py`` applies to the
    recipes that carry ``privatize_symbols:``. For a recipe that calls
    into the privatized engine without being privatized itself (MUMPS),
    this consumes the manifest instead of restating the scheme: a name
    the manifest does not carry is a load error, not an undefined
    ``ep_<name>_`` at final executable link.
    """
    if not spec:
        return {}
    manifest = set(_manifest_entries(recipe_path.parent / spec['manifest']))
    renames: dict[str, str] = {}
    for name in spec['symbols']:
        name = str(name).upper()
        # Manifest entries are exact linker-level names; the Fortran
        # spelling of NAME is the gfortran-decorated ``name_``.
        if name.lower() + '_' not in manifest:
            raise ValueError(
                f'{recipe_path}: ep_renames: {name} is not privatized by '
                f'{spec["manifest"]}; the rename would emit calls to '
                f'ep_{name.lower()}_ with nothing defining it'
            )
        renames[name] = 'EP_' + name
    return renames


def _load_skip_manifest(recipe_path: Path, manifest_rel) -> set[str]:
    """Read the sidecar spelling of ``skip_files:``, if the recipe names
    one: one source stem per line, returned uppercased like the inline
    list."""
    if not manifest_rel:
        return set()
    manifest_path = recipe_path.parent / manifest_rel
    return {entry.upper() for entry in _manifest_entries(manifest_path)}


def _load_privatize(recipe_path: Path, privatize_rel) -> set[str]:
    """Read the symbol-privatization manifest, if the recipe names one:
    one exact linker-level symbol name per line."""
    if not privatize_rel:
        return set()
    privatize_path = recipe_path.parent / privatize_rel
    return set(_manifest_entries(privatize_path))


def load_recipe(recipe_path: Path,
                project_root: Path | None = None) -> RecipeConfig:
    """Load a recipe YAML file.

    Args:
        recipe_path: Path to the .yaml recipe file.
        project_root: Project root for resolving relative paths.
            Defaults to recipe_path's great-grandparent (codegen/recipes/x.yaml → repo root).
    """
    if yaml is None:
        raise ImportError(
            'PyYAML is required to load recipe configs. '
            'Install it with: pip install pyyaml'
        )

    if project_root is None:
        # codegen/recipes/*.yaml → project root is three levels up
        project_root = recipe_project_root(recipe_path)

    with open(recipe_path) as f:
        data = yaml.safe_load(f)

    _validate_recipe_data(data, recipe_path)

    source_dir = project_root / data['source_dir']
    extensions = [e.lower() for e in data.get('extensions', ['.f', '.f90'])]
    extra_migrate = _expand_extra_migrate(data, project_root, extensions)

    skip = (set(s.upper() for s in data.get('skip_files', []))
            | _load_skip_manifest(recipe_path,
                                  data.get('skip_files_manifest')))
    copy = set(s.upper() for s in data.get('copy_files', []))
    force_common = set(s.upper() for s in data.get('force_common', []))
    prefer = set(s.upper() for s in data.get('prefer_source', []))

    # Resolve dependency recipe paths relative to the recipe directory
    depends_raw = data.get('depends', [])
    depends = [recipe_path.parent / d for d in depends_raw]

    # Resolve extra symbol directories relative to the project root
    extra_dirs_raw = data.get('extra_symbol_dirs', [])
    extra_symbol_dirs = [project_root / d for d in extra_dirs_raw]

    keep_kind_frozen = _load_keep_kind(recipe_path,
                                       data.get('keep_kind_manifest'))
    privatize_names = _load_privatize(recipe_path,
                                      data.get('privatize_symbols'))

    extra_renames = {str(k).upper(): str(v)
                     for k, v in (data.get('extra_renames') or {}).items()}
    ep_renames = _load_ep_renames(recipe_path, data.get('ep_renames'))
    clash = sorted(set(ep_renames) & set(extra_renames))
    if clash:
        raise ValueError(
            f'{recipe_path}: {clash!r} renamed by both ep_renames: and '
            f'extra_renames:'
        )
    extra_renames.update(ep_renames)

    return RecipeConfig(
        library=data['library'],
        language=data['language'],
        source_dir=source_dir,
        extensions=extensions,
        skip_files=skip,
        copy_files=copy,
        force_common=force_common,
        prefer_source=prefer,
        depends=depends,
        extra_symbol_dirs=extra_symbol_dirs,
        extra_migrate_files=extra_migrate,
        recipe_dir=recipe_path.parent,
        extra_c_dirs=[project_root / d
                      for d in (data.get('extra_c_dirs') or [])],
        extra_fortran_dirs=[project_root / d
                            for d in (data.get('extra_fortran_dirs') or [])],
        keep_kind_lines=keep_kind_frozen,
        module_renames={
            str(k).upper(): str(v).upper()
            for k, v in (data.get('module_renames') or {}).items()
        },
        extra_renames=extra_renames,
        call_arg_casts=_parse_call_arg_casts(data.get('call_arg_casts')),
        expected_divergences={
            str(s).upper() for s in (data.get('expected_divergences') or [])
        },
        privatize_symbols=frozenset(privatize_names),
        **_passthrough_fields(data),
    )
