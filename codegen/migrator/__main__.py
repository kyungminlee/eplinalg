"""CLI entry point for the general-purpose migration pipeline.

Usage (from the repository root):
    uv run python -m migrator migrate  codegen/recipes/blas.yaml output/ --target kind16
    uv run python -m migrator verify   output/
    uv run python -m migrator run      codegen/recipes/blas.yaml work/ --target kind16
    uv run python -m migrator stage    /tmp/staging --target multifloats
"""

import argparse
import re
import sys
from pathlib import Path

from .divergence_report import run_divergence_report
from .pipeline import run_migration
from .prepare import run_prepare, verify_patches
from .cli_common import DEFAULT_TARGET, get_target_mode, parser_args
from .fortran.lex import is_comment_line
from .staging import cmd_stage


def cmd_verify_patches(args):
    """Symmetric-patch CI check.

    Exits non-zero with one error per patch whose hunks touch a
    precision-prefixed file without touching all four siblings.
    Allow-list patches that should stay asymmetric in the recipe's
    ``asymmetric_patches:`` field.
    """
    errors = verify_patches(args.recipe, project_root=args.project_root)
    if errors:
        for e in errors:
            print(e, file=sys.stderr)
        return 1
    print(f'{args.recipe.name}: all patches symmetric')
    return 0


def cmd_prepare(args):
    """Stage upstream sources and apply the recipe's patch list.

    Output goes to ``<project_root>/build/staged-sources/<library>/`` and
    is idempotent: a ``.prepared.stamp`` file inside the staged tree
    short-circuits when no listed patch is newer than the stamp. Pass
    ``--rebuild`` to wipe and re-stage.
    """
    staged_root = run_prepare(
        recipe_path=args.recipe,
        project_root=args.project_root,
        rebuild=args.rebuild,
    )
    print(f'Staged: {staged_root}')


def cmd_migrate(args):
    """Run the migration step."""
    parser, parser_cmd = parser_args(args)
    target = get_target_mode(args)
    run_migration(
        recipe_path=args.recipe,
        output_dir=args.output_dir,
        target_mode=target,
        dry_run=args.dry_run,
        project_root=args.project_root,
        parser=parser,
        parser_cmd=parser_cmd,
    )


# Diff-presentation defaults. Shared by the ``diverge`` subparser and by
# ``_run_diverge``'s keyword defaults, so callers that bypass argparse
# (``cmd_run``) behave like a bare ``migrator diverge`` invocation
# without the two spellings drifting apart.
_DIVERGE_CONTEXT = 8
_DIVERGE_MAX_WIDTH = 200


def _run_diverge(recipe: Path, target_mode, project_root: Path | None,
                 parser: str | None, parser_cmd: str | None,
                 no_whitelist: bool = False,
                 grep: str | None = None, exclude: str | None = None,
                 context: int = _DIVERGE_CONTEXT, full: bool = False,
                 max_width: int = _DIVERGE_MAX_WIDTH) -> int:
    """Report every co-family pair whose migrated text differs."""
    report = run_divergence_report(
        recipe_path=recipe,
        target_mode=target_mode,
        project_root=project_root,
        parser=parser,
        parser_cmd=parser_cmd,
        apply_whitelist=not no_whitelist,
    )
    total = len(report)
    # Optional filtering on diff content.
    try:
        if grep:
            pat = re.compile(grep, re.IGNORECASE)
            report = [r for r in report if any(pat.search(l) for l in r['diff'])]
        if exclude:
            pat = re.compile(exclude, re.IGNORECASE)
            report = [r for r in report if not any(pat.search(l) for l in r['diff'])]
    except re.error as exc:
        print(f'error: invalid regex: {exc}', file=sys.stderr)
        return 2

    for entry in report:
        header = (f'### {entry["other"]} vs {entry["canonical"]}'
                  f' → {entry["target"]} (+{len(entry["diff"])})')
        print(header)
        diff = entry['diff'] if full else entry['diff'][:context]
        for line in diff:
            print(line[:max_width])
        if not full and len(entry['diff']) > context:
            print(f'  ...{len(entry["diff"]) - context} more')
        print()

    shown = len(report)
    if grep or exclude:
        print(f'{shown} shown / {total} divergent pairs')
    else:
        print(f'{total} divergent pairs')
    return 1 if total else 0


def cmd_diverge(args):
    """Report every co-family pair whose migrated text differs."""
    parser, parser_cmd = parser_args(args)
    return _run_diverge(
        recipe=args.recipe,
        target_mode=get_target_mode(args),
        project_root=args.project_root,
        parser=parser,
        parser_cmd=parser_cmd,
        no_whitelist=getattr(args, 'no_whitelist', False),
        grep=args.grep,
        exclude=args.exclude,
        context=args.context,
        full=args.full,
        max_width=args.max_width,
    )


def _is_fixed_form_comment(line: str) -> bool:
    """A fixed-form line is a comment if its first character is C/c/*/!
    OR if its first non-whitespace character is ``!`` (the inline-comment
    marker can also start a whole-line comment when it stands alone).

    Deliberately a superset of :func:`migrator.fortran.lex.is_comment_line`
    (which only tests the column-1 marker): the column-overflow check in
    ``cmd_check`` must also ignore empty lines and indented ``!`` comments,
    which are code-irrelevant but can exceed column 72.
    """
    if not line:
        return True
    if is_comment_line(line):
        return True
    return line.lstrip().startswith('!')


def _is_free_form_comment(line: str) -> bool:
    return not line or line.lstrip().startswith('!')


# Patterns the ``verify`` subcommand rejects in migrated output. Named
# rather than inlined at the search site so the four checks below read as
# a list of policies.
_RESIDUAL_TYPE_FIXED_RE = re.compile(
    r'DOUBLE\s+PRECISION|COMPLEX\*16|COMPLEX\*8|DOUBLE\s+COMPLEX|REAL\*[48]',
    re.IGNORECASE)
_RESIDUAL_KIND1D0_RE = re.compile(r'kind\s*\(\s*1\.[de]0\s*\)', re.IGNORECASE)
_RESIDUAL_TYPE_FREE_RE = re.compile(r'\bdouble\s+precision\b', re.IGNORECASE)
_D_EXPONENT_LITERAL_RE = re.compile(r'[0-9]\.[0-9]*[Dd][+-]?[0-9]')
_WP_LITERAL_RE = re.compile(r'\d+\.\d*_wp', re.IGNORECASE)
_PARAM_OR_DATA_RE = re.compile(r'\s+(PARAMETER|DATA)\b', re.IGNORECASE)
_FP_VALUE_RE = re.compile(r'\d+\.\d*[DdEe][+-]?\d+|\d*\.\d+')

# Fixed-form source is limited to 72 significant columns.
_MAX_FIXED_FORM_COLUMN = 72


def _comment_predicate(path: Path):
    """The comment test matching a file's source form.

    ``.f``/``.F`` are fixed form, ``.f90``/``.F90`` free form.
    """
    return (_is_fixed_form_comment if path.suffix.lower() == '.f'
            else _is_free_form_comment)


def _strip_constructors(line: str, target_mode) -> str:
    """Remove target-type constructor wrappers from a line."""
    if not target_mode.real_constructor:
        return line
    ctor = re.escape(target_mode.real_constructor)
    line = re.sub(rf"{ctor}\(\s*'[^']*'\s*\)", '', line, flags=re.IGNORECASE)
    line = re.sub(rf'{ctor}\(\s*[^)]*\s*\)', '', line, flags=re.IGNORECASE)
    if target_mode.complex_constructor:
        cctor = re.escape(target_mode.complex_constructor)
        line = re.sub(rf"{cctor}\(\s*'[^']*'\s*\)", '', line, flags=re.IGNORECASE)
        line = re.sub(rf'{cctor}\(\s*[^)]*\s*\)', '', line, flags=re.IGNORECASE)
    return line


def _scan(files: list[Path], file_lines: dict[Path, list[str]],
          line_test) -> list[str]:
    """Format one finding per message ``line_test`` returns for a code line.

    ``line_test(line)`` returns an iterable of messages rather than a
    bool because the residual-type check reports a line that trips both
    of its patterns twice, which is what the hand-written loops did.
    Comment lines are skipped using the form implied by the extension.
    """
    findings = []
    for f in files:
        is_comment = _comment_predicate(f)
        for i, line in enumerate(file_lines[f], 1):
            if is_comment(line):
                continue
            findings.extend(f'  {f.name}:{i}: {msg}' for msg in line_test(line))
    return findings


def _report(title: str, findings: list[str]) -> int:
    """Print one check's section and return its issue count."""
    print(title)
    for finding in findings:
        print(finding)
    if not findings:
        print('  OK')
    print()
    return len(findings)


def _run_verify(output_dir: Path, target_mode) -> int:
    """Verify migrated output: residual types, literals, column width.

    Returns the number of issues found (0 = pass); the printed
    FAILED/PASSED summary happens here so ``cmd_run`` can continue
    past a failure while the ``verify`` subcommand exits non-zero.
    """
    out_dir = output_dir
    src_dir = out_dir / 'src'
    if not src_dir.is_dir():
        # Fall back to flat layout
        src_dir = out_dir

    f_files = sorted(list(src_dir.glob('*.f')) + list(src_dir.glob('*.F')))
    f90_files = sorted(list(src_dir.glob('*.f90')) + list(src_dir.glob('*.F90')))
    all_files = f_files + f90_files

    print(f'Verifying {len(all_files)} files in {src_dir}')
    print()

    # Read each file once and cache the splitlines result. Without this
    # cache cmd_verify did 3-4 separate read_text passes over every
    # source file in src_dir, dominating wall-time on big libraries.
    file_lines: dict[Path, list[str]] = {
        f: f.read_text(errors='replace').splitlines() for f in all_files
    }

    # Determine if the target uses module-based constructors
    is_constructor_based = target_mode.real_constructor is not None

    def stripped(line: str) -> str:
        return _strip_constructors(line, target_mode)

    def residual_type_fixed(line: str):
        if _RESIDUAL_TYPE_FIXED_RE.search(line):
            yield line.strip()

    def residual_type_free(line: str):
        # Two independent patterns, both reported: a line matching both
        # counts twice.
        if _RESIDUAL_KIND1D0_RE.search(line):
            yield line.strip()
        if _RESIDUAL_TYPE_FREE_RE.search(line):
            yield line.strip()

    def d_literal(line: str):
        if _D_EXPONENT_LITERAL_RE.search(stripped(line)):
            yield line.strip()

    def wp_literal(line: str):
        # In constructor mode, also reject _wp suffixed literals.
        if is_constructor_based and _WP_LITERAL_RE.search(stripped(line)):
            yield line.strip()

    def unconverted_fp_statement(line: str):
        if not _PARAM_OR_DATA_RE.match(line):
            return
        if _FP_VALUE_RE.search(stripped(line)):
            yield line.strip()

    def overlong(line: str):
        if len(line) > _MAX_FIXED_FORM_COLUMN:
            yield f'{len(line)} chars'

    errors = 0
    errors += _report(
        'Residual precision types (code lines):',
        _scan(f_files, file_lines, residual_type_fixed)
        + _scan(f90_files, file_lines, residual_type_free))
    errors += _report(
        'Residual D-exponent literals (code lines):',
        _scan(f_files, file_lines, d_literal)
        + _scan(f90_files, file_lines, wp_literal))
    if is_constructor_based:
        # Constructor-based target: residual unconverted FP PARAMETER /
        # DATA statements (those that mention a value-shaped numeric and
        # are not commented out).
        errors += _report(
            'Residual FP PARAMETER/DATA (code lines):',
            _scan(all_files, file_lines, unconverted_fp_statement))
    errors += _report(
        'Column overflow (code lines > 72 chars):',
        _scan(f_files, file_lines, overlong))

    if errors:
        print(f'FAILED: {errors} issue(s)')
    else:
        print('PASSED')
    return errors


def cmd_verify(args):
    """Verify migrated output: residual types, literals, column width."""
    if _run_verify(args.output_dir, get_target_mode(args)):
        sys.exit(1)


def cmd_run(args):
    """Run the checking pipeline: migrate → diverge → verify."""
    work_dir = args.work_dir
    output_dir = work_dir / 'output'
    src_dir = output_dir / 'src'
    src_dir.mkdir(parents=True, exist_ok=True)

    parser, parser_cmd = parser_args(args)
    target_mode = get_target_mode(args)

    print('=' * 60)
    print('  Step 1: Migrate')
    print('=' * 60)
    run_migration(
        recipe_path=args.recipe,
        output_dir=src_dir,
        target_mode=target_mode,
        dry_run=False,
        project_root=args.project_root,
        parser=parser,
        parser_cmd=parser_cmd,
    )

    print()
    print('=' * 60)
    print('  Step 2: Divergence')
    print('=' * 60)
    rc_diverge = _run_diverge(
        recipe=args.recipe,
        target_mode=target_mode,
        project_root=args.project_root,
        parser=parser,
        parser_cmd=parser_cmd,
    ) or 0

    print()
    print('=' * 60)
    print('  Step 3: Verify')
    print('=' * 60)
    rc_verify = 1 if _run_verify(output_dir, target_mode) else 0
    if rc_verify:
        print('Verify failed, continuing...')

    return rc_verify or rc_diverge


def _add_parser_args(p):
    """Add --parser and --parser-cmd arguments to a subparser."""
    p.add_argument(
        '--parser', default=None,
        choices=['flang', 'gfortran'],
        help='Parse tree backend for Fortran migration '
             '(default: regex-only, no compiler)')
    p.add_argument(
        '--parser-cmd', default=None,
        help='Explicit path to the parser compiler binary '
             '(overrides PATH lookup)')

def _add_target_args(p):
    p.add_argument('--target', type=str, default=DEFAULT_TARGET,
                   help='Target name (e.g. "multifloats", "kind16") or path to a target .yaml file')

def _add_recipe_arg(p):
    p.add_argument('recipe', type=Path, help='Recipe YAML file')

def _add_project_root_arg(p):
    p.add_argument('--project-root', type=Path, default=None,
                   help='Directory that recipe source paths and '
                        'build/staged-sources are resolved against '
                        '(default: this checkout). Targets are always '
                        "read from the migrator's own codegen/targets/")

def build_parser():
    parser = argparse.ArgumentParser(
        prog='migrator',
        description='General-purpose type migration for numerical libraries'
    )
    sub = parser.add_subparsers(dest='command', required=True)

    # --- prepare ---
    p = sub.add_parser(
        'prepare',
        help='Stage upstream sources for a recipe and apply its patch list',
    )
    _add_recipe_arg(p)
    _add_project_root_arg(p)
    p.add_argument('--rebuild', action='store_true',
                   help='Wipe and re-stage even if the cache stamp is fresh')
    p.set_defaults(func=cmd_prepare)

    # --- verify-patches ---
    p = sub.add_parser(
        'verify-patches',
        help='CI check: every patch that touches a precision-prefixed file '
             'must touch all four siblings (or be listed in '
             'asymmetric_patches:)',
    )
    _add_recipe_arg(p)
    _add_project_root_arg(p)
    p.set_defaults(func=cmd_verify_patches)

    # --- migrate ---
    p = sub.add_parser('migrate', help='Migrate source files')
    _add_recipe_arg(p)
    p.add_argument('output_dir', type=Path, help='Output directory')
    _add_target_args(p)
    p.add_argument('--dry-run', action='store_true')
    _add_project_root_arg(p)
    _add_parser_args(p)
    p.set_defaults(func=cmd_migrate)

    # --- diverge ---
    p = sub.add_parser('diverge',
                       help='Report co-family pairs with differing output')
    _add_recipe_arg(p)
    _add_target_args(p)
    _add_project_root_arg(p)
    p.add_argument('--grep', default=None,
                   help='Regex: only show entries with diff matching')
    p.add_argument('--exclude', default=None,
                   help='Regex: drop entries whose diff matches')
    p.add_argument('--context', type=int, default=_DIVERGE_CONTEXT,
                   help='Max diff lines per entry (default 8)')
    p.add_argument('--full', action='store_true',
                   help='Print full diff per entry (ignores --context)')
    p.add_argument('--max-width', type=int, default=_DIVERGE_MAX_WIDTH,
                   help='Truncate each diff line to this many chars')
    p.add_argument('--no-whitelist', action='store_true',
                   help='Bypass expected_divergences / defer_all_divergences '
                        'whitelist for this run')
    _add_parser_args(p)
    p.set_defaults(func=cmd_diverge)

    # --- verify ---
    p = sub.add_parser('verify', help='Verify migrated output')
    p.add_argument('output_dir', type=Path)
    _add_target_args(p)
    p.set_defaults(func=cmd_verify)

    # --- run (migrate + diverge + verify) ---
    p = sub.add_parser('run', help='Migrate one recipe, then report divergences and verify')
    _add_recipe_arg(p)
    p.add_argument('work_dir', type=Path, help='Working directory')
    _add_target_args(p)
    _add_project_root_arg(p)
    _add_parser_args(p)
    p.set_defaults(func=cmd_run)

    # --- stage (migrate all + unified cmake) ---
    p = sub.add_parser('stage',
                       help='Migrate all libraries into a staging directory '
                            'with a unified CMake build')
    p.add_argument('staging_dir', type=Path,
                   help='Output staging directory')
    _add_target_args(p)
    _add_project_root_arg(p)
    p.add_argument('--libraries', nargs='+', default=None,
                   help='Subset of libraries to migrate (default: all)')
    _add_parser_args(p)
    p.set_defaults(func=cmd_stage)

    return parser


def main():
    parser = build_parser()
    args = parser.parse_args()
    rc = args.func(args)
    if isinstance(rc, int) and rc != 0:
        sys.exit(rc)


if __name__ == '__main__':
    main()
