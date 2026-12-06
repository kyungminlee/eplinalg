"""Pin the hand-kept restatements of the target set to codegen/targets/*.yaml."""
import re
from pathlib import Path

from migrator.cli_common import LA_SUFFIXES
from migrator.target_mode import load_target

ROOT = Path(__file__).resolve().parents[2]


def _yaml_suffixes() -> set[str]:
    targets = (ROOT / 'codegen' / 'targets').glob('*.yaml')
    return {load_target(str(p)).la_constants_suffix.lower() for p in targets} - {''}


def test_la_suffixes_match_target_yamls():
    assert set(LA_SUFFIXES) == _yaml_suffixes()


def test_cmake_lapack_exclude_regex_names_every_helper_pair():
    text = (ROOT / 'cmake' / 'CMakeLists.txt').read_text()
    m = re.search(r'add_standard_fortran_library\(lapack\s+\S+\s+EXCLUDE_REGEX "/\(([^)]*)\)', text)
    assert m, 'LAPACK EXCLUDE_REGEX not found'
    stems = set(m.group(1).split('|'))
    helpers = {s for s in stems if s.startswith('la_')}
    assert helpers == {f'la_{base}{sfx}' for base in ('constants', 'xisnan')
                       for sfx in _yaml_suffixes()}
