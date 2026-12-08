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


def _helper_stems(directory: Path) -> set[str]:
    return {p.stem.lower() for p in directory.iterdir()
            if re.fullmatch(r'la_(constants|xisnan)_\w+', p.stem.lower())}


def test_every_target_has_its_helper_pair_in_the_recipe_extras():
    extras = ROOT / 'codegen' / 'recipes' / 'lapack' / 'extras'
    assert _helper_stems(extras) == {
        f'la_{base}{sfx}' for base in ('constants', 'xisnan')
        for sfx in _yaml_suffixes()}


def test_vendored_lapack_carries_no_helper_pair():
    """The standard ``lapack`` archive globs this directory unfiltered;
    a per-target module left here would be compiled into it."""
    assert _helper_stems(ROOT / 'extern' / 'lapack-3.12.1' / 'SRC') == set()
