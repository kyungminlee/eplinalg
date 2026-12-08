"""``LIBRARY_ORDER`` — the staging order of the unified CMake project.

The list is hand-maintained and documented as topologically sorted. A
recipe added without an entry is silently never staged, and an entry
placed before one of its ``depends`` is migrated before the symbols it
needs have been scanned.
"""

from pathlib import Path

import yaml

from migrator.staging import LIBRARY_ORDER

RECIPES = Path(__file__).resolve().parents[2] / 'codegen' / 'recipes'


def _depends(recipe_file):
    data = yaml.safe_load((RECIPES / recipe_file).read_text())
    return data.get('depends') or []


def test_names_and_recipe_files_are_unique():
    names = [n for n, _ in LIBRARY_ORDER]
    files = [r for _, r in LIBRARY_ORDER]
    assert len(set(names)) == len(names)
    assert len(set(files)) == len(files)


def test_every_recipe_is_listed_and_every_entry_exists():
    on_disk = {p.name for p in RECIPES.glob('*.yaml')}
    assert {r for _, r in LIBRARY_ORDER} == on_disk


def test_entry_name_is_the_recipe_stem():
    for name, recipe_file in LIBRARY_ORDER:
        assert recipe_file == f'{name}.yaml'


def test_every_dependency_is_staged_first():
    seen = set()
    for _, recipe_file in LIBRARY_ORDER:
        missing = [d for d in _depends(recipe_file) if d not in seen]
        assert not missing, f'{recipe_file} is ordered before {missing}'
        seen.add(recipe_file)
