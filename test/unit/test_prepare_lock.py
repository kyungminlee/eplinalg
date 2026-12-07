"""Two ``run_prepare`` calls on one stale staged tree must not interleave."""

import multiprocessing as mp
from pathlib import Path

from migrator import prepare
from migrator.prepare import STAMP_NAME, run_prepare, staged_root_for

N_FILES = 300


def _project(tmp_path: Path) -> Path:
    src = tmp_path / 'upstream'
    src.mkdir()
    for i in range(N_FILES):
        (src / f'dfile{i:03d}.f').write_text(
            '      SUBROUTINE DFOO\n      X = 1.0E0\n      END\n')
    recipe = tmp_path / 'demo.yaml'
    recipe.write_text(
        'library: demo\nlanguage: fortran\nsource_dir: upstream\n')
    return recipe


def _worker(recipe: str, root: str, barrier, results) -> None:
    barrier.wait()
    try:
        out = run_prepare(Path(recipe), Path(root))
        results.put(('ok', len(list(out.glob('*.f')))))
    except BaseException as e:   # noqa: BLE001 - reported to the parent
        results.put(('error', repr(e)))


def test_concurrent_prepare_does_not_interleave(tmp_path):
    recipe = _project(tmp_path)
    ctx = mp.get_context('fork')
    n = 4
    barrier, results = ctx.Barrier(n), ctx.Queue()
    procs = [ctx.Process(target=_worker,
                         args=(str(recipe), str(tmp_path), barrier, results))
             for _ in range(n)]
    for p in procs:
        p.start()
    got = [results.get(timeout=120) for _ in procs]
    for p in procs:
        p.join()
    assert got == [('ok', N_FILES)] * n
    assert (staged_root_for(tmp_path, 'demo') / STAMP_NAME).exists()


def test_lock_file_sits_beside_the_staged_tree(tmp_path):
    root = staged_root_for(tmp_path, 'demo')
    with prepare._stage_lock(root):
        assert (root.parent / '.demo.lock').exists()
        assert not root.exists()
