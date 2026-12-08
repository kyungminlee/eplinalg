"""Tests for ``c_migrator._apply_header_patches`` — recipe-driven header
insertions. A patch whose anchor is gone from the upstream header must
stop staging: skipping it silently ships a header without the insert.
"""

import pytest

from migrator.c_migrator import _apply_header_patches


def _header(tmp_path, text='#define A 1\n#define B 2\n'):
    (tmp_path / 'h.h').write_text(text)
    return tmp_path / 'h.h'


def test_after_inserts_on_the_next_line(tmp_path):
    h = _header(tmp_path)
    _apply_header_patches(
        tmp_path, [{'file': 'h.h', 'after': '#define A 1', 'insert': 'X'}], {})
    assert h.read_text() == '#define A 1\nX\n#define B 2\n'


def test_before_inserts_on_the_previous_line(tmp_path):
    h = _header(tmp_path)
    _apply_header_patches(
        tmp_path, [{'file': 'h.h', 'before': '#define B 2', 'insert': 'X'}], {})
    assert h.read_text() == '#define A 1\nX\n#define B 2\n'


def test_second_application_is_a_no_op(tmp_path):
    h = _header(tmp_path)
    patch = [{'file': 'h.h', 'after': '#define A 1', 'insert': 'X'}]
    _apply_header_patches(tmp_path, patch, {})
    once = h.read_text()
    _apply_header_patches(tmp_path, patch, {})
    assert h.read_text() == once


def test_missing_anchor_raises(tmp_path):
    _header(tmp_path)
    with pytest.raises(ValueError, match='anchor .* not found'):
        _apply_header_patches(
            tmp_path, [{'file': 'h.h', 'after': '#define C 3', 'insert': 'X'}],
            {})


def test_patch_without_a_position_raises(tmp_path):
    _header(tmp_path)
    with pytest.raises(ValueError, match='needs one of'):
        _apply_header_patches(tmp_path, [{'file': 'h.h', 'insert': 'X'}], {})
