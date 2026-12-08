"""scripts/precision_report.py: the per-routine summary marks failures."""

import importlib.util
from pathlib import Path

_SCRIPT = Path(__file__).resolve().parents[2] / 'scripts' / 'precision_report.py'
_spec = importlib.util.spec_from_file_location('precision_report', _SCRIPT)
precision_report = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(precision_report)


def _case(name, err, tol, digits):
    return {'case': name, 'max_rel_err': err, 'tolerance': tol,
            'digits': digits, 'passed': err <= tol}


def _summary_row(cases):
    reports = [{'routine': 'dfoo', 'target': 'kind16', 'cases': cases}]
    by_routine, targets, _ = precision_report.prepare(reports)
    text = precision_report.render_summary(by_routine, targets)
    return next(l for l in text.splitlines() if l.startswith('| dfoo |'))


def test_failed_case_is_marked_even_when_it_is_not_the_worst_error():
    row = _summary_row([
        _case('loose', 1e-20, 1e-10, 20.0),   # worst error, passes
        _case('tight', 1e-25, 1e-30, 25.0),   # smaller error, fails
    ])
    assert '✗' in row
    assert precision_report.fmt_digits(20.0) in row


def test_all_cases_passing_is_not_marked():
    row = _summary_row([
        _case('a', 1e-20, 1e-10, 20.0),
        _case('b', 1e-25, 1e-10, 25.0),
    ])
    assert '✗' not in row
