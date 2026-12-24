import csv
import types

from ersilia.publish.test.services.checks import CheckService
from ersilia.publish.test.services.constants import STATUS_CONFIGS


def _check_service(metadata=None):
    service = CheckService.__new__(CheckService)
    service.logger = types.SimpleNamespace(
        debug=lambda *a, **k: None,
        info=lambda *a, **k: None,
        error=lambda *a, **k: None,
        warning=lambda *a, **k: None,
    )
    service.ios = types.SimpleNamespace(
        _read_metadata=lambda: dict(metadata or {"Source": "Local"})
    )
    service.original_data_list = []
    return service


def _write_csv(path, rows):
    with open(path, "w", newline="") as f:
        csv.writer(f).writerows(rows)
    return str(path)


def test_original_data_list_gives_one_entry_per_row(tmp_path):
    # A file holding both an "input" and a "smiles" column used to give two
    # entries per row, so the order check compared lists of different lengths.
    path = _write_csv(
        tmp_path / "input.csv",
        [["key", "input", "smiles"], ["k1", "CCO", "CCO"], ["k2", "CCC", "CCC"]],
    )
    assert _check_service()._get_original_data_list("csv", path) == ["CCO", "CCC"]


def test_find_missing_first_output_col_skips_the_header(tmp_path):
    path = _write_csv(
        tmp_path / "output.csv",
        [["key", "input", "value"], ["k1", "CCO", ""], ["k2", "CCC", "1.0"]],
    )
    # The empty value is in the first data row, index 0.
    assert _check_service().find_missing_first_output_col(path) == [(0, 3)]


def test_all_columns_not_null_without_data_rows(tmp_path):
    path = _write_csv(tmp_path / "output.csv", [["key", "input", "value"]])
    status = _check_service()._check_all_columns_not_null(path)
    assert status[0][-1] == str(STATUS_CONFIGS.FAILED)


def test_all_columns_not_null_counts_columns_from_the_header(tmp_path):
    path = _write_csv(
        tmp_path / "output.csv",
        [["key", "input", "v1", "v2"], ["k1", "CCO", "", ""], ["k2", "CCC", "1", "2"]],
    )
    status = _check_service()._check_all_columns_not_null(path)
    assert status[0][-1] == str(STATUS_CONFIGS.WARNING)
    assert "[0]" in status[0][1]


def test_find_csv_mismatches_without_data_rows(tmp_path):
    header = [["key", "input", "value"]]
    one = _write_csv(tmp_path / "one.csv", header)
    two = _write_csv(tmp_path / "two.csv", header)
    status = _check_service()._find_csv_mismatches(one, two)
    assert status[0][-1] == str(STATUS_CONFIGS.PASSED)
