"""Tests for the output consistency check and fetch error reporting of 'ersilia test'."""

import logging
from collections import namedtuple
from unittest.mock import MagicMock

import pytest

from ersilia.publish.test.services import constants
from ersilia.publish.test.services import runner as runner_module
from ersilia.publish.test.services.checks import CheckService
from ersilia.publish.test.services.constants import STATUS_CONFIGS, Checks
from ersilia.publish.test.services.runner import RunnerService

CommandResult = namedtuple("CommandResult", ["returncode", "stdout", "stderr"])

PASSED = str(STATUS_CONFIGS.PASSED)
FAILED = str(STATUS_CONFIGS.FAILED)

INPUT_CSV = "smiles\nCCO\nCCN\n"


@pytest.fixture(autouse=True)
def _isolated_eos_tmp(tmp_path, monkeypatch):
    # Options.*.value resolves file names under EOS_TMP/files, which is shared
    # with real `ersilia test` runs; point it at a fresh folder per test.
    monkeypatch.setattr(constants, "EOS_TMP", str(tmp_path))
    yield


def _write_csv(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return str(path)


def _output_csv(value1, value2):
    return f"key,input,out\nk1,CCO,{value1}\nk2,CCN,{value2}\n"


def _service(repo):
    service = CheckService.__new__(CheckService)
    service.logger = logging.getLogger("test_consistency_check")
    service.dir = str(repo)
    service.ios = MagicMock()
    service.ios._read_metadata.return_value = {
        "Source": "Local",
        "Output Consistency": "Fixed",
    }
    return service


def _check_consistency(tmp_path, output1, output2):
    repo = tmp_path / "repo"
    _write_csv(repo / "model/framework/examples/run_input.csv", INPUT_CSV)
    outputs = iter([output1, output2])

    def run_model(inputs, output, batch):
        with open(output, "w", newline="") as f:
            f.write(next(outputs))
        return CommandResult(0, "", "")

    service = _service(repo)
    return service.check_consistent_output(None, run_model)


def _consistent():
    return [(Checks.MODEL_CONSISTENCY.value, Checks.CONSISTENCY.value, PASSED)]


def _inconsistent():
    return [(Checks.MODEL_CONSISTENCY.value, Checks.INCONSISTENCY.value, FAILED)]


def test_last_digit_numeric_difference_is_consistent(tmp_path):
    result = _check_consistency(
        tmp_path,
        _output_csv("0.123983", "0.456781"),
        _output_csv("0.123985", "0.456783"),
    )
    assert result == _consistent()


def test_numeric_difference_beyond_tolerance_is_inconsistent(tmp_path):
    # The strings are more than 95% similar (fuzz ratio 97), so only a numeric
    # comparison (tolerance 1e-4) can flag the difference.
    result = _check_consistency(
        tmp_path,
        _output_csv("12.0000000000000000000000000001", "1.0000"),
        _output_csv("12.0002000000000000000000000001", "1.0000"),
    )
    assert result == _inconsistent()


def test_text_difference_is_inconsistent(tmp_path):
    result = _check_consistency(
        tmp_path,
        _output_csv("CCOC", "CCN"),
        _output_csv("CCNC", "CCN"),
    )
    assert result == _inconsistent()


def test_identical_text_output_is_consistent(tmp_path):
    result = _check_consistency(
        tmp_path,
        _output_csv("CCOC", "CCN"),
        _output_csv("CCOC", "CCN"),
    )
    assert result == _consistent()


def test_fetch_failure_prints_stdout_and_stderr(tmp_path, monkeypatch, capsys):
    service = RunnerService.__new__(RunnerService)
    service.model_id = "eos0test"
    service.model_path = str(tmp_path / "missing")
    service.dir = None
    service.from_dir = False
    service.from_github = False
    service.from_s3 = False
    service.from_dockerhub = True
    service.version = None
    service.logger = logging.getLogger("test_consistency_check")

    def fake_run_command(cmd, quiet=True):
        if "fetch" in cmd:
            return CommandResult(1, "fetch stdout details", "fetch stderr details")
        return CommandResult(0, "", "")

    monkeypatch.setattr(runner_module, "run_command", fake_run_command)

    out = service.fetch()

    assert out.returncode == 1
    printed = capsys.readouterr().out
    assert "fetch stdout details" in printed
    assert "fetch stderr details" in printed
