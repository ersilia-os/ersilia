"""The precalculations workflow returns its output path instead of exiting."""

from unittest.mock import MagicMock

from ersilia.store.api import InferenceStoreApi


def _store(tmp_path):
    # An InferenceStoreApi without its constructor, which reads the model's
    # column information from GitHub.
    store = InferenceStoreApi.__new__(InferenceStoreApi)
    store.model_id = "eos3b5e"
    store.output_path = tmp_path / "eos3b5e_precalc.csv"
    store.header = ["key", "input", "mw"]
    store.cols = ["mw"]
    store.dtype = ["float"]
    store.n_samples = -1
    store.click = MagicMock()
    store.api = MagicMock()
    store.files = MagicMock()
    store.dump_local = MagicMock()
    store.generic_output_adapter = MagicMock()
    store.local_cache_csv_path = str(tmp_path / "local.csv")
    return store


def test_merged_shards_are_reported_back_to_the_caller(tmp_path):
    store = _store(tmp_path)

    result = store._merge_shards([{"url": "https://example.invalid/shard.gz"}], ["CCO"])

    assert result == str(store.output_path)
    store.files.merge_shards.assert_called_once()


def test_strict_local_results_are_reported_back_to_the_caller(tmp_path):
    store = _store(tmp_path)
    results = [{"input": "CCO", "output": {"mw": 46.07}}]
    store.dump_local.get_cached.return_value = (results, [])
    store.dump_local._standardize_output.return_value = results

    result = store._handle_strict_local(["CCO"])

    assert result == str(store.output_path)
    store.generic_output_adapter._adapt_generic.assert_called_once()
