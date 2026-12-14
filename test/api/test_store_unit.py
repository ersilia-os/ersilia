"""Unit tests for the Isaura store integration, without MinIO or the network."""

from unittest.mock import MagicMock

import ersilia.store.isaura as isaura_store


def test_writer_uses_session_access_without_removed_constructor_argument(monkeypatch):
    """IsauraWriter no longer accepts ``access``; Ersilia sets it afterwards."""

    writer_kwargs = []

    class FakeSession:
        def __init__(self, config_json=None):
            pass

        def current_store_status(self):
            return (True, True, "private", False)

        def current_model_id(self):
            return "eos3b5e"

    class FakeWriter:
        def __init__(self, **kwargs):
            writer_kwargs.append(kwargs)
            self.access = "public"

    monkeypatch.setattr(isaura_store, "Session", FakeSession)
    monkeypatch.setattr(isaura_store, "IsauraWriter", FakeWriter)
    monkeypatch.setattr(isaura_store, "IsauraReader", MagicMock())
    monkeypatch.setattr(isaura_store, "IsauraCopy", MagicMock())
    monkeypatch.setattr(isaura_store, "IsauraChecker", MagicMock())
    monkeypatch.setattr(isaura_store, "IsauraInspect", MagicMock())
    monkeypatch.setattr(isaura_store, "logger", MagicMock())
    monkeypatch.setattr(
        isaura_store.IsauraStore, "is_installed", staticmethod(lambda: True)
    )
    monkeypatch.setattr(
        isaura_store.IsauraStore,
        "resolve_default_bucket",
        lambda self, access: "isaura-private",
    )
    monkeypatch.setattr(
        isaura_store.IsauraStore,
        "latest_version",
        lambda self, model_id, bucket: "v1",
    )

    store = isaura_store.IsauraStore()

    assert writer_kwargs, "IsauraWriter was not constructed"
    assert "access" not in writer_kwargs[0]
    assert store.writer.access == "private"
