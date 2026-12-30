"""Tests for the training data checker, ersilia.hub.content.training_data.

The files in records/ are public records of the Model Hub, one per record
status, after the clean-up done before merging, with their free text replaced
by short neutral sentences. confidential.json is made up: a public
confidential record says almost nothing, on purpose.
"""

import copy
import json
from pathlib import Path

import pytest

from ersilia.hub.content import training_data as td

RECORDS = Path(__file__).parent / "records"
FIXTURES = sorted(p.name for p in RECORDS.glob("*.json"))
METADATA = td.SCHEMA_PATH.parent

EXTRACTED = "extracted.json"
PARTIAL = "partial.json"
STORED = "stored_library.json"
POINTERS = "pointers_only.json"
NO_TRAINING = "no_training_set.json"
CONFIDENTIAL = "confidential.json"


def load(name: str) -> dict:
    return json.loads((RECORDS / name).read_text())


def endpoint(record: dict, i: int = 0) -> dict:
    return record["endpoints"][i]


def library(record: dict, i: int = 0) -> dict:
    return record["libraries"][i]


def add_file(entry: dict) -> None:
    entry.update(file="data/activity.csv", sha256="0" * 64)


def duplicate_endpoint(record: dict, name: str, sha256: str) -> None:
    record["endpoints"].append(dict(endpoint(record), name=name, sha256=sha256))


def move_sha256_to_the_end(entry: dict) -> None:
    entry["sha256"] = entry.pop("sha256")


# (fixture, change, one of the expected problems)
BROKEN = [
    (
        EXTRACTED,
        lambda r: r.update(migration={"converted": "2026-12-24"}),
        "record: unknown key 'migration'",
    ),
    (
        EXTRACTED,
        lambda r: r.update(approvals=[]),
        "record: unknown key 'approvals'",
    ),
    (
        EXTRACTED,
        lambda r: r.update(ml_task="regression"),
        "record: unknown key 'ml_task'",
    ),
    (
        EXTRACTED,
        lambda r: r.update(licence_notes="typo"),
        "record: unknown key 'licence_notes'; did you mean 'licence_note'?",
    ),
    (
        EXTRACTED,
        lambda r: endpoint(r).update(n_row=3136),
        "endpoints[0] (ppb_fraction): unknown key 'n_row'; did you mean 'n_rows'?",
    ),
    (
        EXTRACTED,
        lambda r: r.pop("slug"),
        "record: missing 'slug'",
    ),
    (
        EXTRACTED,
        lambda r: r.update(status="extractd"),
        'status: "extractd" is not one of: extracted, partial, pointers_only, '
        "no_training_set, unreleased, confidential, shape_mismatch; "
        "did you mean 'extracted'?",
    ),
    (
        EXTRACTED,
        lambda r: r.update(caveat="x" * 301),
        "caveat: is 301 characters long; the limit is 300",
    ),
    (
        EXTRACTED,
        lambda r: endpoint(r).pop("sha256"),
        "endpoints[0] (ppb_fraction): missing 'sha256' (required when 'file' is given)",
    ),
    (
        EXTRACTED,
        lambda r: endpoint(r).update(sha256="ABC"),
        'endpoints[0] (ppb_fraction).sha256: "ABC" is not valid. SHA-256 of the '
        "whole data file, as 64 lowercase hexadecimal characters, written right "
        "after file; eosvc stores the same value on the uploaded file.",
    ),
    (
        EXTRACTED,
        lambda r: move_sha256_to_the_end(endpoint(r)),
        "endpoints[0] (ppb_fraction): 'sha256' must come right after 'file'",
    ),
    (
        EXTRACTED,
        lambda r: endpoint(r).update(source_key=None),
        "endpoints[0] (ppb_fraction).source_key: must be string, not null; "
        "leave the key out when it does not apply",
    ),
    (
        EXTRACTED,
        lambda r: endpoint(r).pop("n_rows"),
        "endpoints[0] (ppb_fraction): missing 'n_rows' (when status is \"extracted\")",
    ),
    (
        EXTRACTED,
        lambda r: endpoint(r).pop("data_license"),
        "endpoints[0] (ppb_fraction): missing 'data_license' "
        "(required when 'file' is given)",
    ),
    (
        EXTRACTED,
        lambda r: endpoint(r).update(file="files/ppb_fraction.csv"),
        'endpoints[0] (ppb_fraction).file: "files/ppb_fraction.csv" is not '
        "valid. Path of the data file, relative to training_data/ and inside "
        "data/, for example data/activity.csv; the file itself is stored with "
        "eosvc.",
    ),
    (
        EXTRACTED,
        lambda r: endpoint(r).update(file="data/../model.csv"),
        'endpoints[0] (ppb_fraction).file: "data/../model.csv" must be a plain '
        "path inside data/, with single forward slashes and no '.' or '..' parts",
    ),
    (
        EXTRACTED,
        lambda r: endpoint(r).update(n_positives=10),
        "endpoints[0] (ppb_fraction): 'n_positives' is not allowed "
        '(when label_type is "continuous")',
    ),
    (
        PARTIAL,
        lambda r: endpoint(r).update(n_positives=2532),
        "endpoints[0] (rlm_proba1): n_positives (2532) is larger than n_rows (2531)",
    ),
    (
        PARTIAL,
        lambda r: endpoint(r).update(label_type="binarised"),
        "endpoints[0] (rlm_proba1): missing 'cut_chosen_by' "
        '(when label_type is "binarised")',
    ),
    (
        PARTIAL,
        lambda r: endpoint(r).update(cut_chosen_by="authors"),
        "endpoints[0] (rlm_proba1): 'cut_chosen_by' is not allowed "
        '(when label_type is "binary")',
    ),
    (
        EXTRACTED,
        lambda r: r.pop("n_trained"),
        "record: missing 'n_trained' (when training_subset is \"train_split\"); "
        "give it here, or on every endpoint that has a 'file'",
    ),
    (
        EXTRACTED,
        lambda r: duplicate_endpoint(r, "ppb_copy", "1" * 64),
        "endpoints[1] (ppb_copy).sha256: differs from endpoints[0] "
        '(ppb_fraction), which has the same file "data/ppb_fraction.csv"',
    ),
    (
        EXTRACTED,
        lambda r: duplicate_endpoint(r, "ppb_fraction", endpoint(r)["sha256"]),
        "endpoints[1] (ppb_fraction): the name is already used by "
        "endpoints[0] (ppb_fraction)",
    ),
    (
        EXTRACTED,
        lambda r: r.pop("endpoints"),
        "record: missing 'endpoints' (when task is \"Annotation\")",
    ),
    (
        STORED,
        lambda r: library(r, 1).pop("data_license_source"),
        "libraries[1] (teacher-training-set): missing 'data_license_source' "
        '(when data_license is not "NOASSERTION")',
    ),
    (
        STORED,
        lambda r: library(r).pop("n_rows"),
        "libraries[0] (pretraining-molecules): missing 'n_rows' "
        '(when status is "stored")',
    ),
    (
        POINTERS,
        lambda r: library(r).update(training_subset="full"),
        'libraries[0] (chembl-remote).training_subset: must be "none", not '
        '"full" (when status is not "stored")',
    ),
    (
        POINTERS,
        lambda r: library(r).pop("dataset_url"),
        "libraries[0] (chembl-remote): missing 'dataset_url' "
        '(when status is "pointer")',
    ),
    (
        NO_TRAINING,
        lambda r: r.update(status="extracted"),
        "record: status is \"extracted\" but no entry has a 'file'",
    ),
    (
        NO_TRAINING,
        lambda r: r.update(training_subset="full", data_match="exact"),
        'training_subset: must be "none" when no entry has a \'file\', not "full"',
    ),
    (
        NO_TRAINING,
        lambda r: r.update(endpoints=[]),
        "record: 'endpoints' is not allowed (when task is \"Representation\")",
    ),
    (
        NO_TRAINING,
        lambda r: r.update(libraries=[]),
        'libraries: needs at least 1 entry (when task is "Representation")',
    ),
    (
        NO_TRAINING,
        lambda r: library(r).update(dataset_role="reference-set"),
        'libraries[0] (none).dataset_role: must be "none", not "reference-set" '
        '(when status is "none")',
    ),
    (
        NO_TRAINING,
        lambda r: library(r).update(
            data_license="CC0-1.0", data_license_basis="inferred"
        ),
        "libraries[0] (none): 'data_license' is not allowed (when status is \"none\")",
    ),
    (
        CONFIDENTIAL,
        lambda r: add_file(endpoint(r)),
        "endpoints[0] (activity): 'file' is not allowed "
        '(when status is "confidential")',
    ),
    (
        CONFIDENTIAL,
        lambda r: add_file(endpoint(r)),
        "endpoints[0] (activity): has a 'file', but the record status "
        '"confidential" means that nothing is stored',
    ),
    (
        CONFIDENTIAL,
        lambda r: endpoint(r).update(reason_code="public_dataset"),
        'endpoints[0] (activity).reason_code: "public_dataset" is not allowed '
        "here. Why the output has no file of its own, as a short code; "
        "too_large and public_dataset are for libraries only.",
    ),
]


def broken_record(fixture: str, change) -> dict:
    record = copy.deepcopy(load(fixture))
    change(record)
    return record


@pytest.mark.parametrize("fixture", FIXTURES)
def test_public_records_are_valid(fixture):
    assert td.check_training_data(RECORDS / fixture) == []


@pytest.mark.parametrize("fixture, change, expected", BROKEN)
def test_broken_record_is_reported(fixture, change, expected):
    assert expected in td.check_training_data(broken_record(fixture, change))


def test_dict_and_path_give_the_same_result():
    path = RECORDS / EXTRACTED
    assert td.check_training_data(load(EXTRACTED)) == td.check_training_data(path)
    assert td.check_training_data(str(path)) == []


def test_record_is_not_changed():
    record = broken_record(EXTRACTED, lambda r: r.update(caveat=""))
    before = copy.deepcopy(record)
    td.check_training_data(record)
    assert record == before


def test_n_trained_may_sit_on_the_endpoints():
    def move(record):
        endpoint(record)["n_trained"] = record.pop("n_trained")

    assert td.check_training_data(broken_record(EXTRACTED, move)) == []


def test_n_trained_may_be_null_when_unknown():
    record = broken_record(EXTRACTED, lambda r: r.update(n_trained=None))
    assert td.check_training_data(record) == []


def test_n_compounds_may_be_null():
    record = broken_record(STORED, lambda r: library(r, 1).update(n_compounds=None))
    assert td.check_training_data(record) == []


def test_annotation_model_may_list_libraries():
    record = broken_record(EXTRACTED, lambda r: r.update(libraries=[]))
    assert td.check_training_data(record) == []


def test_invalid_json_is_reported(tmp_path):
    path = tmp_path / "training_data.json"
    path.write_text('{"eos_id": ')
    (problem,) = td.check_training_data(path)
    assert problem.startswith(f"{path}: not valid JSON")


def test_text_that_is_not_utf8_is_reported(tmp_path):
    path = tmp_path / "training_data.json"
    path.write_bytes(b'{"slug": "\xff"}')
    assert td.check_training_data(path) == [f"{path}: not UTF-8 text"]


def test_duplicate_key_is_reported(tmp_path):
    text = (RECORDS / EXTRACTED).read_text()
    path = tmp_path / "training_data.json"
    once, twice = '"status": "extracted",', '"status": "x", "status": "extracted",'
    path.write_text(text.replace(once, twice, 1))
    assert td.check_training_data(path) == [
        f"{path}: the key 'status' appears twice in one object; only the last "
        "value is kept"
    ]


def test_record_must_be_an_object(tmp_path):
    path = tmp_path / "training_data.json"
    path.write_text("[]")
    assert td.check_training_data(path) == ["record: must be object, not array"]


def _key_owners(schema: dict) -> dict:
    defs = schema["$defs"]
    return {
        "record": schema["properties"],
        "endpoint": defs["endpoint"]["properties"],
        "library": defs["library"]["properties"],
    }


def _resolve(schema: dict, sub: dict) -> dict:
    while "$ref" in sub and "description" not in sub:
        sub = schema["$defs"][sub["$ref"].split("/")[-1]]
    return sub


def test_every_key_has_a_one_line_description():
    schema = td.load_training_data_schema()
    for owner, properties in _key_owners(schema).items():
        for key, sub in properties.items():
            description = _resolve(schema, sub).get("description", "")
            assert description, f"{owner}.{key} has no description"
            assert "\n" not in description, f"{owner}.{key}: use one line"


def _value_lists(node):
    if isinstance(node, dict):
        if "oneOf" in node:
            yield node["oneOf"]
        for value in node.values():
            yield from _value_lists(value)
    elif isinstance(node, list):
        for value in node:
            yield from _value_lists(value)


def test_every_allowed_value_has_a_one_line_description():
    # The docs tables are generated from these descriptions.
    lists = list(_value_lists(td.load_training_data_schema()))
    assert len(lists) >= 10
    for branches in lists:
        for branch in branches:
            description = branch.get("description", "")
            assert description and "\n" not in description, branch["const"]


@pytest.mark.parametrize("key", ["task", "subtask"])
def test_task_values_match_the_metadata_lists(key):
    # metadata.yml is checked against these files; the record must agree.
    listed = (METADATA / f"{key}.txt").read_text().split("\n")
    node = td.load_training_data_schema()["properties"][key]
    allowed = node.get("enum") or [branch["const"] for branch in node["oneOf"]]
    assert sorted(allowed) == sorted(v for v in listed if v)


@pytest.mark.parametrize(
    "schema, message",
    [
        ({"anyOf": [{"type": "string"}]}, "anyOf"),
        ({"oneOf": [{"type": "string"}]}, "oneOf only as a list"),
        ({"oneOf": [{"const": "a"}, {"const": "a"}]}, "oneOf only as a list"),
    ],
)
def test_schema_without_support_is_refused(schema, message):
    with pytest.raises(ValueError, match=message):
        td._SchemaValidator(schema)


def test_agrees_with_jsonschema():
    # jsonschema is not a dependency of ersilia; when it is installed, check
    # that the small validator gives the same verdict as the reference one.
    jsonschema = pytest.importorskip("jsonschema")
    schema = td.load_training_data_schema()
    jsonschema.Draft202012Validator.check_schema(schema)
    reference = jsonschema.Draft202012Validator(schema)
    records = [load(f) for f in FIXTURES]
    records += [broken_record(f, change) for f, change, _ in BROKEN]
    for record in records:
        assert reference.is_valid(record) == (td._validator().problems(record) == [])
