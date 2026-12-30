"""Check the training data record of a model (``training_data.json``).

Every model of the Ersilia Model Hub records the data it was trained on in
``model/framework/fit/training_data/training_data.json``. The keys and values
of that record are defined in one place, the JSON Schema
``metadata/training_data.schema.json`` next to this module. Other tools read
the same file, so nobody keeps a second list of keys.

:func:`check_training_data` checks a record against the schema and adds the
few rules that compare several fields, which a schema cannot express well.

Ersilia does not depend on ``jsonschema``. The schema is checked by a small
validator that implements only the keywords the schema uses, and refuses a
schema with any other keyword, so that a rule is never skipped in silence.
This module imports only the standard library, so another tool can also load
it by path, with the schema at ``metadata/training_data.schema.json`` next to
it.
"""

import difflib
import functools
import json
import os
import re
from pathlib import Path
from typing import Any

SCHEMA_PATH = Path(__file__).resolve().parent / "metadata" / "training_data.schema.json"

# Statuses of the whole record that say whether any data file is stored.
# shape_mismatch is left out: the page does not say whether it stores data.
_STATUSES_WITH_FILES = ("extracted", "partial")
_STATUSES_WITHOUT_FILES = (
    "pointers_only",
    "no_training_set",
    "unreleased",
    "confidential",
)
_SUBSETS_NEEDING_N_TRAINED = ("train_split", "public_only", "superset")


def load_training_data_schema() -> dict:
    """Load the JSON Schema of the training data record.

    Returns
    -------
    dict
        The schema, read from ``training_data.schema.json``.
    """
    with open(SCHEMA_PATH, encoding="utf-8") as f:
        return json.load(f)


def check_training_data(record: dict | str | os.PathLike) -> list[str]:
    """Return the problems found in a training data record.

    Parameters
    ----------
    record : dict or str or os.PathLike
        The record, already loaded, or the path of a ``training_data.json``.

    Returns
    -------
    list of str
        One readable sentence per problem, starting with where it is, for
        example ``endpoints[0] (hepg2): missing 'sha256' (required when
        'file' is given)``. The list is empty when the record is valid.

    Raises
    ------
    OSError
        If ``record`` is a path that cannot be read.
    """
    problems = []
    if not isinstance(record, dict):
        record, problems = _read_record(Path(record))
        if record is None:
            return problems
    problems += _validator().problems(record)
    if isinstance(record, dict):
        problems += _cross_field_problems(record)
    return problems


def _read_record(path: Path) -> tuple[Any, list[str]]:
    duplicates = []

    def keep_duplicates(pairs: list[tuple[str, Any]]) -> dict:
        # JSON keeps only the last of two equal keys; say so instead of hiding it.
        result = {}
        for key, value in pairs:
            if key in result:
                duplicates.append(key)
            result[key] = value
        return result

    try:
        record = json.loads(
            path.read_text(encoding="utf-8"), object_pairs_hook=keep_duplicates
        )
    except json.JSONDecodeError as e:
        return None, [f"{path}: not valid JSON ({e.msg}, line {e.lineno})"]
    except UnicodeDecodeError:
        return None, [f"{path}: not UTF-8 text"]
    problems = [
        f"{path}: the key '{key}' appears twice in one object; only the last "
        "value is kept"
        for key in duplicates
    ]
    return record, problems


@functools.lru_cache(maxsize=1)
def _validator() -> "_SchemaValidator":
    return _SchemaValidator(load_training_data_schema())


# --- A validator for the subset of JSON Schema 2020-12 used by the schema ---

_KEYWORDS = {
    "type",
    "enum",
    "const",
    "oneOf",
    "pattern",
    "minLength",
    "maxLength",
    "minimum",
    "minItems",
    "required",
    "properties",
    "additionalProperties",
    "dependentRequired",
    "items",
    "allOf",
    "if",
    "then",
    "not",
    "$ref",
}
_ANNOTATIONS = {"$schema", "$id", "$comment", "$defs", "title", "description"}

_JSON_TYPE_NAMES = {
    bool: "boolean",
    int: "integer",
    float: "number",
    str: "string",
    list: "array",
    dict: "object",
    type(None): "null",
}


def _show(value: Any) -> str:
    text = json.dumps(value, ensure_ascii=False)
    return text if len(text) <= 60 else text[:57] + "..."


def _is_type(value: Any, name: str) -> bool:
    # bool is a subclass of int in Python, but not a number in JSON.
    if isinstance(value, bool):
        return name == "boolean"
    if name == "integer":
        return isinstance(value, int) or (
            isinstance(value, float) and value.is_integer()
        )
    if name == "number":
        return isinstance(value, (int, float))
    return _JSON_TYPE_NAMES.get(type(value)) == name


def _item_location(location: str, index: int, item: Any) -> str:
    # Entries are easier to find by name than by position.
    name = item.get("name") if isinstance(item, dict) else None
    suffix = f" ({name})" if isinstance(name, str) else ""
    return f"{location}[{index}]{suffix}"


def _key_location(location: str, key: str) -> str:
    return f"{location}.{key}" if location else key


def _where(location: str) -> str:
    return location or "record"


def _allowed_values(schema: dict) -> list | None:
    # A oneOf of const branches is an enum whose values each carry a
    # description, so the docs can be generated from the schema.
    if "oneOf" in schema:
        return [branch["const"] for branch in schema["oneOf"]]
    return schema.get("enum")


class _SchemaValidator:
    """Validate a value against the keywords listed in ``_KEYWORDS``."""

    def __init__(self, schema: dict):
        self._root = schema
        self._check_keywords(schema)

    def problems(self, value: Any) -> list[str]:
        """Return the problems of ``value`` against the whole schema."""
        return self._validate(value, self._root, "", None)

    def _check_keywords(self, schema: Any) -> None:
        if isinstance(schema, bool):
            return
        unknown = set(schema) - _KEYWORDS - _ANNOTATIONS
        if unknown:
            raise ValueError(
                f"{SCHEMA_PATH.name} uses {sorted(unknown)}, which the checker "
                "in ersilia.hub.content.training_data does not implement"
            )
        if "oneOf" in schema:
            # Only a list of distinct values behaves like an enum; any other
            # oneOf would need the full "exactly one branch" logic.
            branches = schema["oneOf"]
            shaped = all(
                isinstance(b, dict)
                and "const" in b
                and set(b) <= {"const", "description"}
                for b in branches
            )
            consts = [json.dumps(b["const"]) for b in branches] if shaped else []
            if not shaped or len(set(consts)) != len(consts):
                raise ValueError(
                    f"{SCHEMA_PATH.name}: the checker supports oneOf only as a "
                    "list of distinct {const, description} branches"
                )
        for key in ("properties", "$defs"):
            for sub in schema.get(key, {}).values():
                self._check_keywords(sub)
        for key in ("items", "if", "then", "not", "additionalProperties"):
            if key in schema:
                self._check_keywords(schema[key])
        for sub in schema.get("allOf", []):
            self._check_keywords(sub)

    def _resolve(self, ref: str) -> Any:
        if not ref.startswith("#/"):
            raise ValueError(f"only local references are supported, not {ref}")
        node = self._root
        for part in ref[2:].split("/"):
            node = node[part]
        return node

    def _validate(
        self, value: Any, schema: Any, location: str, description: str | None
    ) -> list[str]:
        if schema is True:
            return []
        if schema is False:
            return [f"{_where(location)}: not allowed"]
        # The innermost description explains the expected format best.
        description = schema.get("description", description)
        where = _where(location)
        problems = []
        if "$ref" in schema:
            target = self._resolve(schema["$ref"])
            problems += self._validate(value, target, location, description)
        if "type" in schema:
            types = schema["type"]
            types = [types] if isinstance(types, str) else types
            if not any(_is_type(value, t) for t in types):
                actual = _JSON_TYPE_NAMES.get(type(value), type(value).__name__)
                hint = "; leave the key out when it does not apply"
                return problems + [
                    f"{where}: must be {' or '.join(types)}, not {actual}"
                    + (hint if value is None else "")
                ]
        if "const" in schema and value != schema["const"]:
            problems.append(
                f"{where}: must be {_show(schema['const'])}, not {_show(value)}"
            )
        allowed = _allowed_values(schema)
        if allowed is not None and value not in allowed:
            names = [str(v) for v in allowed]
            problems.append(
                f"{where}: {_show(value)} is not one of: {', '.join(names)}"
                + _suggestion(str(value), names)
            )
        if isinstance(value, str):
            problems += self._string_problems(value, schema, where, description)
        if _is_type(value, "number") and "minimum" in schema:
            if value < schema["minimum"]:
                problems.append(f"{where}: must be {schema['minimum']} or more")
        if isinstance(value, list):
            problems += self._array_problems(value, schema, location)
        if isinstance(value, dict):
            problems += self._object_problems(value, schema, location)
        for sub in schema.get("allOf", []):
            problems += self._validate(value, sub, location, None)
        if "if" in schema and not self._validate(value, schema["if"], location, None):
            condition = _describe_condition(schema["if"], value)
            for problem in self._validate(
                value, schema.get("then", True), location, None
            ):
                problems.append(f"{problem} (when {condition})")
        if "not" in schema and not self._validate(value, schema["not"], location, None):
            why = f". {description}" if description else ""
            problems.append(f"{where}: {_show(value)} is not allowed here{why}")
        return problems

    @staticmethod
    def _string_problems(
        value: str, schema: dict, where: str, description: str | None
    ) -> list[str]:
        problems = []
        if "minLength" in schema and len(value) < schema["minLength"]:
            problems.append(f"{where}: must not be empty")
        if "maxLength" in schema and len(value) > schema["maxLength"]:
            problems.append(
                f"{where}: is {len(value)} characters long; "
                f"the limit is {schema['maxLength']}"
            )
        if "pattern" in schema and not re.search(schema["pattern"], value):
            expected = description or f"the pattern {schema['pattern']}"
            problems.append(f"{where}: {_show(value)} is not valid. {expected}")
        return problems

    def _array_problems(self, value: list, schema: dict, location: str) -> list[str]:
        problems = []
        if "minItems" in schema and len(value) < schema["minItems"]:
            n = schema["minItems"]
            problems.append(
                f"{_where(location)}: needs at least {n} "
                + ("entry" if n == 1 else "entries")
            )
        if "items" in schema:
            for i, item in enumerate(value):
                item_location = _item_location(location, i, item)
                problems += self._validate(item, schema["items"], item_location, None)
        return problems

    def _object_problems(self, value: dict, schema: dict, location: str) -> list[str]:
        where = _where(location)
        problems = [
            f"{where}: missing '{k}'"
            for k in schema.get("required", [])
            if k not in value
        ]
        properties = schema.get("properties", {})
        for key, sub in properties.items():
            if key not in value:
                continue
            if sub is False:
                problems.append(f"{where}: '{key}' is not allowed")
            else:
                key_location = _key_location(location, key)
                problems += self._validate(value[key], sub, key_location, None)
        if schema.get("additionalProperties") is False:
            for key in value:
                if key not in properties:
                    problems.append(
                        f"{where}: unknown key '{key}'"
                        + _suggestion(str(key), list(properties))
                    )
        for key, needed in schema.get("dependentRequired", {}).items():
            if key in value:
                for other in needed:
                    if other not in value:
                        problems.append(
                            f"{where}: missing '{other}' "
                            f"(required when '{key}' is given)"
                        )
        return problems


def _suggestion(word: str, known: list[str]) -> str:
    close = difflib.get_close_matches(word, known, n=1, cutoff=0.8)
    return f"; did you mean '{close[0]}'?" if close else ""


def _describe_condition(condition: dict, value: Any) -> str:
    """Say in words why an ``if`` matched, for example ``status is "stored"``."""
    properties = condition.get("properties", {})
    parts = [
        f"'{k}' is given" for k in condition.get("required", []) if k not in properties
    ]
    for key, sub in properties.items():
        if isinstance(sub, dict) and "const" in sub.get("not", {}):
            parts.append(f"{key} is not {_show(sub['not']['const'])}")
        elif isinstance(value, dict) and key in value:
            parts.append(f"{key} is {_show(value[key])}")
    return " and ".join(parts)


# --- Rules that compare several fields ---


def _entries(record: dict, key: str) -> list[tuple[str, dict]]:
    """Return (location, entry) for each entry of ``endpoints`` or ``libraries``."""
    items = record.get(key)
    if not isinstance(items, list):
        return []
    return [
        (_item_location(key, i, item), item)
        for i, item in enumerate(items)
        if isinstance(item, dict)
    ]


def _has_file(entry: dict) -> bool:
    return isinstance(entry.get("file"), str)


def _cross_field_problems(record: dict) -> list[str]:
    endpoints = _entries(record, "endpoints")
    entries = endpoints + _entries(record, "libraries")
    with_file = [(where, e) for where, e in entries if _has_file(e)]
    problems = []
    problems += _status_problems(record, with_file)
    problems += _n_trained_problems(record, endpoints)
    problems += _file_problems(with_file)
    problems += _name_problems(record)
    for where, entry in entries:
        n_rows, n_positives = entry.get("n_rows"), entry.get("n_positives")
        if _is_count(n_rows) and _is_count(n_positives) and n_positives > n_rows:
            problems.append(
                f"{where}: n_positives ({n_positives}) is larger than n_rows ({n_rows})"
            )
    return problems


def _is_count(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _status_problems(record: dict, with_file: list[tuple[str, dict]]) -> list[str]:
    status = record.get("status")
    problems = []
    if status in _STATUSES_WITH_FILES and not with_file:
        problems.append(f"record: status is {_show(status)} but no entry has a 'file'")
    if status in _STATUSES_WITHOUT_FILES:
        for where, _ in with_file:
            problems.append(
                f"{where}: has a 'file', but the record status "
                f"{_show(status)} means that nothing is stored"
            )
    if not with_file:
        # With nothing stored there is no subset or match to describe.
        for key in ("training_subset", "data_match"):
            if key in record and record[key] != "none":
                problems.append(
                    f"{key}: must be \"none\" when no entry has a 'file', "
                    f"not {_show(record[key])}"
                )
    return problems


def _n_trained_problems(record: dict, endpoints: list[tuple[str, dict]]) -> list[str]:
    subset = record.get("training_subset")
    if subset not in _SUBSETS_NEEDING_N_TRAINED or "n_trained" in record:
        return []
    # Outputs trained on different numbers of rows carry their own n_trained.
    trained = [e for _, e in endpoints if _has_file(e)]
    if trained and all("n_trained" in e for e in trained):
        return []
    return [
        f"record: missing 'n_trained' (when training_subset is {_show(subset)}); "
        "give it here, or on every endpoint that has a 'file'"
    ]


def _file_problems(with_file: list[tuple[str, dict]]) -> list[str]:
    problems = []
    first_seen = {}
    for where, entry in with_file:
        file = entry["file"]
        # The schema checks the data/ prefix; this keeps the path inside it.
        if "\\" in file or {"", ".", ".."} & set(file.split("/")):
            problems.append(
                f"{where}.file: {_show(file)} must be a plain path inside data/, "
                "with single forward slashes and no '.' or '..' parts"
            )
        # The layout puts sha256 right after file, so the pair reads together.
        keys = list(entry)
        if "sha256" in entry and keys.index("sha256") != keys.index("file") + 1:
            problems.append(f"{where}: 'sha256' must come right after 'file'")
        # Several endpoints can share one file, but it has only one checksum.
        if file not in first_seen:
            first_seen[file] = (where, entry)
            continue
        other_where, other = first_seen[file]
        mine, theirs = entry.get("sha256"), other.get("sha256")
        if mine and theirs and mine != theirs:
            problems.append(
                f"{where}.sha256: differs from {other_where}, "
                f"which has the same file {_show(file)}"
            )
    return problems


def _name_problems(record: dict) -> list[str]:
    problems = []
    for key in ("endpoints", "libraries"):
        seen = {}
        for where, entry in _entries(record, key):
            name = entry.get("name")
            if not isinstance(name, str):
                continue
            if name in seen:
                problems.append(f"{where}: the name is already used by {seen[name]}")
            else:
                seen[name] = where
    return problems
