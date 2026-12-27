"""Strict comparison of supplied JSON with a freshly reconstructed certificate."""
import argparse
import json
import math
from pathlib import Path


class Invalid(ValueError):
    pass


def require(condition, reason):
    if not condition:
        raise Invalid(reason)


def unique_object(pairs):
    obj = {}
    for key, value in pairs:
        require(key not in obj, f"duplicate JSON field {key}")
        obj[key] = value
    return obj


def reject_number(token):
    raise Invalid(f"nonfinite number {token}")


def parse(raw):
    return json.loads(raw, object_pairs_hook=unique_object, parse_constant=reject_number)


def compare(got, expected, path="root"):
    # The reference is computed without looking at the submitted rows. In
    # particular an attacker cannot select a smaller workload via metadata.
    require(type(got) is type(expected), f"{path} type mismatch")
    if isinstance(expected, dict):
        require(got.keys() == expected.keys(), f"{path} missing or extra fields")
        for k, v in expected.items():
            compare(got[k], v, f"{path}.{k}")
    elif isinstance(expected, list):
        require(len(got) == len(expected), f"{path} expected {len(expected)} rows")
        for i, v in enumerate(expected):
            compare(got[i], v, f"{path}[{i}]")
    elif isinstance(expected, float):
        # Only the illustrative logarithms use floating point.
        require(math.isfinite(got) and abs(got-expected) < 1e-14, f"{path} log")
    else:
        require(got == expected, f"{path} incorrect value")


def at(root, path):
    for k in path:
        root = root[k]
    return root


def validate(raw, reference):
    compare(parse(raw), reference)


def exercise(raw, reference, tables, corruptions):
    """Round-trip every mutated document through the ordinary validation path."""
    validate(raw, reference)
    count = 0

    def negative(document, description):
        nonlocal count
        try:
            validate(document, reference)
        except Invalid:
            count += 1
            return
        raise RuntimeError(f"false acceptance of {description}")

    for path in tables:
        values = at(reference, path)
        require(len(values) >= 2, f"bad test target {path}")
        for kind in ("empty", "missing", "drop", "repeat", "replace", "truncate"):
            obj = parse(raw)
            parent = at(obj, path[:-1])
            k = path[-1]
            if kind == "empty":
                parent[k] = []
            elif kind == "missing":
                del parent[k]
            elif kind == "drop":
                parent[k].pop(len(values)//2)
            elif kind == "repeat":
                parent[k].append(parent[k][0])
            elif kind == "replace":
                parent[k][-1] = parent[k][0]
            else:
                parent[k] = parent[k][:1]
            negative(json.dumps(obj), (kind, path))
    for path, value in corruptions:
        obj = parse(raw)
        at(obj, path[:-1])[path[-1]] = value
        negative(json.dumps(obj), path)
    negative('{"violations":0,' + raw.lstrip()[1:], "duplicate field")
    negative('{}', 'empty object')
    return count


def run(name, reconstruct, tables, corruptions, path=None):
    path = path or Path(__file__).resolve().parent / "data" / (name + ".json")
    raw = path.read_text(encoding="utf8")
    expected, summary = reconstruct()
    rejected = exercise(raw, expected, tables, corruptions)
    print(f"{name} OK, {summary}, rejected {rejected} mutations")
    return rejected


def cli(name, reconstruct, tables, corruptions):
    parser = argparse.ArgumentParser()
    parser.add_argument("file", nargs="?", type=Path)
    run(name, reconstruct, tables, corruptions, parser.parse_args().file)
