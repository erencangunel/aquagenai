"""Minimal GO OBO reader. Phase 1 used goatools; this parser records the same fields."""

from __future__ import annotations

from pathlib import Path


def parse_obo(path: Path) -> dict[str, dict]:
    terms: dict[str, dict] = {}
    current: dict | None = None
    in_term = False
    for raw in path.read_text(errors="replace").splitlines():
        line = raw.strip()
        if line == "[Term]":
            if current and current.get("id"):
                terms[current["id"]] = current
            current = {"id": "", "name": "", "namespace": "", "def": "", "obsolete": False, "alt_id": [], "is_a": [], "replaced_by": []}
            in_term = True
            continue
        if line.startswith("[") and line.endswith("]"):
            if current and current.get("id"):
                terms[current["id"]] = current
            current = None
            in_term = False
            continue
        if not in_term or current is None or not line or line.startswith("!"):
            continue
        key, _, value = line.partition(":")
        value = value.strip()
        if key == "id":
            current["id"] = value
        elif key == "name":
            current["name"] = value
        elif key == "namespace":
            current["namespace"] = value
        elif key == "def":
            current["def"] = _definition(value)
        elif key == "alt_id":
            current["alt_id"].append(value.split()[0])
        elif key == "is_a":
            current["is_a"].append(value.split()[0])
        elif key == "is_obsolete" and value == "true":
            current["obsolete"] = True
        elif key == "replaced_by":
            current["replaced_by"].append(value.split()[0])
    if current and current.get("id"):
        terms[current["id"]] = current
    return terms


def _definition(value: str) -> str:
    if not value.startswith('"'):
        return value
    out = []
    escaped = False
    for char in value[1:]:
        if escaped:
            out.append(char)
            escaped = False
            continue
        if char == "\\":
            escaped = True
            continue
        if char == '"':
            break
        out.append(char)
    return "".join(out)


def function_text(namespace: str, name: str, definition: str) -> tuple[str, bool]:
    missing = definition.strip() == ""
    if missing:
        text = f"Functional ontology: {namespace}.\nTerm: {name}."
    else:
        text = f"Functional ontology: {namespace}.\nTerm: {name}.\nDefinition: {definition}."
    return text, missing
