#!/usr/bin/env python3
"""Development check: compare validate_manifest.py with the reference `jsonschema` library.

Run inside the magic-devtools image (jsonschema is a dependency of nf-core/tools), never on the
host, e.g. from the repository root:

    $NFX shell -c 'python3 tests/schemas/crosscheck_jsonschema.py "$MAGIC_TESTDATA_BASE"/rnaseq/de/fixtures/bundles_synthetic/*/*'

It checks manifest.schema.json with Draft202012Validator.check_schema, then for every bundle
asserts that the library's verdict on manifest.json equals the verdict of
`validate_manifest.py --schema-only` (rules E_JSON and E_SCHEMA). Bundles whose manifest is not
strict JSON are compared on E_JSON alone (the library has no opinion on NaN or duplicate keys).

Exit 0 when every verdict agrees, 1 on any disagreement, 2 when jsonschema is unavailable or
the schema is rejected.

Known, deliberate difference: jsonschema evaluates `pattern` with Python's re.search, where "$"
also matches before a final newline, so it accepts a warning such as "vst_log2_fallback\\n".
validate_manifest.py uses ECMA-262 end-of-string semantics and rejects it. No fixture contains
such a string.
"""

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import validate_manifest as vm  # noqa: E402


def main(argv):
    try:
        from jsonschema import Draft202012Validator
        from jsonschema.exceptions import SchemaError
    except ImportError:
        print("crosscheck: the jsonschema package is not importable here; check NOT run", file=sys.stderr)
        return 2
    schema_path = vm.DEFAULT_SCHEMA
    with open(schema_path, encoding="utf-8") as handle:
        schema_doc = json.load(handle)
    try:
        Draft202012Validator.check_schema(schema_doc)
    except SchemaError as exc:
        print("crosscheck: jsonschema rejects %s: %s" % (schema_path, exc.message), file=sys.stderr)
        return 2
    library = Draft202012Validator(schema_doc)
    ours = vm.Schema(schema_path)
    bundles = argv[1:]
    if not bundles:
        print("usage: crosscheck_jsonschema.py BUNDLE_DIR [BUNDLE_DIR ...]", file=sys.stderr)
        return 2
    disagreements = 0
    for bundle in bundles:
        our_problems = vm.validate_bundle(bundle, ours, schema_only=True)
        our_valid = not our_problems
        try:
            manifest = vm.load_manifest(bundle)
        except vm.ManifestJSONError as exc:
            agree = not our_valid
            print("%s %s: E_JSON (%s)" % ("agree   " if agree else "DISAGREE", bundle, exc))
            disagreements += 0 if agree else 1
            continue
        library_errors = sorted(library.iter_errors(manifest), key=lambda e: list(e.absolute_path))
        library_valid = not library_errors
        agree = library_valid == our_valid
        verdict = "valid" if library_valid else "invalid"
        print("%s %s: jsonschema %s, validate_manifest %s"
              % ("agree   " if agree else "DISAGREE", bundle, verdict, "valid" if our_valid else "invalid"))
        if not agree or not library_valid:
            for error in library_errors:
                print("    jsonschema: /%s: %s" % ("/".join(str(p) for p in error.absolute_path), error.message))
            for problem in our_problems:
                print("    ours      : " + vm.format_problem(bundle, problem))
        disagreements += 0 if agree else 1
    print("crosscheck: %d bundle(s), %d disagreement(s), jsonschema %s"
          % (len(bundles), disagreements, _library_version()))
    return 1 if disagreements else 0


def _library_version():
    try:
        from importlib.metadata import version
        return version("jsonschema")
    except Exception:  # noqa: BLE001 - informational only
        return "unknown"


if __name__ == "__main__":
    sys.exit(main(sys.argv))
