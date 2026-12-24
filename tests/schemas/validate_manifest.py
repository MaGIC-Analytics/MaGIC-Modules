#!/usr/bin/env python3
"""Validate MaGIC bundle directories against manifest.schema.json (versions 1.0, 1.1 and 1.2).

Usage:
    python3 validate_manifest.py [--schema PATH] [--schema-only] [--published] [--json]
                                 [--modules LIST | --any-module] [--sections LIST | --any-section]
                                 BUNDLE_DIR [BUNDLE_DIR ...]

Exit status: 0 every bundle valid, 1 at least one bundle invalid, 2 usage error, unreadable
schema, or a schema keyword this validator does not implement.

Default output: one line per problem, "<bundle dir>: <rule code>: <JSON pointer>: <message>".
The JSON pointer follows RFC 6901; the empty pointer "" is the manifest root.
--json prints {"valid": bool, "bundles": [{"bundle": str, "valid": bool, "errors": [str, ...]}]},
where each error string is the same line as in the default output.
--schema-only applies E_JSON and E_SCHEMA only.
--published accepts any bundle directory name (E_DIRNAME is not applied): a pipeline publishes
a bundle under its own folder name (for example `secondary/de/` for `<prefix>.deseq2/`). Every
other rule is unchanged.

Allow-lists (rule E_VOCAB). The schema fixes only the form of `module` and `artifacts[].section`
(^[a-z][a-z0-9_]{0,63}$). The names accepted are allow-lists of this validator. The default
lists depend on the manifest's schema_version: a 1.0 or 1.1 manifest is checked against the
RNA-seq modules (DEFAULT_MODULES) and their sections (DEFAULT_SECTIONS), exactly the names it
always was; a 1.2 manifest against those names followed by the single-cell modules
(SINGLE_CELL_MODULES) and their sections (SINGLE_CELL_SECTIONS). The options replace the
default lists for every schema version:
--modules LIST   comma-separated module names that replace the default module list
--any-module     any module name of the schema's form
--sections LIST  comma-separated section names that replace the default section list
--any-section    any section name of the schema's form
A name outside the active list is reported as E_VOCAB (a name that does not have the schema's form
is an E_SCHEMA error and is not reported again). --schema-only does not apply E_VOCAB.

Standard library only; runs on Python 3.10 to 3.14.

The schema file is the single source of truth for E_SCHEMA. It is interpreted through this
subset of JSON Schema draft 2020-12; any other keyword is an exit-2 error:
    annotations : $schema, $id, $comment, title, description, $defs
    applicators : $ref (local "#/..." pointers only), allOf, anyOf, if, then, else,
                  properties, additionalProperties, items
    assertions  : type, enum, const, required, minItems, maxItems, minLength, maxLength,
                  pattern, minimum, maximum, exclusiveMinimum, exclusiveMaximum
Patterns are evaluated with Python's re module after rewriting each unescaped "$" outside a
character class to "\\Z", so that "$" means end of string as in ECMA-262 (Python's "$" would
also match before a final newline).

Rule codes:
    E_JSON     manifest.json exists, is UTF-8, strict JSON (no NaN/Infinity, no duplicate keys)
    E_SCHEMA   conforms to the schema file
    E_DIRNAME  bundle directory name ends with "." + module (not applied with --published)
    E_PATH     artifact path has no ".." segment, stays inside the bundle, is a non-empty file
    E_EXT      file name ends with "." + format
    E_MAGIC    png starts with the PNG signature, pdf with "%PDF-"
    E_UNIQUE   artifact ids, artifact paths and metrics.contrasts[].contrast_id are unique
    E_TYPE     type is "plot" exactly when format is png or pdf
    E_PAIR     every png plot has a pdf plot with the same path and id apart from the suffix,
               and the reverse
    E_ID       id is <module>.<kind>[.<contrast_id>][.<db_key>] (+ ".<format>" for plots)
    E_TOP      top_pathways: distinct (db, gs_name), padj non-decreasing, ora entries nes null
    E_METRIC   replicate_correlation: unique groups in C-locale order, min_spearman null if n < 2
    E_PARAM    no params string starts with "/" or contains "://"
    E_VOCAB    module and every artifact section are in the active allow-lists
"""

import argparse
import json
import math
import os
import re
import sys

SCHEMA_VERSIONS = ("1.0", "1.1", "1.2")
DEFAULT_MODULES = ("deseq2", "de_plots", "pathway", "gsva", "wgcna", "string_ppi")
DEFAULT_SECTIONS = ("eda", "contrast", "multi_contrast", "pathway", "gsva", "wgcna", "string_ppi")
# Accepted by default in a 1.2 manifest only, after the RNA-seq names.
SINGLE_CELL_MODULES = ("qc_doublets", "integration", "annotation", "composition", "programs_tfs",
                       "communication", "trajectory_velocity", "cnv", "vdj", "pseudobulk", "subsets")
SINGLE_CELL_SECTIONS = ("qc", "doublets", "integration", "annotation", "markers", "composition",
                        "programs", "communication", "trajectory", "cnv", "vdj", "subset")
SINGLE_CELL_VERSIONS = ("1.2",)
BY_VERSION = object()   # allow-list value: the default list of the manifest's schema_version
NAME = re.compile(r"[a-z][a-z0-9_]{0,63}\Z")
DEFAULT_SCHEMA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "manifest.schema.json")
PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"
PDF_SIGNATURE = b"%PDF-"
PLOT_FORMATS = ("png", "pdf")
DB_SEGMENT = re.compile(r"\.[A-Za-z0-9_-]+\Z")

ANNOTATION_KEYWORDS = {"$schema", "$id", "$comment", "title", "description"}
SUPPORTED_KEYWORDS = ANNOTATION_KEYWORDS | {
    "$defs", "$ref", "allOf", "anyOf", "if", "then", "else",
    "properties", "additionalProperties", "items",
    "type", "enum", "const", "required", "minItems", "maxItems", "minLength", "maxLength",
    "pattern", "minimum", "maximum", "exclusiveMinimum", "exclusiveMaximum",
}
JSON_TYPES = {"object", "array", "string", "number", "integer", "boolean", "null"}


class SchemaError(Exception):
    """The schema file is unreadable or uses something this validator does not implement."""


class ManifestJSONError(Exception):
    """manifest.json is missing, not UTF-8, or not strict JSON."""


# --------------------------------------------------------------------------------------------
# JSON helpers
# --------------------------------------------------------------------------------------------

def pointer(parts):
    """RFC 6901 JSON pointer from a sequence of keys and indices."""
    return "".join("/" + str(p).replace("~", "~0").replace("/", "~1") for p in parts)


def _reject_constant(token):
    raise ValueError("non-standard JSON constant %s" % token)


def _no_duplicates(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError("duplicate object key %r" % key)
        obj[key] = value
    return obj


def strict_json_loads(text):
    """Parse JSON rejecting NaN/Infinity/-Infinity and duplicate keys."""
    return json.loads(text, parse_constant=_reject_constant, object_pairs_hook=_no_duplicates)


def is_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def is_integer(value):
    if isinstance(value, bool):
        return False
    if isinstance(value, int):
        return True
    return isinstance(value, float) and math.isfinite(value) and value.is_integer()


def json_type_matches(value, type_name):
    if type_name == "object":
        return isinstance(value, dict)
    if type_name == "array":
        return isinstance(value, list)
    if type_name == "string":
        return isinstance(value, str)
    if type_name == "number":
        return is_number(value)
    if type_name == "integer":
        return is_integer(value)
    if type_name == "boolean":
        return isinstance(value, bool)
    if type_name == "null":
        return value is None
    return False


def json_equal(a, b):
    """Equality in the JSON data model: true is not 1, 1 equals 1.0."""
    if isinstance(a, bool) or isinstance(b, bool):
        return isinstance(a, bool) and isinstance(b, bool) and a == b
    if is_number(a) and is_number(b):
        return a == b
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(json_equal(x, y) for x, y in zip(a, b))
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(json_equal(a[k], b[k]) for k in a)
    if a is None or b is None:
        return a is None and b is None
    return type(a) is type(b) and a == b


def ecma_pattern(pattern):
    """Rewrite unescaped "$" outside character classes to "\\Z"."""
    out = []
    i = 0
    in_class = False
    while i < len(pattern):
        ch = pattern[i]
        if ch == "\\" and i + 1 < len(pattern):
            out.append(pattern[i:i + 2])
            i += 2
            continue
        if in_class:
            if ch == "]":
                in_class = False
        elif ch == "[":
            in_class = True
        elif ch == "$":
            out.append(r"\Z")
            i += 1
            continue
        out.append(ch)
        i += 1
    return "".join(out)


# --------------------------------------------------------------------------------------------
# Schema interpreter
# --------------------------------------------------------------------------------------------

class Schema:
    def __init__(self, path):
        try:
            with open(path, "rb") as handle:
                self.root = strict_json_loads(handle.read().decode("utf-8"))
        except (OSError, UnicodeDecodeError, ValueError) as exc:
            raise SchemaError("cannot read schema %s: %s" % (path, exc))
        self.path = path
        self._patterns = {}
        self._check(self.root, "#")

    def _check(self, node, where):
        if isinstance(node, bool):
            return
        if not isinstance(node, dict):
            raise SchemaError("schema node at %s is not an object or boolean" % where)
        unknown = sorted(set(node) - SUPPORTED_KEYWORDS)
        if unknown:
            raise SchemaError("unsupported schema keyword(s) %s at %s" % (", ".join(unknown), where))
        for key in ("properties", "$defs"):
            if key in node:
                if not isinstance(node[key], dict):
                    raise SchemaError("%s at %s must be an object" % (key, where))
                for name, sub in node[key].items():
                    self._check(sub, "%s/%s/%s" % (where, key, name))
        for key in ("additionalProperties", "items", "if", "then", "else"):
            if key in node:
                self._check(node[key], "%s/%s" % (where, key))
        for key in ("allOf", "anyOf"):
            if key in node:
                if not isinstance(node[key], list) or not node[key]:
                    raise SchemaError("%s at %s must be a non-empty array" % (key, where))
                for index, sub in enumerate(node[key]):
                    self._check(sub, "%s/%s/%d" % (where, key, index))
        if "type" in node:
            types = node["type"] if isinstance(node["type"], list) else [node["type"]]
            for type_name in types:
                if type_name not in JSON_TYPES:
                    raise SchemaError("unknown type %r at %s" % (type_name, where))
        if "pattern" in node:
            try:
                self._compile(node["pattern"])
            except re.error as exc:
                raise SchemaError("invalid pattern at %s: %s" % (where, exc))
        if "$ref" in node:
            self._resolve(node["$ref"], where)

    def _compile(self, pattern):
        if pattern not in self._patterns:
            self._patterns[pattern] = re.compile(ecma_pattern(pattern))
        return self._patterns[pattern]

    def _resolve(self, ref, where="#"):
        if not isinstance(ref, str) or not ref.startswith("#"):
            raise SchemaError("only local $ref values are supported (%r at %s)" % (ref, where))
        node = self.root
        for raw in ref[1:].split("/")[1:]:
            key = raw.replace("~1", "/").replace("~0", "~")
            if not isinstance(node, dict) or key not in node:
                raise SchemaError("unresolvable $ref %r at %s" % (ref, where))
            node = node[key]
        return node

    def validate(self, instance):
        errors = []
        self._validate(self.root, instance, [], errors)
        return errors

    def is_valid(self, node, instance):
        errors = []
        self._validate(node, instance, [], errors)
        return not errors

    def _validate(self, node, value, path, errors):
        if node is True:
            return
        if node is False:
            errors.append((path, "no value is allowed here"))
            return
        if "$ref" in node:
            self._validate(self._resolve(node["$ref"]), value, path, errors)
        if "type" in node:
            types = node["type"] if isinstance(node["type"], list) else [node["type"]]
            if not any(json_type_matches(value, t) for t in types):
                errors.append((path, "expected type %s, got %s" % (" or ".join(types), describe(value))))
                return
        if "const" in node and not json_equal(value, node["const"]):
            errors.append((path, "must equal %s, got %s" % (json.dumps(node["const"]), describe(value))))
        if "enum" in node and not any(json_equal(value, option) for option in node["enum"]):
            allowed = ", ".join(json.dumps(option) for option in node["enum"])
            errors.append((path, "must be one of [%s], got %s" % (allowed, describe(value))))
        if isinstance(value, str):
            if "minLength" in node and len(value) < node["minLength"]:
                errors.append((path, "string shorter than %d characters" % node["minLength"]))
            if "maxLength" in node and len(value) > node["maxLength"]:
                errors.append((path, "string longer than %d characters" % node["maxLength"]))
            if "pattern" in node and not self._compile(node["pattern"]).search(value):
                errors.append((path, "%s does not match pattern %s" % (describe(value), node["pattern"])))
        if is_number(value):
            if "minimum" in node and value < node["minimum"]:
                errors.append((path, "%r is below the minimum %r" % (value, node["minimum"])))
            if "maximum" in node and value > node["maximum"]:
                errors.append((path, "%r is above the maximum %r" % (value, node["maximum"])))
            if "exclusiveMinimum" in node and value <= node["exclusiveMinimum"]:
                errors.append((path, "%r must be greater than %r" % (value, node["exclusiveMinimum"])))
            if "exclusiveMaximum" in node and value >= node["exclusiveMaximum"]:
                errors.append((path, "%r must be less than %r" % (value, node["exclusiveMaximum"])))
        if isinstance(value, list):
            if "minItems" in node and len(value) < node["minItems"]:
                errors.append((path, "array has fewer than %d items" % node["minItems"]))
            if "maxItems" in node and len(value) > node["maxItems"]:
                errors.append((path, "array has %d items, more than the maximum %d" % (len(value), node["maxItems"])))
            if "items" in node:
                for index, item in enumerate(value):
                    self._validate(node["items"], item, path + [index], errors)
        if isinstance(value, dict):
            for key in node.get("required", []):
                if key not in value:
                    errors.append((path + [key], "required property %r is missing" % key))
            properties = node.get("properties", {})
            for key, item in value.items():
                if key in properties:
                    self._validate(properties[key], item, path + [key], errors)
                elif "additionalProperties" in node:
                    extra = node["additionalProperties"]
                    if extra is False:
                        errors.append((path + [key], "property %r is not allowed" % key))
                    else:
                        self._validate(extra, item, path + [key], errors)
        for sub in node.get("allOf", []):
            self._validate(sub, value, path, errors)
        if "anyOf" in node and not any(self.is_valid(sub, value) for sub in node["anyOf"]):
            errors.append((path, "%s matches none of the allowed alternatives" % describe(value)))
        if "if" in node:
            branch = "then" if self.is_valid(node["if"], value) else "else"
            if branch in node:
                self._validate(node[branch], value, path, errors)


def describe(value):
    text = json.dumps(value, ensure_ascii=True)
    return text if len(text) <= 80 else text[:77] + "..."


# --------------------------------------------------------------------------------------------
# Bundle rules
# --------------------------------------------------------------------------------------------

def load_manifest(bundle):
    path = os.path.join(bundle, "manifest.json")
    if not os.path.isdir(bundle):
        raise ManifestJSONError("bundle directory does not exist or is not a directory")
    if not os.path.isfile(path):
        raise ManifestJSONError("manifest.json is missing")
    try:
        with open(path, "rb") as handle:
            text = handle.read().decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ManifestJSONError("manifest.json is not UTF-8: %s" % exc)
    except OSError as exc:
        raise ManifestJSONError("cannot read manifest.json: %s" % exc)
    try:
        return strict_json_loads(text)
    except ValueError as exc:
        raise ManifestJSONError("manifest.json is not strict JSON: %s" % exc)


def _get(obj, key, default=None):
    return obj.get(key, default) if isinstance(obj, dict) else default


def _artifacts(manifest):
    items = _get(manifest, "artifacts", [])
    if not isinstance(items, list):
        return []
    return [(i, a) for i, a in enumerate(items) if isinstance(a, dict)]


def check_dirname(bundle, manifest, add):
    module = _get(manifest, "module")
    if not isinstance(module, str):
        return
    name = os.path.basename(os.path.normpath(bundle))
    if not name.endswith("." + module):
        add("E_DIRNAME", ["module"], "bundle directory %r does not end with '.%s'" % (name, module))


def check_files(bundle, manifest, add):
    root = os.path.realpath(bundle)
    for index, art in _artifacts(manifest):
        rel = art.get("path")
        fmt = art.get("format")
        where = ["artifacts", index, "path"]
        if not isinstance(rel, str) or not rel:
            continue
        if isinstance(fmt, str) and not rel.endswith("." + fmt):
            add("E_EXT", where, "file name %r does not end with '.%s'" % (rel, fmt))
        if ".." in rel.replace("\\", "/").split("/") or os.path.isabs(rel):
            add("E_PATH", where, "path %r has a '..' segment or is absolute" % rel)
            continue
        target = os.path.realpath(os.path.join(root, rel))
        if os.path.commonpath([root, target]) != root or target == root:
            add("E_PATH", where, "path %r resolves outside the bundle" % rel)
            continue
        if not os.path.isfile(target):
            add("E_PATH", where, "path %r is not an existing regular file" % rel)
            continue
        if os.path.getsize(target) == 0:
            add("E_PATH", where, "file %r is empty" % rel)
            continue
        if fmt in PLOT_FORMATS:
            with open(target, "rb") as handle:
                head = handle.read(8)
            signature = PNG_SIGNATURE if fmt == "png" else PDF_SIGNATURE
            if not head.startswith(signature):
                add("E_MAGIC", where, "file %r does not start with the %s signature" % (rel, fmt.upper()))


def check_unique(manifest, add):
    seen_ids, seen_paths = {}, {}
    for index, art in _artifacts(manifest):
        for key, seen in (("id", seen_ids), ("path", seen_paths)):
            value = art.get(key)
            if isinstance(value, str):
                if value in seen:
                    add("E_UNIQUE", ["artifacts", index, key],
                        "artifact %s %r repeats artifacts/%d" % (key, value, seen[value]))
                else:
                    seen[value] = index
    contrasts = _get(_get(manifest, "metrics"), "contrasts", [])
    if isinstance(contrasts, list):
        seen = {}
        for index, entry in enumerate(contrasts):
            cid = _get(entry, "contrast_id")
            if isinstance(cid, str):
                if cid in seen:
                    add("E_UNIQUE", ["metrics", "contrasts", index, "contrast_id"],
                        "contrast_id %r repeats metrics/contrasts/%d" % (cid, seen[cid]))
                else:
                    seen[cid] = index


def check_type(manifest, add):
    for index, art in _artifacts(manifest):
        atype, fmt = art.get("type"), art.get("format")
        if not isinstance(atype, str) or not isinstance(fmt, str):
            continue
        if (atype == "plot") != (fmt in PLOT_FORMATS):
            add("E_TYPE", ["artifacts", index, "type"],
                "type %r does not fit format %r (type is 'plot' exactly for png and pdf)" % (atype, fmt))


def check_pairs(manifest, add):
    plots = {}
    for index, art in _artifacts(manifest):
        if art.get("type") == "plot" and art.get("format") in PLOT_FORMATS:
            if isinstance(art.get("id"), str) and isinstance(art.get("path"), str):
                plots[index] = art
    keys = {}
    for index, art in plots.items():
        keys[(art["format"], _strip(art["path"], art["format"]), _strip(art["id"], art["format"]))] = index
    for index, art in plots.items():
        other = "pdf" if art["format"] == "png" else "png"
        wanted = (other, _strip(art["path"], art["format"]), _strip(art["id"], art["format"]))
        if wanted not in keys:
            add("E_PAIR", ["artifacts", index],
                "%s plot %r has no %s partner with the same path and id apart from the suffix"
                % (art["format"], art["id"], other))


def _strip(text, fmt):
    suffix = "." + fmt
    return text[: -len(suffix)] if text.endswith(suffix) else text


def check_ids(manifest, add):
    module = _get(manifest, "module")
    if not isinstance(module, str):
        return
    for index, art in _artifacts(manifest):
        aid, kind, atype, fmt = art.get("id"), art.get("kind"), art.get("type"), art.get("format")
        cid = art.get("contrast_id")
        if not all(isinstance(v, str) for v in (aid, kind, atype, fmt)):
            continue
        if cid is not None and not isinstance(cid, str):
            continue
        problem = id_problem(aid, module, kind, cid, atype, fmt)
        if problem:
            add("E_ID", ["artifacts", index, "id"], "id %r: %s" % (aid, problem))


def id_problem(aid, module, kind, cid, atype, fmt):
    """Return None when aid is <module>.<kind>[.<contrast_id>][.<db_key>][.<format> for plots]."""
    prefix = module + "." + kind
    if not aid.startswith(prefix):
        return "does not start with %r" % prefix
    rest = aid[len(prefix):]
    if atype == "plot":
        suffix = "." + fmt
        if not rest.endswith(suffix):
            return "plot id does not end with %r" % suffix
        rest = rest[: -len(suffix)]
    if cid is not None:
        if not rest.startswith("." + cid):
            return "does not continue with the contrast id %r" % ("." + cid)
        rest = rest[len(cid) + 1:]
    if rest and not DB_SEGMENT.match(rest):
        return "unexpected remainder %r (at most one further segment is allowed)" % rest
    return None


def check_top_pathways(manifest, add):
    contrasts = _get(_get(manifest, "metrics"), "contrasts", [])
    if not isinstance(contrasts, list):
        return
    for c_index, entry in enumerate(contrasts):
        tops = _get(entry, "top_pathways")
        if not isinstance(tops, list):
            continue
        seen = set()
        previous = None
        for t_index, top in enumerate(tops):
            if not isinstance(top, dict):
                continue
            where = ["metrics", "contrasts", c_index, "top_pathways", t_index]
            key = (top.get("db"), top.get("gs_name"))
            if all(isinstance(k, str) for k in key):
                if key in seen:
                    add("E_TOP", where, "duplicate (db, gs_name) %r" % (key,))
                seen.add(key)
            padj = top.get("padj")
            if is_number(padj):
                if previous is not None and padj < previous:
                    add("E_TOP", where + ["padj"], "padj %r is smaller than the previous entry's %r" % (padj, previous))
                previous = padj
            if top.get("method") == "ora" and top.get("nes") is not None:
                add("E_TOP", where + ["nes"], "an ora entry must have nes null")


def check_replicate_metric(manifest, add):
    groups = _get(_get(manifest, "metrics"), "replicate_correlation")
    if not isinstance(groups, list):
        return
    names = []
    seen = set()
    for index, entry in enumerate(groups):
        if not isinstance(entry, dict):
            continue
        where = ["metrics", "replicate_correlation", index]
        name = entry.get("group")
        if isinstance(name, str):
            if name in seen:
                add("E_METRIC", where + ["group"], "group %r is listed twice" % name)
            seen.add(name)
            names.append(name)
        n = entry.get("n")
        if is_integer(n) and n < 2 and entry.get("min_spearman") is not None:
            add("E_METRIC", where + ["min_spearman"], "min_spearman must be null when n < 2")
    if names != sorted(names):
        add("E_METRIC", ["metrics", "replicate_correlation"],
            "groups are not in C-locale order: %s" % json.dumps(names[:10]))


def check_params(manifest, add):
    params = _get(manifest, "params")
    if not isinstance(params, dict):
        return
    for key, value in params.items():
        if isinstance(value, str) and (value.startswith("/") or "://" in value):
            add("E_PARAM", ["params", key], "value %s looks like a file path or URL" % describe(value))


def default_lists(manifest):
    """Default (modules, sections) allow-lists for the manifest's schema_version."""
    if _get(manifest, "schema_version") in SINGLE_CELL_VERSIONS:
        return DEFAULT_MODULES + SINGLE_CELL_MODULES, DEFAULT_SECTIONS + SINGLE_CELL_SECTIONS
    return DEFAULT_MODULES, DEFAULT_SECTIONS


def check_vocab(manifest, modules, sections, add):
    """E_VOCAB: module and sections in the allow-lists (None: any name of the schema's form;
    BY_VERSION: the default list of the manifest's schema_version)."""
    if modules is BY_VERSION:
        modules = default_lists(manifest)[0]
    if sections is BY_VERSION:
        sections = default_lists(manifest)[1]
    module = _get(manifest, "module")
    if modules is not None and isinstance(module, str) and NAME.match(module) and module not in modules:
        add("E_VOCAB", ["module"], "module %r is not in the accepted list (%s)" % (module, ", ".join(modules)))
    if sections is None:
        return
    for index, art in _artifacts(manifest):
        section = art.get("section")
        if isinstance(section, str) and NAME.match(section) and section not in sections:
            add("E_VOCAB", ["artifacts", index, "section"],
                "section %r is not in the accepted list (%s)" % (section, ", ".join(sections)))


def validate_bundle(bundle, schema, schema_only=False, published=False,
                    modules=BY_VERSION, sections=BY_VERSION):
    """Return a list of (rule code, pointer parts, message).

    published=True accepts any bundle directory name (no E_DIRNAME rule); every other rule applies.
    modules and sections are the allow-lists of rule E_VOCAB; None accepts any name of the
    schema's form, BY_VERSION (the default) the default list of the manifest's schema_version.
    """
    problems = []

    def add(code, parts, message):
        problems.append((code, parts, message))

    try:
        manifest = load_manifest(bundle)
    except ManifestJSONError as exc:
        add("E_JSON", [], str(exc))
        return problems
    for parts, message in schema.validate(manifest):
        add("E_SCHEMA", parts, message)
    if schema_only:
        return problems
    if not published:
        check_dirname(bundle, manifest, add)
    check_files(bundle, manifest, add)
    check_unique(manifest, add)
    check_type(manifest, add)
    check_pairs(manifest, add)
    check_ids(manifest, add)
    check_top_pathways(manifest, add)
    check_replicate_metric(manifest, add)
    check_params(manifest, add)
    check_vocab(manifest, modules, sections, add)
    return problems


def format_problem(bundle, problem):
    code, parts, message = problem
    return "%s: %s: %s: %s" % (bundle, code, pointer(parts), message)


def name_list(text):
    """argparse type of --modules and --sections: comma-separated names of the schema's form."""
    names = [item.strip() for item in text.split(",") if item.strip()]
    if not names:
        raise argparse.ArgumentTypeError("an empty list")
    bad = [n for n in names if not NAME.match(n)]
    if bad:
        raise argparse.ArgumentTypeError("not of the form ^[a-z][a-z0-9_]{0,63}$: %s" % ", ".join(bad))
    return tuple(names)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Validate MaGIC bundle directories against the manifest schema.")
    parser.add_argument("--schema", default=DEFAULT_SCHEMA, help="schema file (default: %(default)s)")
    parser.add_argument("--schema-only", action="store_true", help="apply E_JSON and E_SCHEMA only")
    parser.add_argument("--published", action="store_true",
                        help="accept any bundle directory name (published bundles); every other rule applies")
    parser.add_argument("--json", action="store_true", help="print a JSON report")
    module_group = parser.add_mutually_exclusive_group()
    module_group.add_argument("--modules", type=name_list, default=BY_VERSION, metavar="LIST",
                              help="comma-separated accepted module names (default: %s; for schema 1.2 also %s)"
                              % (",".join(DEFAULT_MODULES), ",".join(SINGLE_CELL_MODULES)))
    module_group.add_argument("--any-module", action="store_true", help="accept any module name of the schema's form")
    section_group = parser.add_mutually_exclusive_group()
    section_group.add_argument("--sections", type=name_list, default=BY_VERSION, metavar="LIST",
                               help="comma-separated accepted section names (default: %s; for schema 1.2 also %s)"
                               % (",".join(DEFAULT_SECTIONS), ",".join(SINGLE_CELL_SECTIONS)))
    section_group.add_argument("--any-section", action="store_true", help="accept any section name of the schema's form")
    parser.add_argument("bundles", nargs="+", metavar="BUNDLE_DIR")
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return 2 if exc.code else 0
    try:
        schema = Schema(args.schema)
    except SchemaError as exc:
        print("validate_manifest: %s" % exc, file=sys.stderr)
        return 2
    modules = None if args.any_module else args.modules
    sections = None if args.any_section else args.sections
    report = []
    for bundle in args.bundles:
        problems = validate_bundle(bundle, schema, args.schema_only, args.published, modules, sections)
        lines = [format_problem(bundle, p) for p in problems]
        report.append({"bundle": bundle, "valid": not lines, "errors": lines})
    valid = all(entry["valid"] for entry in report)
    if args.json:
        print(json.dumps({"valid": valid, "bundles": report}, indent=2))
    else:
        for entry in report:
            for line in entry["errors"]:
                print(line)
    return 0 if valid else 1


if __name__ == "__main__":
    sys.exit(main())
