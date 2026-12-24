#!/usr/bin/env python3
"""Unit tests for validate_manifest.py (standard library unittest).

Run from the repository root:
    python3 -m unittest discover -s tests/schemas -p 'test_*.py' -v

Every bundle is built in a temporary directory; nothing here reads magic-testdata.
"""

import contextlib
import copy
import io
import json
import os
import shutil
import struct
import sys
import tempfile
import unittest
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import validate_manifest as vm  # noqa: E402

SCHEMA_PATH = os.path.join(HERE, "manifest.schema.json")

STATUS_REASONS = [
    "no_reference_data", "no_contrasts", "no_contrasts_testable", "too_few_samples",
    "too_few_genes", "no_genes_pass_filter", "no_mapped_genes", "no_sets_tested",
    "no_enriched_sets", "no_degs", "no_edges", "no_modules", "no_plots", "stub",
]

# A complete pathway example manifest, kept verbatim as a reference case.
PLAN_EXAMPLE = json.loads("""
{
  "schema_version": "1.0",
  "module": "pathway",
  "analysis_id": "PRJ042",
  "status": "ok",
  "status_reason": null,
  "params": { "alpha": 0.05, "dbs": "hallmark,c2" },
  "artifacts": [
    {
      "id": "pathway.gsea_table.treated_vs_control",
      "type": "table",
      "format": "tsv",
      "path": "tables/PRJ042.treated_vs_control.gsea.tsv",
      "section": "pathway",
      "kind": "gsea_table",
      "contrast_id": "treated_vs_control",
      "title": "GSEA results",
      "caption": "fgsea on the Wald statistic."
    }
  ],
  "metrics": {
    "n_samples": 6,
    "n_genes": 1000,
    "mapped_fraction": 0.93,
    "contrasts": [
      {
        "contrast_id": "treated_vs_control",
        "n_tested": 980, "n_up": 41, "n_down": 37,
        "alpha": 0.05, "lfc_threshold": 1.0,
        "top_pathways": [
          { "db": "hallmark", "gs_name": "HALLMARK_HYPOXIA", "method": "gsea",
            "direction": "up", "nes": 2.1, "padj": 0.0004 }
        ]
      }
    ]
  },
  "warnings": []
}
""")


def png_bytes(width=4, height=4):
    """A real PNG image (RGB, correct chunk CRCs)."""
    def chunk(tag, data):
        body = tag + data
        return struct.pack(">I", len(data)) + body + struct.pack(">I", zlib.crc32(body) & 0xFFFFFFFF)
    raw = b"".join(b"\x00" + b"\x80\x80\x80" * width for _ in range(height))
    return (vm.PNG_SIGNATURE + chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw)) + chunk(b"IEND", b""))


PDF_BYTES = b"%PDF-1.4\n%placeholder\n1 0 obj << /Type /Catalog >> endobj\ntrailer << /Root 1 0 R >>\n%%EOF\n"


def artifact(aid, atype, fmt, path, section, kind, contrast_id=None):
    return {"id": aid, "type": atype, "format": fmt, "path": path, "section": section,
            "kind": kind, "contrast_id": contrast_id, "title": "A title", "caption": ""}


def base_manifest():
    """A valid pathway manifest with one table and one png/pdf figure."""
    return {
        "schema_version": "1.0",
        "module": "pathway",
        "analysis_id": "PRJ042",
        "status": "ok",
        "status_reason": None,
        "params": {"species": "human", "dbs": "hallmark,c2", "alpha": 0.05, "geneset_source": "bundled"},
        "artifacts": [
            artifact("pathway.gsea_table.treated_vs_control", "table", "tsv",
                     "tables/PRJ042.treated_vs_control.gsea.tsv", "pathway", "gsea_table",
                     "treated_vs_control"),
            artifact("pathway.gsea_dotplot.treated_vs_control.hallmark.png", "plot", "png",
                     "plots/PRJ042.treated_vs_control.hallmark.gsea_dotplot.png", "pathway",
                     "gsea_dotplot", "treated_vs_control"),
            artifact("pathway.gsea_dotplot.treated_vs_control.hallmark.pdf", "plot", "pdf",
                     "plots/PRJ042.treated_vs_control.hallmark.gsea_dotplot.pdf", "pathway",
                     "gsea_dotplot", "treated_vs_control"),
        ],
        "metrics": {
            "n_samples": 6,
            "n_genes": 30,
            "mapped_fraction": 0.9,
            "contrasts": [
                {
                    "contrast_id": "treated_vs_control",
                    "n_tested": 30, "n_up": 3, "n_down": 2, "alpha": 0.05, "lfc_threshold": 1.0,
                    "top_pathways": [
                        {"db": "hallmark", "gs_name": "HALLMARK_E2F_TARGETS", "method": "gsea",
                         "direction": "up", "nes": 2.1, "padj": 0.001},
                        {"db": "hallmark", "gs_name": "HALLMARK_HYPOXIA", "method": "ora",
                         "direction": "down", "nes": None, "padj": 0.02},
                    ],
                }
            ],
            "replicate_correlation": [
                {"group": "control", "n": 2, "min_spearman": 0.97},
                {"group": "treated", "n": 2, "min_spearman": 0.93},
            ],
        },
        "warnings": [],
    }


def content_for(path):
    if path.endswith(".png"):
        return png_bytes()
    if path.endswith(".pdf"):
        return PDF_BYTES
    return b"col_a\tcol_b\n1\t2\n"


class ValidatorTestCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="magic_manifest_test_")
        self.addCleanup(shutil.rmtree, self.tmp)

    # -- helpers ---------------------------------------------------------------------------

    def make_bundle(self, manifest, name=None, files=None, create_artifacts=True, raw_manifest=None):
        """Write a bundle directory; artifact files are created from their paths."""
        if name is None:
            module = manifest.get("module", "pathway") if isinstance(manifest, dict) else "pathway"
            name = "PRJ042." + str(module)
        bundle = os.path.join(self.tmp, name)
        os.makedirs(bundle, exist_ok=True)
        if create_artifacts and isinstance(manifest, dict):
            for art in manifest.get("artifacts", []):
                self.write(bundle, art["path"], content_for(art["path"]))
        for rel, data in (files or {}).items():
            self.write(bundle, rel, data)
        if raw_manifest is not None:
            self.write(bundle, "manifest.json", raw_manifest)
        elif manifest is not None:
            self.write(bundle, "manifest.json", json.dumps(manifest, indent=2).encode("utf-8"))
        return bundle

    @staticmethod
    def write(bundle, rel, data):
        target = os.path.join(bundle, rel)
        os.makedirs(os.path.dirname(target), exist_ok=True)
        with open(target, "wb") as handle:
            handle.write(data)

    def run_cli(self, *args):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = vm.main(list(args))
        return code, out.getvalue(), err.getvalue()

    def lines(self, bundle):
        code, out, _ = self.run_cli(bundle)
        return code, [line for line in out.splitlines() if line]

    def codes(self, bundle):
        code, lines = self.lines(bundle)
        return code, {line.split(": ")[1] for line in lines}, lines

    def assert_valid(self, bundle):
        code, lines = self.lines(bundle)
        self.assertEqual(code, 0, "\n".join(lines))
        self.assertEqual(lines, [])

    def assert_only(self, bundle, rule):
        code, codes, lines = self.codes(bundle)
        self.assertEqual(code, 1, "expected exit 1")
        self.assertEqual(codes, {rule}, "\n".join(lines))
        return lines

    def assert_vocab_error(self, manifest, json_pointer, *options, **kwargs):
        bundle = self.make_bundle(manifest, **kwargs)
        code, out, _ = self.run_cli(*options, bundle)
        lines = [line for line in out.splitlines() if line]
        self.assertEqual(code, 1, "expected exit 1")
        wanted = ": E_VOCAB: %s: " % json_pointer
        self.assertTrue(any(wanted in line for line in lines),
                        "no line containing %r in:\n%s" % (wanted, "\n".join(lines)))
        self.assertFalse(any(": E_SCHEMA: " in line for line in lines), "\n".join(lines))

    def assert_schema_error(self, manifest, json_pointer, **kwargs):
        bundle = self.make_bundle(manifest, **kwargs)
        code, lines = self.lines(bundle)
        self.assertEqual(code, 1, "expected exit 1")
        wanted = ": E_SCHEMA: %s: " % json_pointer
        self.assertTrue(any(wanted in line for line in lines),
                        "no line containing %r in:\n%s" % (wanted, "\n".join(lines)))


class TestValidMinimal(ValidatorTestCase):
    def test_valid_minimal_bundle(self):
        bundle = self.make_bundle(base_manifest())
        self.assert_valid(bundle)
        code, out, _ = self.run_cli("--json", bundle)
        self.assertEqual(code, 0)
        report = json.loads(out)
        self.assertTrue(report["valid"])
        self.assertEqual(report["bundles"], [{"bundle": bundle, "valid": True, "errors": []}])

    def test_bundle_directory_given_as_symlink(self):
        bundle = self.make_bundle(base_manifest())
        staged = os.path.join(self.tmp, "staged")
        os.makedirs(staged)
        link = os.path.join(staged, "PRJ042.pathway")
        os.symlink(bundle, link)
        self.assert_valid(link)

    def test_trailing_slash_on_bundle_argument(self):
        bundle = self.make_bundle(base_manifest())
        self.assert_valid(bundle + "/")


class TestSchemaFailures(ValidatorTestCase):
    def test_missing_top_level_key(self):
        m = base_manifest()
        del m["warnings"]
        self.assert_schema_error(m, "/warnings")

    def test_extra_top_level_key(self):
        m = base_manifest()
        m["extra"] = 1
        self.assert_schema_error(m, "/extra")

    def test_wrong_schema_version(self):
        m = base_manifest()
        m["schema_version"] = "99.0"
        self.assert_schema_error(m, "/schema_version")

    def test_schema_version_as_number(self):
        m = base_manifest()
        m["schema_version"] = 1.0
        self.assert_schema_error(m, "/schema_version")

    def test_module_outside_enum(self):
        # a well-formed name outside the default allow-list: rule E_VOCAB, not E_SCHEMA
        m = base_manifest()
        m["module"] = "pathways"
        self.assert_vocab_error(m, "/module", name="PRJ042.pathways")

    def test_status_outside_enum(self):
        m = base_manifest()
        m["status"] = "done"
        self.assert_schema_error(m, "/status")

    def test_type_outside_enum(self):
        m = base_manifest()
        m["artifacts"][0]["type"] = "figure"
        self.assert_schema_error(m, "/artifacts/0/type")

    def test_format_outside_enum(self):
        m = base_manifest()
        m["artifacts"][0]["format"] = "csv"
        self.assert_schema_error(m, "/artifacts/0/format")

    def test_section_outside_enum(self):
        # a well-formed name outside the default allow-list: rule E_VOCAB, not E_SCHEMA
        m = base_manifest()
        m["artifacts"][0]["section"] = "results"
        self.assert_vocab_error(m, "/artifacts/0/section")

    def test_method_outside_enum(self):
        m = base_manifest()
        m["metrics"]["contrasts"][0]["top_pathways"][0]["method"] = "fgsea"
        self.assert_schema_error(m, "/metrics/contrasts/0/top_pathways/0/method")

    def test_direction_outside_enum(self):
        m = base_manifest()
        m["metrics"]["contrasts"][0]["top_pathways"][0]["direction"] = "sideways"
        self.assert_schema_error(m, "/metrics/contrasts/0/top_pathways/0/direction")

    def test_direction_all_is_rejected(self):
        m = base_manifest()
        m["metrics"]["contrasts"][0]["top_pathways"][1]["direction"] = "all"
        self.assert_schema_error(m, "/metrics/contrasts/0/top_pathways/1/direction")

    def test_skipped_without_reason(self):
        m = base_manifest()
        m["status"] = "skipped"
        m["status_reason"] = None
        self.assert_schema_error(m, "/status_reason")

    def test_empty_without_reason(self):
        m = base_manifest()
        m["status"] = "empty"
        m["status_reason"] = None
        self.assert_schema_error(m, "/status_reason")

    def test_status_reason_outside_vocabulary(self):
        m = base_manifest()
        m["status"] = "empty"
        m["status_reason"] = "no_gene_sets"
        self.assert_schema_error(m, "/status_reason")

    def test_geneset_source_outside_enum(self):
        m = base_manifest()
        m["params"]["geneset_source"] = "custom_dir"
        self.assert_schema_error(m, "/params/geneset_source")

    def test_string_source_outside_enum(self):
        m = base_manifest()
        m["params"]["string_source"] = "online"
        self.assert_schema_error(m, "/params/string_source")

    def test_array_inside_params(self):
        m = base_manifest()
        m["params"]["dbs"] = ["hallmark", "c2"]
        self.assert_schema_error(m, "/params/dbs")

    def test_object_inside_params(self):
        m = base_manifest()
        m["params"]["nested"] = {"a": 1}
        self.assert_schema_error(m, "/params/nested")

    def test_params_as_array(self):
        m = base_manifest()
        m["params"] = []
        self.assert_schema_error(m, "/params")

    def test_contrast_id_with_space(self):
        m = base_manifest()
        m["metrics"]["contrasts"][0]["contrast_id"] = "treated vs control"
        self.assert_schema_error(m, "/metrics/contrasts/0/contrast_id")

    def test_artifact_contrast_id_with_space(self):
        m = base_manifest()
        m["artifacts"][0]["contrast_id"] = "treated vs control"
        self.assert_schema_error(m, "/artifacts/0/contrast_id")

    def test_six_top_pathways(self):
        m = base_manifest()
        m["metrics"]["contrasts"][0]["top_pathways"] = [
            {"db": "hallmark", "gs_name": "SET_%d" % i, "method": "gsea", "direction": "up",
             "nes": 1.5, "padj": 0.001 * (i + 1)} for i in range(6)]
        self.assert_schema_error(m, "/metrics/contrasts/0/top_pathways")

    def test_top_pathway_padj_null(self):
        m = base_manifest()
        m["metrics"]["contrasts"][0]["top_pathways"][1]["padj"] = None
        self.assert_schema_error(m, "/metrics/contrasts/0/top_pathways/1/padj")

    def test_top_pathway_extra_key(self):
        m = base_manifest()
        m["metrics"]["contrasts"][0]["top_pathways"][0]["pvalue"] = 0.0001
        self.assert_schema_error(m, "/metrics/contrasts/0/top_pathways/0/pvalue")

    def test_mapped_fraction_above_one(self):
        m = base_manifest()
        m["metrics"]["mapped_fraction"] = 1.5
        self.assert_schema_error(m, "/metrics/mapped_fraction")

    def test_true_where_integer_required(self):
        m = base_manifest()
        m["metrics"]["n_samples"] = True
        self.assert_schema_error(m, "/metrics/n_samples")

    def test_true_where_number_required(self):
        m = base_manifest()
        m["metrics"]["contrasts"][0]["alpha"] = True
        self.assert_schema_error(m, "/metrics/contrasts/0/alpha")

    def test_fractional_integer_rejected(self):
        m = base_manifest()
        m["metrics"]["n_genes"] = 30.5
        self.assert_schema_error(m, "/metrics/n_genes")

    def test_alpha_zero_rejected(self):
        m = base_manifest()
        m["metrics"]["contrasts"][0]["alpha"] = 0
        self.assert_schema_error(m, "/metrics/contrasts/0/alpha")

    def test_warning_not_code_form(self):
        m = base_manifest()
        m["warnings"] = ["Batch skipped"]
        self.assert_schema_error(m, "/warnings/0")

    def test_warning_with_newline_in_detail(self):
        m = base_manifest()
        m["warnings"] = ["note:first line\nsecond line"]
        self.assert_schema_error(m, "/warnings/0")

    def test_warning_with_trailing_newline(self):
        # "$" means end of string (ECMA-262), not "before a final newline" (Python re)
        m = base_manifest()
        m["warnings"] = ["vst_log2_fallback\n"]
        self.assert_schema_error(m, "/warnings/0")

    def test_replicate_correlation_without_n(self):
        m = base_manifest()
        del m["metrics"]["replicate_correlation"][0]["n"]
        self.assert_schema_error(m, "/metrics/replicate_correlation/0/n")

    def test_replicate_correlation_spearman_above_one(self):
        m = base_manifest()
        m["metrics"]["replicate_correlation"][0]["min_spearman"] = 1.5
        self.assert_schema_error(m, "/metrics/replicate_correlation/0/min_spearman")

    def test_artifact_missing_key(self):
        m = base_manifest()
        del m["artifacts"][0]["caption"]
        self.assert_schema_error(m, "/artifacts/0/caption")

    def test_artifact_extra_key(self):
        m = base_manifest()
        m["artifacts"][0]["md5"] = "abc"
        self.assert_schema_error(m, "/artifacts/0/md5")

    def test_artifacts_as_object(self):
        # jsonlite writes an empty list as {} unless told otherwise
        m = base_manifest()
        m["artifacts"] = {}
        self.assert_schema_error(m, "/artifacts")

    def test_warnings_as_object(self):
        m = base_manifest()
        m["warnings"] = {}
        self.assert_schema_error(m, "/warnings")

    def test_metrics_as_array(self):
        m = base_manifest()
        m["metrics"] = []
        self.assert_schema_error(m, "/metrics")

    def test_unboxed_scalar_as_array(self):
        # jsonlite writes an un-unboxed scalar as a one-element array
        m = base_manifest()
        m["analysis_id"] = ["PRJ042"]
        self.assert_schema_error(m, "/analysis_id")

    def test_na_written_as_string(self):
        m = base_manifest()
        m["metrics"]["mapped_fraction"] = "NA"
        self.assert_schema_error(m, "/metrics/mapped_fraction")

    def test_title_too_long(self):
        m = base_manifest()
        m["artifacts"][0]["title"] = "x" * 201
        self.assert_schema_error(m, "/artifacts/0/title")

    def test_analysis_id_pattern(self):
        m = base_manifest()
        m["analysis_id"] = "PRJ 042"
        self.assert_schema_error(m, "/analysis_id")

    def test_path_with_space(self):
        m = base_manifest()
        m["artifacts"][0]["path"] = "tables/PRJ042 treated.gsea.tsv"
        self.assert_schema_error(m, "/artifacts/0/path")


class TestAcceptedForms(ValidatorTestCase):
    def test_plan_example_verbatim(self):
        bundle = self.make_bundle(copy.deepcopy(PLAN_EXAMPLE), name="PRJ042.pathway")
        self.assertTrue(os.path.isfile(os.path.join(bundle, "tables/PRJ042.treated_vs_control.gsea.tsv")))
        self.assert_valid(bundle)

    def test_comma_list_param_as_one_string(self):
        m = base_manifest()
        m["params"]["dbs"] = "hallmark,c2"
        self.assert_valid(self.make_bundle(m))

    def test_every_status_reason_with_status_empty(self):
        for reason in STATUS_REASONS:
            with self.subTest(reason=reason):
                m = base_manifest()
                m["status"] = "empty"
                m["status_reason"] = reason
                self.assert_valid(self.make_bundle(m, name="PRJ042_%s.pathway" % reason))
        self.assertEqual(len(STATUS_REASONS), 14)

    def test_status_ok_with_reason_is_accepted(self):
        m = base_manifest()
        m["status_reason"] = "no_degs"
        self.assert_valid(self.make_bundle(m))

    def test_source_values(self):
        for value in ("bundled", "custom", "none"):
            with self.subTest(value=value):
                m = base_manifest()
                m["params"]["geneset_source"] = value
                m["params"]["string_source"] = value
                self.assert_valid(self.make_bundle(m, name="PRJ042_%s.pathway" % value))

    def test_warning_forms(self):
        m = base_manifest()
        m["warnings"] = [
            "vst_log2_fallback",
            "contrast_skipped_low_replicates:treatedB_vs_control",
            "contrast_skipped_unfittable_design:treatedB_vs_control",
            "design_unfittable_after_drop",
            "note:it's a \"quoted\" `tick` detail",
            "samples_missing_from_matrix:1",
            "db_not_found:kegg",
        ]
        self.assert_valid(self.make_bundle(m))

    def test_replicate_groups_with_null_spearman(self):
        m = base_manifest()
        m["metrics"]["replicate_correlation"] = [
            {"group": "a_zero", "n": 0, "min_spearman": None},
            {"group": "b_one", "n": 1, "min_spearman": None},
            {"group": "c_three", "n": 3, "min_spearman": None},
        ]
        self.assert_valid(self.make_bundle(m))

    def test_samples_removed_artifact(self):
        m = base_manifest()
        m["module"] = "deseq2"
        m["params"] = {"alpha": 0.05}
        m["artifacts"] = [
            artifact("deseq2.samples_removed", "table", "tsv", "tables/PRJ042.samples_removed.tsv",
                     "eda", "samples_removed"),
        ]
        m["warnings"] = ["samples_missing_from_matrix:1"]
        self.assert_valid(self.make_bundle(m, name="PRJ042.deseq2"))

    def test_integer_written_as_float(self):
        m = base_manifest()
        m["metrics"]["n_samples"] = 6.0
        self.assert_valid(self.make_bundle(m))

    def test_open_metrics_keys(self):
        m = base_manifest()
        m["metrics"]["something_new"] = {"a": [1, 2]}
        m["metrics"]["contrasts"][0]["extra_metric"] = 3
        self.assert_valid(self.make_bundle(m))

    def test_unicode_gs_name(self):
        m = base_manifest()
        m["metrics"]["contrasts"][0]["top_pathways"][0]["gs_name"] = "<script>alert(1)</script> é"
        self.assert_valid(self.make_bundle(m))


class TestFileSystemRules(ValidatorTestCase):
    def test_missing_artifact_file(self):
        m = base_manifest()
        bundle = self.make_bundle(m)
        os.remove(os.path.join(bundle, m["artifacts"][0]["path"]))
        self.assert_only(bundle, "E_PATH")

    def test_empty_artifact_file(self):
        m = base_manifest()
        bundle = self.make_bundle(m)
        open(os.path.join(bundle, m["artifacts"][0]["path"]), "wb").close()
        self.assert_only(bundle, "E_PATH")

    def test_path_with_dotdot(self):
        m = base_manifest()
        m["artifacts"][0]["path"] = "tables/../PRJ042.treated_vs_control.gsea.tsv"
        bundle = self.make_bundle(m, files={"PRJ042.treated_vs_control.gsea.tsv": b"a\n1\n"})
        self.assert_only(bundle, "E_PATH")

    def test_path_escaping_through_symlink(self):
        m = base_manifest()
        outside = os.path.join(self.tmp, "outside.tsv")
        with open(outside, "wb") as handle:
            handle.write(b"a\n1\n")
        bundle = self.make_bundle(m)
        target = os.path.join(bundle, m["artifacts"][0]["path"])
        os.remove(target)
        os.symlink(outside, target)
        self.assert_only(bundle, "E_PATH")

    def test_symlink_inside_bundle_is_accepted(self):
        m = base_manifest()
        bundle = self.make_bundle(m, files={"tables/real.tsv": b"a\n1\n"})
        target = os.path.join(bundle, m["artifacts"][0]["path"])
        os.remove(target)
        os.symlink(os.path.join(bundle, "tables/real.tsv"), target)
        self.assert_valid(bundle)

    def test_directory_instead_of_file(self):
        m = base_manifest()
        bundle = self.make_bundle(m)
        target = os.path.join(bundle, m["artifacts"][0]["path"])
        os.remove(target)
        os.makedirs(target)
        self.assert_only(bundle, "E_PATH")

    def test_extension_not_matching_format(self):
        m = base_manifest()
        m["artifacts"][0]["path"] = "tables/PRJ042.treated_vs_control.gsea.txt"
        self.assert_only(self.make_bundle(m), "E_EXT")

    def test_text_file_named_png(self):
        m = base_manifest()
        bundle = self.make_bundle(m)
        self.write(bundle, m["artifacts"][1]["path"], b"not an image\n")
        self.assert_only(bundle, "E_MAGIC")

    def test_text_file_named_pdf(self):
        m = base_manifest()
        bundle = self.make_bundle(m)
        self.write(bundle, m["artifacts"][2]["path"], b"not a document\n")
        self.assert_only(bundle, "E_MAGIC")

    def test_duplicate_artifact_id(self):
        m = base_manifest()
        extra = copy.deepcopy(m["artifacts"][0])
        extra["path"] = "tables/PRJ042.treated_vs_control.gsea_copy.tsv"
        m["artifacts"].append(extra)
        self.assert_only(self.make_bundle(m), "E_UNIQUE")

    def test_duplicate_artifact_path(self):
        m = base_manifest()
        extra = copy.deepcopy(m["artifacts"][0])
        extra["id"] = "pathway.gsea_table.treated_vs_control.hallmark"
        m["artifacts"].append(extra)
        self.assert_only(self.make_bundle(m), "E_UNIQUE")

    def test_duplicate_metrics_contrast(self):
        m = base_manifest()
        m["metrics"]["contrasts"].append(copy.deepcopy(m["metrics"]["contrasts"][0]))
        self.assert_only(self.make_bundle(m), "E_UNIQUE")

    def test_png_without_pdf(self):
        m = base_manifest()
        del m["artifacts"][2]
        self.assert_only(self.make_bundle(m), "E_PAIR")

    def test_pdf_without_png(self):
        m = base_manifest()
        del m["artifacts"][1]
        self.assert_only(self.make_bundle(m), "E_PAIR")

    def test_pair_ids_differ_beyond_suffix(self):
        m = base_manifest()
        m["artifacts"][2]["id"] = "pathway.gsea_dotplot.treated_vs_control.c2.pdf"
        self.assert_only(self.make_bundle(m), "E_PAIR")

    def test_pair_paths_differ_beyond_suffix(self):
        m = base_manifest()
        m["artifacts"][2]["path"] = "plots/PRJ042.treated_vs_control.hallmark.gsea_dotplot_b.pdf"
        self.assert_only(self.make_bundle(m), "E_PAIR")

    def test_table_with_png_format(self):
        m = base_manifest()
        m["artifacts"].append(artifact("pathway.thumbnail", "table", "png", "plots/PRJ042.thumbnail.png",
                                       "pathway", "thumbnail"))
        self.assert_only(self.make_bundle(m), "E_TYPE")

    def test_plot_with_tsv_format(self):
        m = base_manifest()
        m["artifacts"][0]["type"] = "plot"
        m["artifacts"][0]["id"] = "pathway.gsea_table.treated_vs_control.tsv"
        self.assert_only(self.make_bundle(m), "E_TYPE")

    def test_params_value_is_a_path(self):
        m = base_manifest()
        m["params"]["geneset_db"] = "/data/x"
        self.assert_only(self.make_bundle(m), "E_PARAM")

    def test_params_value_is_a_url(self):
        m = base_manifest()
        m["params"]["source"] = "https://example.org/sets.gmt"
        self.assert_only(self.make_bundle(m), "E_PARAM")

    def test_directory_name_does_not_match_module(self):
        bundle = self.make_bundle(base_manifest(), name="PRJ042.gsva")
        self.assert_only(bundle, "E_DIRNAME")


def published_de_plots_manifest():
    """A de_plots manifest in the per-contrast layout."""
    m = base_manifest()
    m["module"] = "de_plots"
    m["params"] = {"alpha": 0.05, "lfc_threshold": 0, "top_n": 20}
    m["metrics"] = {"n_samples": 6, "n_genes": 30}
    cid = "treated_vs_control"
    m["artifacts"] = (
        plot_pair("de_plots", "de_plots.pca", "PRJ042.pca", "eda", "pca")
        + [artifact("de_plots.requested_genes", "table", "tsv", "PRJ042.requested_genes.tsv", "eda", "requested_genes")]
        + plot_pair("de_plots", "de_plots.volcano." + cid, "%s/PRJ042.%s.volcano" % (cid, cid), "contrast", "volcano", cid)
        + plot_pair("de_plots", "de_plots.gene_expression.%s.top_p1" % cid,
                    "%s/PRJ042.%s.gene_expression.top.p1" % (cid, cid), "contrast", "gene_expression", cid))
    return m


def published_pathway_manifest():
    """A pathway manifest in the per-database layout."""
    m = base_manifest()
    cid = "treated_vs_control"
    m["artifacts"] = []
    for db in ("hallmark", "c2"):
        m["artifacts"] += [
            artifact("pathway.gsea_table.%s.%s" % (cid, db), "table", "tsv",
                     "%s/tables/PRJ042.%s.%s.gsea.tsv" % (db, cid, db), "pathway", "gsea_table", cid),
            artifact("pathway.ora_table.%s.%s" % (cid, db), "table", "tsv",
                     "%s/tables/PRJ042.%s.%s.ora.tsv" % (db, cid, db), "pathway", "ora_table", cid),
        ] + plot_pair("pathway", "pathway.gsea_dotplot.%s.%s" % (cid, db),
                      "%s/plots/PRJ042.%s.%s.gsea_dotplot" % (db, cid, db), "pathway", "gsea_dotplot", cid)
    return m


class TestPublishedOption(ValidatorTestCase):
    """--published: any directory name; every other rule kept."""

    def run_codes(self, *args):
        code, out, _ = self.run_cli(*args)
        lines = [line for line in out.splitlines() if line]
        return code, {line.split(": ")[1] for line in lines}, lines

    def test_default_mode_rejects_published_names(self):
        for name, manifest in (("plots", published_de_plots_manifest()), ("pathway", published_pathway_manifest())):
            bundle = self.make_bundle(manifest, name=name)
            code, codes, lines = self.run_codes(bundle)
            self.assertEqual((code, codes), (1, {"E_DIRNAME"}), "\n".join(lines))

    def test_published_mode_accepts_published_names(self):
        for name, manifest in (("plots", published_de_plots_manifest()), ("pathway", published_pathway_manifest()),
                               ("de", base_manifest()), ("any-name_1.x", base_manifest())):
            bundle = self.make_bundle(manifest, name=name)
            code, out, _ = self.run_cli("--published", bundle)
            self.assertEqual((code, out), (0, ""), name)
            code, out, _ = self.run_cli("--published", "--json", bundle)
            self.assertEqual(code, 0)
            self.assertTrue(json.loads(out)["valid"])

    def test_new_layouts_pass_in_default_mode_under_bundle_names(self):
        self.assert_valid(self.make_bundle(published_de_plots_manifest(), name="PRJ042.de_plots"))
        self.assert_valid(self.make_bundle(published_pathway_manifest(), name="PRJ042.pathway"))

    def test_published_mode_keeps_every_other_rule(self):
        m = published_pathway_manifest()
        bundle = self.make_bundle(m, name="pathway")
        os.remove(os.path.join(bundle, m["artifacts"][0]["path"]))
        code, codes, lines = self.run_codes("--published", bundle)
        self.assertEqual((code, codes), (1, {"E_PATH"}), "\n".join(lines))
        m = published_de_plots_manifest()
        m["artifacts"] = [a for a in m["artifacts"] if a["format"] != "pdf"]
        code, codes, lines = self.run_codes("--published", self.make_bundle(m, name="plots"))
        self.assertEqual((code, codes), (1, {"E_PAIR"}), "\n".join(lines))
        m = base_manifest()
        m["status"] = "done"
        code, codes, lines = self.run_codes("--published", self.make_bundle(m, name="de"))
        self.assertEqual((code, codes), (1, {"E_SCHEMA"}), "\n".join(lines))

    def test_published_mode_with_schema_only(self):
        code, out, _ = self.run_cli("--published", "--schema-only", self.make_bundle(base_manifest(), name="de"))
        self.assertEqual((code, out), (0, ""))


def id_bundle_manifest(module, arts):
    m = base_manifest()
    m["module"] = module
    m["params"] = {}
    m["metrics"] = {}
    m["artifacts"] = arts
    return m


def plot_pair(module, stem_id, path_stem, section, kind, contrast_id=None):
    return [artifact("%s.png" % stem_id, "plot", "png", "%s.png" % path_stem, section, kind, contrast_id),
            artifact("%s.pdf" % stem_id, "plot", "pdf", "%s.pdf" % path_stem, section, kind, contrast_id)]


class TestArtifactIdRule(ValidatorTestCase):
    def test_id_not_starting_with_module_and_kind(self):
        m = base_manifest()
        m["artifacts"][0]["id"] = "pathway.gsea.treated_vs_control"
        self.assert_only(self.make_bundle(m), "E_ID")

    def test_kind_prefix_without_boundary(self):
        m = base_manifest()
        m["artifacts"][0]["id"] = "pathway.gsea_tables.treated_vs_control"
        self.assert_only(self.make_bundle(m), "E_ID")

    def test_plot_id_without_format_suffix(self):
        m = base_manifest()
        m["artifacts"][1]["id"] = "pathway.gsea_dotplot.treated_vs_control.hallmark"
        self.assert_only(self.make_bundle(m), "E_ID")

    def test_contrast_set_but_missing_from_id(self):
        m = base_manifest()
        m["artifacts"][0]["id"] = "pathway.gsea_table"
        self.assert_only(self.make_bundle(m), "E_ID")

    def test_two_segments_after_contrast(self):
        arts = plot_pair("de_plots", "de_plots.gene_expression.c1.top.p1",
                         "plots/PRJ042.c1.gene_expression.top.p1", "contrast", "gene_expression", "c1")
        m = id_bundle_manifest("de_plots", arts)
        lines = self.assert_only(self.make_bundle(m, name="PRJ042.de_plots"), "E_ID")
        self.assertEqual(len(lines), 2)

    def test_example_ids_are_accepted(self):
        cases = {
            "pathway": [
                artifact("pathway.gsea_table.treated_vs_control", "table", "tsv",
                         "tables/PRJ042.treated_vs_control.gsea.tsv", "pathway", "gsea_table",
                         "treated_vs_control"),
                *plot_pair("pathway", "pathway.gsea_dotplot.treatedA_vs_control.hallmark",
                           "plots/PRJ042.treatedA_vs_control.hallmark.gsea_dotplot", "pathway",
                           "gsea_dotplot", "treatedA_vs_control"),
                *plot_pair("pathway", "pathway.ora_dotplot.treatedA_vs_control.c2",
                           "plots/PRJ042.treatedA_vs_control.c2.ora_dotplot", "pathway",
                           "ora_dotplot", "treatedA_vs_control"),
            ],
            "gsva": [
                artifact("gsva.gsva_table.hallmark", "table", "tsv", "tables/PRJ042.hallmark.gsva_scores.tsv",
                         "gsva", "gsva_table"),
                *plot_pair("gsva", "gsva.gsva_heatmap.hallmark", "plots/PRJ042.hallmark.gsva_heatmap",
                           "gsva", "gsva_heatmap"),
            ],
            "wgcna": plot_pair("wgcna", "wgcna.soft_threshold", "plots/PRJ042.wgcna_soft_threshold",
                               "wgcna", "soft_threshold"),
            "string_ppi": plot_pair("string_ppi", "string_ppi.ppi_network.treatedA_vs_control",
                                    "plots/PRJ042.treatedA_vs_control.string_ppi.network", "string_ppi",
                                    "ppi_network", "treatedA_vs_control"),
            "deseq2": [
                artifact("deseq2.de_table.treatedA_vs_control", "table", "tsv",
                         "tables/PRJ042.treatedA_vs_control.deseq2.results.tsv", "contrast", "de_table",
                         "treatedA_vs_control"),
                artifact("deseq2.samples_removed", "table", "tsv", "tables/PRJ042.samples_removed.tsv",
                         "eda", "samples_removed"),
                artifact("deseq2.de_table.a.b", "table", "tsv", "tables/PRJ042.a.b.deseq2.results.tsv",
                         "contrast", "de_table", "a.b"),
            ],
            "de_plots": plot_pair("de_plots", "de_plots.gene_expression.treatedA_vs_control.top_p1",
                                  "plots/PRJ042.treatedA_vs_control.gene_expression.top.p1", "contrast",
                                  "gene_expression", "treatedA_vs_control"),
        }
        for module, arts in cases.items():
            with self.subTest(module=module):
                m = id_bundle_manifest(module, arts)
                self.assert_valid(self.make_bundle(m, name="PRJ042.%s" % module))

    def test_id_function_directly(self):
        self.assertIsNone(vm.id_problem("wgcna.soft_threshold.pdf", "wgcna", "soft_threshold", None, "plot", "pdf"))
        self.assertIsNotNone(vm.id_problem("wgcna.soft_threshold_table", "wgcna", "soft_threshold", None,
                                           "table", "tsv"))
        self.assertIsNone(vm.id_problem("deseq2.de_table.a.b", "deseq2", "de_table", "a.b", "table", "tsv"))


class TestTopAndMetricRules(ValidatorTestCase):
    def test_duplicate_db_gs_name(self):
        m = base_manifest()
        tops = m["metrics"]["contrasts"][0]["top_pathways"]
        tops[1]["gs_name"] = tops[0]["gs_name"]
        self.assert_only(self.make_bundle(m), "E_TOP")

    def test_same_gs_name_in_two_dbs_is_accepted(self):
        m = base_manifest()
        tops = m["metrics"]["contrasts"][0]["top_pathways"]
        tops[1]["gs_name"] = tops[0]["gs_name"]
        tops[1]["db"] = "c2"
        self.assert_valid(self.make_bundle(m))

    def test_padj_out_of_order(self):
        m = base_manifest()
        tops = m["metrics"]["contrasts"][0]["top_pathways"]
        tops[0]["padj"], tops[1]["padj"] = 0.03, 0.02
        self.assert_only(self.make_bundle(m), "E_TOP")

    def test_ora_with_numeric_nes(self):
        m = base_manifest()
        m["metrics"]["contrasts"][0]["top_pathways"][1]["nes"] = 1.2
        self.assert_only(self.make_bundle(m), "E_TOP")

    def test_spearman_with_n_one(self):
        m = base_manifest()
        m["metrics"]["replicate_correlation"][0]["n"] = 1
        self.assert_only(self.make_bundle(m), "E_METRIC")

    def test_repeated_group(self):
        m = base_manifest()
        m["metrics"]["replicate_correlation"][1]["group"] = "control"
        self.assert_only(self.make_bundle(m), "E_METRIC")

    def test_groups_out_of_order(self):
        m = base_manifest()
        m["metrics"]["replicate_correlation"] = [
            {"group": "treatedA", "n": 2, "min_spearman": 0.9},
            {"group": "control", "n": 2, "min_spearman": 0.9},
        ]
        self.assert_only(self.make_bundle(m), "E_METRIC")

    def test_lower_case_before_upper_case_is_out_of_order(self):
        m = base_manifest()
        m["metrics"]["replicate_correlation"] = [
            {"group": "b", "n": 2, "min_spearman": 0.9},
            {"group": "B", "n": 2, "min_spearman": 0.9},
        ]
        self.assert_only(self.make_bundle(m), "E_METRIC")

    def test_upper_case_before_lower_case_is_in_order(self):
        m = base_manifest()
        m["metrics"]["replicate_correlation"] = [
            {"group": "B", "n": 2, "min_spearman": 0.9},
            {"group": "b", "n": 2, "min_spearman": 0.9},
        ]
        self.assert_valid(self.make_bundle(m))


class TestStrictJSON(ValidatorTestCase):
    def manifest_text(self):
        return json.dumps(base_manifest(), indent=2)

    def test_nan(self):
        text = self.manifest_text().replace('"mapped_fraction": 0.9', '"mapped_fraction": NaN')
        self.assertIn("NaN", text)
        bundle = self.make_bundle(base_manifest(), raw_manifest=text.encode())
        self.assert_only(bundle, "E_JSON")

    def test_infinity(self):
        text = self.manifest_text().replace('"n_genes": 30', '"n_genes": -Infinity')
        bundle = self.make_bundle(base_manifest(), raw_manifest=text.encode())
        self.assert_only(bundle, "E_JSON")

    def test_duplicate_key(self):
        text = self.manifest_text().replace('"status": "ok",', '"status": "ok",\n  "status": "empty",')
        bundle = self.make_bundle(base_manifest(), raw_manifest=text.encode())
        self.assert_only(bundle, "E_JSON")

    def test_not_json(self):
        bundle = self.make_bundle(base_manifest(), raw_manifest=b"module: pathway\n")
        self.assert_only(bundle, "E_JSON")

    def test_not_utf8(self):
        text = self.manifest_text().replace("A title", "café").encode("latin-1")
        bundle = self.make_bundle(base_manifest(), raw_manifest=text)
        self.assert_only(bundle, "E_JSON")

    def test_no_manifest(self):
        bundle = self.make_bundle(base_manifest())
        os.remove(os.path.join(bundle, "manifest.json"))
        self.assert_only(bundle, "E_JSON")

    def test_missing_directory(self):
        self.assert_only(os.path.join(self.tmp, "PRJ042.pathway"), "E_JSON")


class TestEmptyResultBundles(ValidatorTestCase):
    def test_empty_and_skipped(self):
        for status, reason in (("empty", "no_enriched_sets"), ("skipped", "too_few_samples")):
            with self.subTest(status=status):
                m = base_manifest()
                m["status"] = status
                m["status_reason"] = reason
                m["artifacts"] = []
                m["metrics"] = {"n_samples": 6, "n_genes": 30}
                self.assert_valid(self.make_bundle(m, name="PRJ042_%s.pathway" % status))

    def test_stub_convention(self):
        m = {"schema_version": "1.0", "module": "wgcna", "analysis_id": "PRJ042", "status": "skipped",
             "status_reason": "stub", "params": {}, "artifacts": [], "metrics": {}, "warnings": []}
        self.assert_valid(self.make_bundle(m, name="PRJ042.wgcna"))


class TestUsageAndSchemaErrors(ValidatorTestCase):
    def test_no_arguments(self):
        code, _, err = self.run_cli()
        self.assertEqual(code, 2)
        self.assertIn("usage", err.lower())

    def test_unknown_option(self):
        code, _, _ = self.run_cli("--bogus", self.tmp)
        self.assertEqual(code, 2)

    def test_unimplemented_keyword(self):
        with open(SCHEMA_PATH, encoding="utf-8") as handle:
            schema = json.load(handle)
        schema["properties"]["warnings"]["uniqueItems"] = True
        path = os.path.join(self.tmp, "schema_copy.json")
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(schema, handle)
        bundle = self.make_bundle(base_manifest())
        code, _, err = self.run_cli("--schema", path, bundle)
        self.assertEqual(code, 2)
        self.assertIn("uniqueItems", err)

    def test_unimplemented_keyword_deep_in_defs(self):
        with open(SCHEMA_PATH, encoding="utf-8") as handle:
            schema = json.load(handle)
        schema["$defs"]["artifact"]["properties"]["path"]["format"] = "uri-reference"
        path = os.path.join(self.tmp, "schema_copy.json")
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(schema, handle)
        code, _, _ = self.run_cli("--schema", path, self.make_bundle(base_manifest()))
        self.assertEqual(code, 2)

    def test_unreadable_schema(self):
        code, _, _ = self.run_cli("--schema", os.path.join(self.tmp, "absent.json"),
                                  self.make_bundle(base_manifest()))
        self.assertEqual(code, 2)

    def test_schema_only_skips_file_rules(self):
        m = base_manifest()
        bundle = self.make_bundle(m, name="PRJ042.gsva")
        os.remove(os.path.join(bundle, m["artifacts"][0]["path"]))
        code, out, _ = self.run_cli("--schema-only", bundle)
        self.assertEqual((code, out), (0, ""))


class TestSeveralBundles(ValidatorTestCase):
    def test_one_valid_one_invalid(self):
        good = self.make_bundle(base_manifest(), name="good.pathway")
        bad_manifest = base_manifest()
        bad_manifest["status"] = "done"
        bad = self.make_bundle(bad_manifest, name="bad.pathway")
        code, out, _ = self.run_cli(good, bad)
        self.assertEqual(code, 1)
        self.assertTrue(all(line.startswith(bad + ": ") for line in out.splitlines()))
        code, out, _ = self.run_cli("--json", good, bad)
        self.assertEqual(code, 1)
        report = json.loads(out)
        self.assertFalse(report["valid"])
        self.assertEqual([(b["bundle"], b["valid"]) for b in report["bundles"]], [(good, True), (bad, False)])
        self.assertTrue(report["bundles"][1]["errors"])


def mock_manifest(schema_version="1.1"):
    """A manifest of a bundle-writing module outside the RNA-seq set, with the 1.1 formats."""
    return {
        "schema_version": schema_version,
        "module": "mock_py_gpu",
        "analysis_id": "PRJ042",
        "status": "ok",
        "status_reason": None,
        "params": {"seed": 42},
        "artifacts": [
            artifact("mock_py_gpu.checkpoint", "data", "h5ad", "data/PRJ042.h5ad", "single_cell", "checkpoint"),
            artifact("mock_py_gpu.multimodal", "data", "h5mu", "data/PRJ042.h5mu", "single_cell", "multimodal"),
            artifact("mock_py_gpu.summary_page", "data", "html", "PRJ042.summary.html", "single_cell", "summary_page"),
            artifact("mock_py_gpu.cluster_sizes", "table", "tsv", "tables/PRJ042.cluster_sizes.tsv", "single_cell", "cluster_sizes"),
        ],
        "metrics": {"n_cells": 200, "n_genes": 50},
        "warnings": [],
    }


class TestSchemaVersion11AndAllowLists(ValidatorTestCase):
    """Schema 1.1: open module and section names of a fixed form, allow-lists in the validator."""

    def run_codes(self, *args):
        code, out, _ = self.run_cli(*args)
        lines = [line for line in out.splitlines() if line]
        return code, {line.split(": ")[1] for line in lines}, lines

    def test_schema_version_1_1_with_a_default_module(self):
        m = base_manifest()
        m["schema_version"] = "1.1"
        self.assert_valid(self.make_bundle(m))

    def test_new_module_rejected_by_default(self):
        bundle = self.make_bundle(mock_manifest())
        code, codes, lines = self.run_codes(bundle)
        self.assertEqual((code, codes), (1, {"E_VOCAB"}), "\n".join(lines))
        self.assertTrue(any(": E_VOCAB: /module: " in line for line in lines))
        self.assertTrue(any(": E_VOCAB: /artifacts/0/section: " in line for line in lines))

    def test_new_module_accepted_when_listed(self):
        bundle = self.make_bundle(mock_manifest())
        code, out, _ = self.run_cli("--modules", "mock_py_gpu,mock_r_anndata", "--sections", "single_cell", bundle)
        self.assertEqual((code, out), (0, ""))
        code, out, _ = self.run_cli("--any-module", "--any-section", "--json", bundle)
        self.assertEqual(code, 0)
        self.assertTrue(json.loads(out)["valid"])

    def test_new_module_rejected_when_not_listed(self):
        bundle = self.make_bundle(mock_manifest())
        code, codes, lines = self.run_codes("--modules", "mock_r_anndata", "--any-section", bundle)
        self.assertEqual((code, codes), (1, {"E_VOCAB"}), "\n".join(lines))
        self.assertEqual(len(lines), 1)
        code, codes, lines = self.run_codes("--any-module", bundle)
        self.assertEqual((code, codes), (1, {"E_VOCAB"}), "\n".join(lines))
        self.assertEqual(len(lines), 4)   # one per artifact section

    def test_module_list_replaces_the_default_list(self):
        code, codes, lines = self.run_codes("--modules", "mock_py_gpu", self.make_bundle(base_manifest()))
        self.assertEqual((code, codes), (1, {"E_VOCAB"}), "\n".join(lines))

    def test_new_formats(self):
        for fmt in ("h5ad", "h5mu", "html"):
            m = mock_manifest()
            m["artifacts"] = [a for a in m["artifacts"] if a["format"] == fmt]
            bundle = self.make_bundle(m, name="PRJ042_%s.mock_py_gpu" % fmt)
            code, out, _ = self.run_cli("--any-module", "--any-section", bundle)
            self.assertEqual((code, out), (0, ""), fmt)

    def test_new_formats_are_not_plots(self):
        m = mock_manifest()
        m["artifacts"][2]["type"] = "plot"
        m["artifacts"][2]["id"] = "mock_py_gpu.summary_page.html"
        code, codes, lines = self.run_codes("--any-module", "--any-section", self.make_bundle(m))
        self.assertEqual((code, codes), (1, {"E_TYPE"}), "\n".join(lines))

    def test_new_format_extension_rule(self):
        m = mock_manifest()
        m["artifacts"][0]["path"] = "data/PRJ042.h5"
        code, codes, lines = self.run_codes("--any-module", "--any-section", self.make_bundle(m))
        self.assertEqual((code, codes), (1, {"E_EXT"}), "\n".join(lines))

    def test_bad_module_pattern(self):
        for bad in ("Mock_py", "mock-py", "1mock", "_mock", "m" * 65, ""):
            m = mock_manifest()
            m["module"] = bad
            bundle = self.make_bundle(m, name="PRJ042.bad")
            for options in ((), ("--any-module", "--any-section")):
                code, out, _ = self.run_cli(*options, bundle)
                lines = [line for line in out.splitlines() if line]
                self.assertEqual(code, 1, bad)
                self.assertTrue(any(": E_SCHEMA: /module: " in line for line in lines), "%r\n%s" % (bad, "\n".join(lines)))
                self.assertFalse(any(": E_VOCAB: /module: " in line for line in lines), bad)

    def test_bad_section_pattern(self):
        m = mock_manifest()
        m["artifacts"][3]["section"] = "Single cell"
        code, codes, lines = self.run_codes("--any-module", "--any-section", self.make_bundle(m))
        self.assertEqual((code, codes), (1, {"E_SCHEMA"}), "\n".join(lines))
        self.assertTrue(any(": E_SCHEMA: /artifacts/3/section: " in line for line in lines))

    def test_longest_name_accepted(self):
        name = "m" + "_" * 62 + "z"
        m = mock_manifest()
        m["module"] = name
        m["artifacts"] = []
        code, out, _ = self.run_cli("--modules", name, self.make_bundle(m, name="PRJ042." + name))
        self.assertEqual((code, out), (0, ""))

    def test_schema_only_does_not_apply_allow_lists(self):
        code, out, _ = self.run_cli("--schema-only", self.make_bundle(mock_manifest()))
        self.assertEqual((code, out), (0, ""))

    def test_published_mode_keeps_allow_lists(self):
        code, codes, lines = self.run_codes("--published", self.make_bundle(mock_manifest(), name="mock"))
        self.assertEqual((code, codes), (1, {"E_VOCAB"}), "\n".join(lines))
        code, out, _ = self.run_cli("--published", "--any-module", "--any-section", self.make_bundle(mock_manifest(), name="mock2"))
        self.assertEqual((code, out), (0, ""))

    def test_dirname_rule_with_new_module(self):
        bundle = self.make_bundle(mock_manifest(), name="PRJ042.mock_r_anndata")
        code, codes, lines = self.run_codes("--any-module", "--any-section", bundle)
        self.assertEqual((code, codes), (1, {"E_DIRNAME"}), "\n".join(lines))

    def test_id_rule_with_new_module(self):
        m = mock_manifest()
        m["artifacts"][0]["id"] = "mock_r_anndata.checkpoint"
        code, codes, lines = self.run_codes("--any-module", "--any-section", self.make_bundle(m))
        self.assertEqual((code, codes), (1, {"E_ID"}), "\n".join(lines))

    def test_bad_option_values(self):
        bundle = self.make_bundle(base_manifest())
        for args in (("--modules", "Bad-Name"), ("--modules", ","), ("--sections", "eda,No"),
                     ("--modules", "deseq2", "--any-module"), ("--sections", "eda", "--any-section")):
            with contextlib.redirect_stderr(io.StringIO()):
                code, _, _ = self.run_cli(*(args + (bundle,)))
            self.assertEqual(code, 2, args)

    def test_api_defaults_are_the_rna_seq_lists(self):
        self.assertEqual(vm.DEFAULT_MODULES, ("deseq2", "de_plots", "pathway", "gsva", "wgcna", "string_ppi"))
        self.assertEqual(vm.DEFAULT_SECTIONS, ("eda", "contrast", "multi_contrast", "pathway", "gsva", "wgcna", "string_ppi"))
        schema = vm.Schema(SCHEMA_PATH)
        bundle = self.make_bundle(mock_manifest())
        codes = {p[0] for p in vm.validate_bundle(bundle, schema)}
        self.assertEqual(codes, {"E_VOCAB"})
        self.assertEqual(vm.validate_bundle(bundle, schema, modules=None, sections=None), [])


# Names a 1.2 manifest accepts and a 1.0 or 1.1 manifest refuses.
STATUS_REASONS_1_2 = [
    "too_few_cells", "single_sample_cohort", "unsupported_chemistry", "default_skipped_chemistry",
    "no_raw_matrix", "no_velocity_input", "no_matching_cells", "too_few_cell_types",
    "modality_absent", "species_not_supported", "cell_limit_exceeded", "skip_flag_set",
]
MODULES_1_2 = [
    "qc_doublets", "integration", "annotation", "composition", "programs_tfs", "communication",
    "trajectory_velocity", "cnv", "vdj", "pseudobulk", "subsets",
]
SECTIONS_1_2 = [
    "qc", "doublets", "integration", "annotation", "markers", "composition", "programs",
    "communication", "trajectory", "cnv", "vdj", "subset",
]


def annotation_manifest():
    """A schema 1.2 per-analysis bundle (annotation) with an .h5ad checkpoint, tables and a figure."""
    return {
        "schema_version": "1.2",
        "module": "annotation",
        "analysis_id": "PRJ042",
        "status": "ok",
        "status_reason": None,
        "params": {"species": "human", "tissue_type": "general", "seed": 42},
        "artifacts": [
            artifact("annotation.checkpoint", "data", "h5ad", "data/PRJ042.checkpoint.h5ad", "annotation", "checkpoint"),
            artifact("annotation.consensus", "table", "tsv", "tables/PRJ042.consensus.tsv", "annotation", "consensus"),
            artifact("annotation.label_umap.celltypist.png", "plot", "png",
                     "plots/PRJ042.label_umap.celltypist.png", "annotation", "label_umap"),
            artifact("annotation.label_umap.celltypist.pdf", "plot", "pdf",
                     "plots/PRJ042.label_umap.celltypist.pdf", "annotation", "label_umap"),
            artifact("annotation.markers", "table", "tsv", "tables/PRJ042.markers.tsv", "markers", "markers"),
        ],
        "metrics": {"n_cells": 1200, "n_samples": 4},
        "warnings": ["celltypist_no_pan_tissue_default:human:general"],
    }


def cell_type_manifest():
    """A schema 1.2 per-cell-type bundle (pseudobulk deseq2 of one cell type) with an .h5ad checkpoint."""
    return {
        "schema_version": "1.2",
        "module": "deseq2",
        "analysis_id": "PRJ042__b_cell",
        "status": "ok",
        "status_reason": None,
        "params": {"alpha": 0.05, "seed": 42},
        "artifacts": [
            artifact("deseq2.checkpoint", "data", "h5ad", "data/PRJ042__b_cell.checkpoint.h5ad", "eda", "checkpoint"),
            artifact("deseq2.results.treated_vs_control", "table", "tsv",
                     "tables/PRJ042__b_cell.treated_vs_control.results.tsv", "contrast", "results",
                     "treated_vs_control"),
        ],
        "metrics": {"n_samples": 6, "n_genes": 30,
                    "contrasts": [{"contrast_id": "treated_vs_control", "n_tested": 30, "n_up": 3, "n_down": 2}]},
        "warnings": [],
    }


class TestSchemaVersion12(ValidatorTestCase):
    """Schema 1.2: single-cell status reasons, modules and sections, accepted in a 1.2 manifest only."""

    def run_lines(self, *args):
        code, out, _ = self.run_cli(*args)
        return code, [line for line in out.splitlines() if line]

    def same_as_unknown(self, make, name, unknown, *options):
        """Assert that a manifest carrying `name` gives the output of one carrying `unknown`."""
        code, lines = self.run_lines(*(options + (make(name),)))
        ref_code, ref_lines = self.run_lines(*(options + (make(unknown),)))
        self.assertEqual(ref_code, 1)
        self.assertTrue(ref_lines)
        strip = lambda found, n: [line.split(": ", 1)[1].replace("'%s'" % n, "'NAME'").replace('"%s"' % n, '"NAME"')
                                  for line in found]
        self.assertEqual((code, strip(lines, name)), (ref_code, strip(ref_lines, unknown)))
        return lines

    def test_lists(self):
        self.assertEqual(vm.SCHEMA_VERSIONS, ("1.0", "1.1", "1.2"))
        self.assertEqual(vm.SINGLE_CELL_MODULES, tuple(MODULES_1_2))
        self.assertEqual(vm.SINGLE_CELL_SECTIONS, tuple(SECTIONS_1_2))
        self.assertEqual((len(STATUS_REASONS_1_2), len(MODULES_1_2), len(SECTIONS_1_2)), (12, 11, 12))
        schema = vm.Schema(SCHEMA_PATH)
        self.assertEqual(schema.root["$defs"]["status_reason_1_0"]["enum"], [None] + STATUS_REASONS)
        self.assertEqual(schema.root["$defs"]["status_reason_1_2"]["enum"],
                         [None] + STATUS_REASONS + STATUS_REASONS_1_2)

    def test_per_analysis_bundle_with_checkpoint(self):
        bundle = self.make_bundle(annotation_manifest())
        self.assert_valid(bundle)
        code, out, _ = self.run_cli("--json", "--published", bundle)
        self.assertEqual(code, 0)
        self.assertTrue(json.loads(out)["valid"])
        self.assertEqual(vm.validate_bundle(bundle, vm.Schema(SCHEMA_PATH)), [])

    def test_checkpoint_is_not_opened(self):
        m = annotation_manifest()
        bundle = self.make_bundle(m)
        checkpoint = os.path.join(bundle, m["artifacts"][0]["path"])
        os.chmod(checkpoint, 0)
        self.addCleanup(os.chmod, checkpoint, 0o644)
        self.assert_valid(bundle)

    def test_per_cell_type_bundle_with_checkpoint(self):
        m = cell_type_manifest()
        self.assert_valid(self.make_bundle(m, name="PRJ042__b_cell.deseq2"))
        published = self.make_bundle(m, name=os.path.join("secondary", "pseudobulk", "PRJ042__b_cell.deseq2"))
        self.assert_valid(published)
        code, out, _ = self.run_cli("--published", published)
        self.assertEqual((code, out), (0, ""))

    def test_per_subset_bundle(self):
        m = annotation_manifest()
        m["analysis_id"] = "PRJ042__lymphoid"
        m["artifacts"].append(artifact("annotation.subset_definition", "table", "tsv",
                                       "tables/PRJ042__lymphoid.subset_definition.tsv", "subset", "subset_definition"))
        self.assert_valid(self.make_bundle(m, name="PRJ042__lymphoid.annotation"))

    def test_every_new_status_reason_accepted(self):
        for reason in STATUS_REASONS_1_2:
            for status in ("empty", "skipped"):
                with self.subTest(reason=reason, status=status):
                    m = annotation_manifest()
                    m["status"] = status
                    m["status_reason"] = reason
                    self.assert_valid(self.make_bundle(m, name="PRJ042_%s_%s.annotation" % (reason, status)))

    def test_every_earlier_status_reason_accepted(self):
        for reason in STATUS_REASONS:
            with self.subTest(reason=reason):
                m = cell_type_manifest()
                m["status"] = "empty"
                m["status_reason"] = reason
                self.assert_valid(self.make_bundle(m, name="PRJ042_%s.deseq2" % reason))

    def test_unknown_status_reason_refused(self):
        m = annotation_manifest()
        m["status"] = "empty"
        m["status_reason"] = "no_gene_sets"
        lines = self.assert_only(self.make_bundle(m), "E_SCHEMA")
        allowed = ", ".join(json.dumps(r) for r in [None] + STATUS_REASONS + STATUS_REASONS_1_2)
        self.assertEqual([line.split(": ", 1)[1] for line in lines],
                         ['E_SCHEMA: /status_reason: must be one of [%s], got "no_gene_sets"' % allowed])

    def test_reason_still_required_when_empty_or_skipped(self):
        for status in ("empty", "skipped"):
            with self.subTest(status=status):
                m = annotation_manifest()
                m["status"] = status
                self.assert_schema_error(m, "/status_reason", name="PRJ042_%s.annotation" % status)

    def test_new_status_reasons_refused_before_1_2_as_an_unknown_one(self):
        allowed = ", ".join(json.dumps(r) for r in [None] + STATUS_REASONS)
        for version in ("1.0", "1.1"):
            def make(reason):
                m = base_manifest()
                m["schema_version"] = version
                m["status"] = "skipped"
                m["status_reason"] = reason
                return self.make_bundle(m, name="PRJ042_%s_%s.pathway" % (version, reason))
            for reason in STATUS_REASONS_1_2:
                with self.subTest(version=version, reason=reason):
                    lines = self.same_as_unknown(make, reason, "no_gene_sets")
                    self.assertEqual([line.split(": ", 1)[1] for line in lines],
                                     ['E_SCHEMA: /status_reason: must be one of [%s], got "%s"' % (allowed, reason)])

    def test_new_modules_accepted(self):
        for module in MODULES_1_2:
            with self.subTest(module=module):
                m = annotation_manifest()
                m["module"] = module
                m["artifacts"] = []
                self.assert_valid(self.make_bundle(m, name="PRJ042." + module))

    def test_new_modules_refused_before_1_2_as_an_unknown_one(self):
        for version in ("1.0", "1.1"):
            def make(module):
                m = base_manifest()
                m["schema_version"] = version
                m["module"] = module
                m["artifacts"] = []
                return self.make_bundle(m, name=os.path.join(version, "PRJ042." + module))
            for module in MODULES_1_2:
                for options in ((), ("--published",)):
                    with self.subTest(version=version, module=module, options=options):
                        lines = self.same_as_unknown(make, module, "cellchat", *options)
                        self.assertEqual(len(lines), 1)
                        self.assertIn(": E_VOCAB: /module: ", lines[0])

    def test_new_sections_accepted(self):
        for section in SECTIONS_1_2:
            with self.subTest(section=section):
                m = base_manifest()
                m["schema_version"] = "1.2"
                for art in m["artifacts"]:
                    art["section"] = section
                self.assert_valid(self.make_bundle(m, name="PRJ042_%s.pathway" % section))

    def test_new_sections_refused_before_1_2_as_an_unknown_one(self):
        for version in ("1.0", "1.1"):
            def make(section):
                m = base_manifest()
                m["schema_version"] = version
                for art in m["artifacts"]:
                    art["section"] = section
                return self.make_bundle(m, name="PRJ042_%s_%s.pathway" % (version, section))
            for section in SECTIONS_1_2:
                with self.subTest(version=version, section=section):
                    lines = self.same_as_unknown(make, section, "results")
                    self.assertEqual(len(lines), 3)   # one per artifact
                    self.assertTrue(all(": E_VOCAB: /artifacts/" in line for line in lines))

    def test_unknown_module_and_section_refused(self):
        m = annotation_manifest()
        m["module"] = "cellchat"
        m["artifacts"] = []
        code, lines = self.run_lines(self.make_bundle(m, name="PRJ042.cellchat"))
        self.assertEqual(code, 1)
        self.assertEqual([line.split(": ", 1)[1] for line in lines],
                         ["E_VOCAB: /module: module 'cellchat' is not in the accepted list (%s)"
                          % ", ".join(vm.DEFAULT_MODULES + tuple(MODULES_1_2))])
        m = annotation_manifest()
        m["artifacts"][4]["section"] = "results"
        code, lines = self.run_lines(self.make_bundle(m))
        self.assertEqual(code, 1)
        self.assertEqual([line.split(": ", 1)[1] for line in lines],
                         ["E_VOCAB: /artifacts/4/section: section 'results' is not in the accepted list (%s)"
                          % ", ".join(vm.DEFAULT_SECTIONS + tuple(SECTIONS_1_2))])

    def test_options_replace_the_lists(self):
        bundle = self.make_bundle(annotation_manifest())
        code, lines = self.run_lines("--modules", "deseq2", bundle)
        self.assertEqual(code, 1)
        self.assertEqual([line.split(": ")[1:3] for line in lines], [["E_VOCAB", "/module"]])
        code, lines = self.run_lines("--sections", "eda", bundle)
        self.assertEqual(code, 1)
        self.assertEqual({line.split(": ")[1] for line in lines}, {"E_VOCAB"})
        self.assertEqual(len(lines), 5)   # one per artifact
        for options in (("--modules", "annotation", "--sections", "annotation,markers"),
                        ("--any-module", "--any-section"), ("--schema-only",)):
            code, out, _ = self.run_cli(*(options + (bundle,)))
            self.assertEqual((code, out), (0, ""), options)
        schema = vm.Schema(SCHEMA_PATH)
        codes = {p[0] for p in vm.validate_bundle(bundle, schema, modules=vm.DEFAULT_MODULES)}
        self.assertEqual(codes, {"E_VOCAB"})

    def test_unknown_version_lists_the_three_versions(self):
        m = annotation_manifest()
        m["schema_version"] = "99.0"
        bundle = self.make_bundle(m)
        code, lines = self.run_lines("--schema-only", bundle)
        self.assertEqual(code, 1)
        self.assertEqual([line.split(": ", 1)[1] for line in lines],
                         ['E_SCHEMA: /schema_version: must be one of ["1.0", "1.1", "1.2"], got "99.0"'])


class TestSchemaFile(unittest.TestCase):
    def test_schema_loads_and_declares_draft_2020_12(self):
        schema = vm.Schema(SCHEMA_PATH)
        self.assertEqual(schema.root["$schema"], "https://json-schema.org/draft/2020-12/schema")
        self.assertEqual(schema.root["properties"]["schema_version"]["enum"], list(vm.SCHEMA_VERSIONS))

    def test_ecma_pattern_rewrite(self):
        self.assertEqual(vm.ecma_pattern("^a$"), "^a\\Z")
        self.assertEqual(vm.ecma_pattern("^[$]\\$$"), "^[$]\\$\\Z")


if __name__ == "__main__":
    unittest.main()
