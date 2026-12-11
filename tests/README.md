# magic-modules test scaffold

Interface for every task that adds or tests a module or subworkflow here (tasks 03 to 07 and
11 of the magic-rnaseq v1.0 build). Owned by task 02, together with `nf-test.config`,
`tests/config/`, `tests/lib/`, `tests/schemas/` (the summary schema is not here: it is
`magic-rnaseq/assets/summary.schema.json`, with the local module `SUMMARY_JSON`, PLAN.md 14.14 item 1),
`tests/scaffold/` and `.github/workflows/`. Do not edit these files from another task; if one
needs a change, stop and ask the user.

Contents: 1 running tests and lint, 2 test data, 3 manifest helper, 4 validator, 5 manifest
schema 1.0, 6 fixture map, 7 module-local fixtures and network-free tests, 8 snapshots,
9 pipelines that install these modules.

## 1. Running tests and lint

Everything runs through the `nfx` wrapper (never a host install):

```bash
WS=/home/alex/github/modules-workspace
NFX="$WS/magic-containers/containers/magic-devtools/nfx"
cd "$WS/magic-modules"
export NFT_WORKDIR="$WS/.nfx-home/nft/task_NN"          # one directory per task, under $WS

$NFX nf-test test modules/magic/<tool>/tests/main.nf.test --profile docker
$NFX nf-test test modules/magic/<tool>/tests/main.nf.test --profile docker --update-snapshot   # first recording only
$NFX nf-core modules lint <tool>                          # e.g. tximport, de/plots
$NFX nf-core subworkflows lint <name>
$NFX nextflow lint modules/magic/<tool>/main.nf
```

- Profile flag: `--profile docker` (PLAN.md 14.1 item 4). The root `nf-test.config` already
  defaults to `docker`; a `--profile X` on the command line replaces that default.
- Wave 4 tasks share this working tree: run **only your own paths**. Never `nf-test test`
  without a path, never `--all`, never `--fix`, never `--update-snapshot` on someone else's test.
- nf-test keeps its plugins (`nft-utils@2.0.0`, `nft-csv@0.1.0`) in `magic-modules/.nf-test/plugins`
  whatever `NFT_WORKDIR` says. Task 02's own runs downloaded them (the priming run of PLAN.md
  14.2 item 4 and section 15), so parallel runs do not race on the download. `.nf-test/` and
  `.nf-test.log` are git-ignored.
- The test working directories land in `$NFT_WORKDIR` (the root `nf-test.config` has
  `workDir = System.getenv("NFT_WORKDIR") ?: ".nf-test"`).
- Shared test configuration: `tests/config/nf-test.config` (strict syntax). Process defaults
  `cpus = 2`, `memory = 6.GB`, `time = 1.h`, ceilings `resourceLimits = [cpus: 4, memory: 15.GB,
  time: 2.h]`; profiles `docker` (`runOptions '-u $(id -u):$(id -g) --platform=linux/amd64'`, no
  `--network` flag), `apptainer`, `singularity`.
- `nextflow lint` skips files named `nf-test.config` by default; to lint the shared test
  configuration use `$NFX nextflow lint -exclude .nextflow tests/config/nf-test.config`.
- Accepted lint messages (PLAN.md 14.1 item 3): Nextflow's "The `when` section is deprecated"
  warning; `test_snap_versions` on the
  `differential_analysis` subworkflow. (The `SUMMARY_JSON` versions-topic warning
  no longer arises here: that module is `magic-rnaseq/modules/local/summary_json`, PLAN.md 14.14
  items 1 and 7.)
- `nf-core modules lint` accepts `ghcr.io/...` container names because `.nf-core.yml` has
  `container-registry: [ghcr.io]` (lint reports "Container prefix is correct:
  ghcr.io/magic-analytics/magic-r-de:1.0.1"; first seen in task 02's probe, on `1.0.0`). That probe showed that lint fails
  `has_meta_topics` when `main.nf` emits `topic: versions` and `meta.yml` declares no `topics:`
  section; `nf-core modules lint <tool> --fix` writes that section (inspect the result).
- Self-test of the scaffold: `$NFX nf-test test tests/scaffold/main.nf.test --profile docker`
  (two tests: a real run and a stub run of `SCAFFOLD_SELFTEST`, a small process in the
  community Python image that copies a bundle and summarises the upstream matrix).

## 2. Test data

Two parameters, both defined in `tests/config/nf-test.config`:

| Parameter | Value | Use |
|---|---|---|
| `params.modules_testdata_base_path` | `'https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/'` (with the trailing slash) | upstream nf-core fixtures |
| `params.magic_testdata_base` | `env('MAGIC_TESTDATA_BASE')`, no trailing slash; `nfx` exports `$WS/magic-testdata`, CI sets `${{ github.workspace }}/magic-testdata` | fixtures in the sibling `magic-testdata` checkout |

If `MAGIC_TESTDATA_BASE` is unset, `params.magic_testdata_base` is the sentinel
`MAGIC_TESTDATA_BASE_is_not_set`; a missing-file error containing that text means "export the
variable" (`env()` returns `null` for an unset variable under Nextflow 26.10.5).

Build paths like this, always with `checkIfExists: true`:

```groovy
when {
    process {
        """
        input[0] = [
            [ id:'PRJ042' ],
            file(params.magic_testdata_base + '/rnaseq/de/fixtures/bundles_synthetic/ok/PRJ042.deseq2', checkIfExists: true)
        ]
        input[1] = file(params.modules_testdata_base_path + 'genomics/mus_musculus/rnaseq_expression/SRP254919.salmon.merged.gene_counts.top1000cov.tsv', checkIfExists: true)
        """
    }
}
```

**`then`-block rule.** Config params are visible inside the `when { process { """ ... """ } }`
text (that text is Nextflow code). They are not reliably visible in `then` blocks; a `then`
block that needs a fixture path uses `System.getenv('MAGIC_TESTDATA_BASE')`:

```groovy
then {
    def hostile = System.getenv('MAGIC_TESTDATA_BASE') + '/rnaseq/de/fixtures/bundles_synthetic/hostile_invalid/PRJ042.pathway'
    assert MagicManifest.validate(hostile) != []
}
```

## 3. Manifest helper (`tests/lib/MagicManifest.groovy`)

nf-test 0.9.5 puts the classes of `libDir = "tests/lib"` (root `nf-test.config`) on the test
classpath. Task 02's scaffold test proves that the class loads and works when nf-test is
started from the repository root. Use it in every module and subworkflow test that produces a
bundle; there is no other sanctioned pattern:

```groovy
then {
    assertAll(
        { assert process.success },
        { assert MagicManifest.validate(process.out.bundle[0][1]) == [] },   // List<String> of validator error lines
        { assert MagicManifest.read(process.out.bundle[0][1]).status == 'ok' } // Map parsed from manifest.json
    )
}
```

- `MagicManifest.validate(dir)` accepts a `String`, `File` or `Path`, runs
  `python3 tests/schemas/validate_manifest.py --json <dir>` (relative to the directory nf-test
  was started from, i.e. the repository root), and returns the error lines; `[]` means valid. It
  never throws for an invalid bundle. A missing `python3`, a validator exit status of 2, or
  unparsable output comes back as a one-item list starting with `MagicManifest:`.
- `MagicManifest.validate(dir, true)` runs the validator with `--published` (any directory
  name, every other rule unchanged), for a bundle copied under a pipeline's published folder name.
- `MagicManifest.read(dir)` returns `manifest.json` as a `Map`.
- `python3` is the one on the `PATH` of the nf-test process: Python 3.14 inside the
  devtools image under `nfx`, the runner's Python in CI. The validator needs the standard
  library only.

## 4. Validator (`tests/schemas/validate_manifest.py`)

```text
python3 tests/schemas/validate_manifest.py [--schema PATH] [--schema-only] [--published] [--json] BUNDLE_DIR [BUNDLE_DIR ...]
exit 0  every bundle valid
exit 1  at least one bundle invalid
exit 2  usage error, unreadable schema, or a schema keyword the validator does not implement
default output: one line per problem, "<bundle dir>: <rule code>: <JSON pointer>: <message>"
--json output : {"valid": bool, "bundles": [{"bundle": str, "valid": bool, "errors": [str, ...]}]}
--schema-only : apply E_JSON and E_SCHEMA only
--published   : accept any bundle directory name (E_DIRNAME not applied), for bundles published
                under a pipeline's own folder names; every other rule unchanged
--schema      : defaults to manifest.schema.json beside the script
```

The JSON pointer is RFC 6901; the empty pointer is the manifest root. Standard library only,
Python 3.10 to 3.14. The schema file is the single source of truth for `E_SCHEMA`: the validator
interprets it through a documented keyword subset and exits 2 on any other keyword. Patterns
use ECMA-262 end-of-string semantics (`$` does not match before a final newline).

| Code | Rule |
|---|---|
| `E_JSON` | `manifest.json` exists in the bundle root, is UTF-8, and is strict JSON: no `NaN`, `Infinity` or `-Infinity`, no duplicate object keys |
| `E_SCHEMA` | conforms to `manifest.schema.json` |
| `E_DIRNAME` | the bundle directory name ends with `.` followed by the manifest's `module` (not applied with `--published`) |
| `E_PATH` | every `artifacts[].path` has no `..` segment, resolves inside the bundle (symbolic links resolved), and is an existing, non-empty regular file |
| `E_EXT` | the file name ends with `.` followed by the artifact's `format` |
| `E_MAGIC` | a `png` file starts with the 8-byte PNG signature; a `pdf` file starts with `%PDF-` |
| `E_UNIQUE` | artifact `id`s unique; artifact `path`s unique; `metrics.contrasts[].contrast_id` unique |
| `E_TYPE` | `type` is `plot` exactly when `format` is `png` or `pdf` |
| `E_PAIR` | every `png` plot has a `pdf` plot whose `path` and `id` equal its own apart from the final `.png` / `.pdf`, and the reverse |
| `E_ID` | artifact id is `<module>.<kind>[.<contrast_id>][.<db_key>]`, plus `.<format>` for plots (see 5.3) |
| `E_TOP` | within one `top_pathways` list: distinct (`db`, `gs_name`); `padj` non-decreasing; every `ora` entry has `nes: null` |
| `E_METRIC` | `replicate_correlation`: unique `group`s, in C-locale order; `min_spearman` null whenever `n < 2` (null is also allowed for `n >= 2`) |
| `E_PARAM` | no `params` string starts with `/` or contains `://` |

Unit tests: `python3 -m unittest discover -s tests/schemas -p 'test_*.py' -v` (host Python,
standard library; builds its bundles in a temporary directory, honours `TMPDIR`).
Cross-check against the reference implementation (inside the image only):
`$NFX shell -c 'python3 tests/schemas/crosscheck_jsonschema.py "$MAGIC_TESTDATA_BASE"/rnaseq/de/fixtures/bundles_synthetic/*/*'`.
One known, deliberate difference: Python's `jsonschema` lets `$` match before a final newline,
so it accepts a warning such as `"vst_log2_fallback\n"`, which this validator rejects.

## 5. Manifest schema 1.0 (`tests/schemas/manifest.schema.json`)

Normative field table: section 4.6 of `tasks/task_02_modules_scaffold_and_fixtures.md`
(PLAN.md 14.7), encoding PLAN.md 6.7 as amended by 14.6, 14.7, 14.10 and 14.11. `ID` means
`^[A-Za-z0-9_.-]{1,64}$`.

| Field | Constraint |
|---|---|
| top level | object; exactly these nine keys, all required: `schema_version`, `module`, `analysis_id`, `status`, `status_reason`, `params`, `artifacts`, `metrics`, `warnings` |
| `schema_version` | constant `"1.0"` |
| `module` | `deseq2`, `de_plots`, `pathway`, `gsva`, `wgcna`, `string_ppi` |
| `analysis_id` | string, `ID` |
| `status` | `ok`, `empty`, `skipped` |
| `status_reason` | `null` or one of the closed vocabulary below; must be a string when `status` is `empty` or `skipped` |
| `params` | object; every value a string, number, boolean or `null` (no arrays, no objects) |
| `params.geneset_source`, `params.string_source` | when present: `bundled`, `custom`, `none` |
| `artifacts` | array (may be empty) of artifact objects |
| artifact object | exactly nine keys, all required: `id`, `type`, `format`, `path`, `section`, `kind`, `contrast_id`, `title`, `caption` |
| `artifacts[].id` | `^[A-Za-z0-9_.-]{1,200}$`, built by rule `E_ID` |
| `artifacts[].type` | `table`, `plot`, `data` |
| `artifacts[].format` | `tsv`, `png`, `pdf`, `rds`, `json` |
| `artifacts[].path` | `^[A-Za-z0-9_.-]+(/[A-Za-z0-9_.-]+)*$` (relative, forward slashes, no spaces) |
| `artifacts[].section` | `eda`, `contrast`, `multi_contrast`, `pathway`, `gsva`, `wgcna`, `string_ppi` |
| `artifacts[].kind` | `^[a-z][a-z0-9_]{0,63}$` (open vocabulary; the report treats unknown kinds generically) |
| `artifacts[].contrast_id` | `null` or `ID` |
| `artifacts[].title` | string, 1 to 200 characters |
| `artifacts[].caption` | string, 0 to 2000 characters |
| `metrics` | object, open; the keys below are typed |
| `metrics.n_samples`, `metrics.n_genes` | integer >= 0 (`6.0` counts as an integer, `true` does not) |
| `metrics.mapped_fraction` | number in [0, 1] or `null` |
| `metrics.contrasts` | array of at most 200 objects, each with required `contrast_id` (`ID`); optional `n_tested`, `n_up`, `n_down` (integer >= 0), `alpha` (0 < alpha <= 1), `lfc_threshold` (>= 0), `top_pathways`; other keys allowed |
| `metrics.contrasts[].top_pathways` | at most 5 objects with exactly `db` (1 to 64 chars), `gs_name` (1 to 256, any characters), `method` (`gsea`, `ora`), `direction` (`up`, `down`), `nes` (number or `null`), `padj` (number in [0, 1], never null) |
| `metrics.replicate_correlation` | array of objects with exactly `group` (1 to 200 chars), `n` (integer >= 0), `min_spearman` (number in [-1, 1] or `null`) |
| `warnings` | array of strings `^[a-z][a-z0-9_]{0,63}(:[^\u0000-\u001F]{1,200})?$`: a code, optionally `:` and 1 to 200 characters of detail without control characters (free text, so consumers must escape it) |

### 5.1 Closed `status_reason` vocabulary (PLAN.md 14.7 item 2)

`no_reference_data`, `no_contrasts`, `no_contrasts_testable`, `too_few_samples`,
`too_few_genes`, `no_genes_pass_filter`, `no_mapped_genes`, `no_sets_tested`,
`no_enriched_sets`, `no_degs`, `no_edges`, `no_modules`, `no_plots`, `stub`.

Stub manifests (every module's `stub:` block): `status: "skipped"`, `status_reason: "stub"`,
`params: {}`, `artifacts: []`, `metrics: {}`, `warnings: []`.

### 5.2 Warnings

Form `code` or `code:detail`. Codes PLAN.md fixes (the schema checks only the form):

- `DESEQ2`: `apeglm_fallback_ashr:<id>`, `batch_col_missing`,
  `batch_correction_skipped_confounded`, `batch_correction_skipped_single_level`,
  `vst_small_matrix_fallback`, `dispersion_fit_fallback`, `vst_log2_fallback`, `no_degs:<id>`
  (14.6 item 5); `samples_missing_from_matrix:<n>`, `contrast_skipped_low_replicates:<id>`,
  `low_replication:<id>` (14.10 item 2); `contrast_skipped_unfittable_design:<id>`,
  `design_unfittable_after_drop` (14.11 item 1); `size_factors_poscounts_fallback` (14.18 item 4:
  `--sf_type ratio` fell back to `poscounts` because every gene has a zero in some sample).
- `PATHWAY` and `GSVA`: `db_not_found:<key>` (14.8, 14.11 item 8).

**Order of `warnings` in a `deseq2` manifest** (PLAN.md 14.11 item 13; the validator does not
check it, the fixtures and `DESEQ2` follow it):

1. `samples_missing_from_matrix`, then `design_unfittable_after_drop`;
2. per contrast row, in input order, that row's `contrast_skipped_*` or `low_replication` code;
3. the `batch_*` codes;
4. `size_factors_poscounts_fallback` (added by task 15, first of this group because size factors
   come before dispersions), `dispersion_fit_fallback`, `vst_small_matrix_fallback`,
   `vst_log2_fallback`;
5. `apeglm_fallback_ashr:<id>` and `no_degs:<id>`, in contrast row order.

A matrix of fewer than 1000 genes always records `vst_small_matrix_fallback` before any
`vst_log2_fallback`.

**`replicate_correlation` groups** are listed in C-locale order (byte order of UTF-8, which is
Python's `sorted()` of `str`): `B` before `b`, `control` before `treatedA`.

### 5.3 Artifact id rule (`E_ID`, PLAN.md 14.7 item 4)

`<module>.<kind>[.<contrast_id>][.<db_key>]`, with `.png` / `.pdf` appended for plots; the two
files of one figure differ only in that suffix. The check: the id starts with `<module>.<kind>`;
when `contrast_id` is not null the next part is `.<contrast_id>` (matched literally, so contrast
IDs may contain dots); a plot id ends with `.<format>`; what remains between those parts is
empty or exactly one segment `.` + `[A-Za-z0-9_-]+`. A file's extension equals its `format`.
Accepted examples:

```text
pathway.gsea_table.treated_vs_control
pathway.gsea_dotplot.treatedA_vs_control.hallmark.png
pathway.ora_dotplot.treatedA_vs_control.c2.pdf
gsva.gsva_table.hallmark
gsva.gsva_heatmap.hallmark.png
wgcna.soft_threshold.pdf
string_ppi.ppi_network.treatedA_vs_control.png
deseq2.de_table.treatedA_vs_control
deseq2.samples_removed
de_plots.gene_expression.treatedA_vs_control.top_p1.png
```

Rejected: `de_plots.gene_expression.c1.top.p1.png` (two segments after the contrast), a plot
id without its `.png` / `.pdf`, an id that omits a non-null `contrast_id`.

### 5.4 `params` holds scalars only: comma lists stay one string

The schema forbids arrays (and objects) inside `params`. A comma-list command-line option is
written to `params` as the **single string it arrived as**:

```json
"params": { "species": "human", "dbs": "hallmark,c2", "geneset_source": "bundled" }
```

never `"dbs": ["hallmark", "c2"]`. This applies to `--dbs` (tasks 05 and 06), `--genes` and
`--color_by` (task 04), `--traits` (task 06) and any other list option. In R, keep the raw
option text (`opt$dbs`) for the manifest and split a copy for the analysis; `jsonlite` would
serialise a split character vector as a JSON array, which the validator rejects with
`E_SCHEMA` at `/params/dbs`. An absent option is `null`, not `""` and not `[]`.

### 5.5 Other R `jsonlite` habits the validator catches

| Habit | Effect | Fix |
|---|---|---|
| scalars not unboxed (`toJSON(list(status = "ok"))`) | `"status": ["ok"]` fails `E_SCHEMA` | `auto_unbox = TRUE`, or `jsonlite::unbox()` per scalar |
| `NA` written as a string (`"NA"`) or `NA` with `na = "string"` | a number field holds a string | `na = "null"`; build missing numbers as `NA` and let `toJSON(..., na = "null")` write `null` |
| an empty `artifacts` or `warnings` written as `{}` (empty named list) | `E_SCHEMA` at `/artifacts` | use `list()` (unnamed) or `I(character(0))` |
| an empty `params` or `metrics` written as `[]` | `E_SCHEMA` at `/params` | use `setNames(list(), character(0))` or `structure(list(), names = character(0))` |
| a one-element array collapsed to a scalar by `auto_unbox` (one warning, one contrast, one artifact) | `E_SCHEMA` (string where an array is required) | wrap arrays in `I()` or build them as unnamed lists of lists |
| non-finite numbers (`NaN`, `Inf`) | written as strings such as `"NaN"` under the default `na` handling (`E_SCHEMA`); a literal `NaN` token, as other writers produce, fails `E_JSON` | turn them into `NA` and write with `na = "null"` |
| the default `digits = 4` | numbers are rounded to 4 decimal places, so a small `padj` can become `0`; not a schema error, but wrong | `digits = NA` (full precision) |

## 6. Fixture map (`magic-testdata/rnaseq/de/`, read through `params.magic_testdata_base`)

Full provenance and expected values: `magic-testdata/rnaseq/de/README.md` and
`magic-testdata/rnaseq/de/fixtures/multiqc_data/README.md`.

`inputs/`: `SRP254919.{metadata,contrasts}.csv`, `two_factor.{metadata,contrasts}.csv`,
`two_cohort/cohort_{A,B}.{counts.tsv,metadata.csv,contrasts.csv}`,
`human_toy.treated_vs_control.deseq2.results.tsv`. The SRP254919 count matrix itself is read
from upstream:
`params.modules_testdata_base_path + 'genomics/mus_musculus/rnaseq_expression/SRP254919.salmon.merged.gene_counts.top1000cov.tsv'`.

`fixtures/bundles_synthetic/<set>/PRJ042.<module_key>/` (analysis `PRJ042`; samples
`PRJ042_S01` to `S06`; conditions `control` S01 S02, `treatedA` S03 S04, `treatedB` S05 S06;
contrasts `treatedA_vs_control`, `treatedB_vs_control`; 30 genes `TOYG00000000001` to `...030`):

| Set | Bundles | Verdict | Purpose |
|---|---|---|---|
| `ok/` | all six module keys, `status: ok` | valid | happy path; `deseq2` warnings `low_replication:treatedA_vs_control`, `low_replication:treatedB_vs_control`, `vst_small_matrix_fallback`; replicate groups 0.97 / 0.93 / 0.91 |
| `skipped/` | `PRJ042.wgcna` `skipped` / `too_few_samples` | valid | skipped path |
| `empty/` | `PRJ042.pathway` `empty` / `no_enriched_sets`: GSEA and ORA tables per contrast (no significant set), no plots, `top_pathways: []` | valid | empty path |
| `de_warnings/` | `PRJ042.deseq2` `ok`: `treatedA_vs_control` tested, `treatedB_vs_control` skipped, `PRJ042_S07` removed (`deseq2.samples_removed`), both small-matrix fallbacks | valid | PLAN.md 14.10 items 2, 3, 5; 14.11 items 2, 13 |
| `no_contrasts/` | `PRJ042.deseq2` `empty` / `no_contrasts_testable` (S04, S06 removed); `PRJ042.de_plots` `ok` (pca, sample_distance only); `PRJ042.pathway`, `PRJ042.string_ppi` `skipped` / `no_contrasts` | valid | PLAN.md 14.10 item 2, last bullets |
| `hostile_valid/` | `PRJ042.pathway` with a `<script>` gene-set name, a 130-character name, HTML in captions, a quote and a backtick in a `note:` warning; `PRJ042.deseq2` with 51 replicate groups, the first `ctrl <b>grp</b>` | valid | consumers must escape and cap |
| `hostile_invalid/` | `PRJ042.deseq2` with contrast ID `bad id;rm -rf`; `PRJ042.pathway` with seven `top_pathways` | invalid (`E_SCHEMA` only) | negative cases |

**Staging rule.** A test stages the bundles of one set, and may add bundles of other module
keys from `ok/`, but never two bundles with the same module key (consumers treat that as an
error). Examples: the six bundles of `ok/`; `ok/PRJ042.deseq2` + `skipped/PRJ042.wgcna` +
`empty/PRJ042.pathway`; the four bundles of `no_contrasts/`.

MultiQC (each directory passed whole as the `multiqc_data` input; each holds one
`multiqc_data.json`): `fixtures/multiqc_data/` (main: S01 to S06 plus `PRJ042_S07`, dropped after
trimming), `fixtures/multiqc_data_no_raw/` (no `report_saved_raw_data`),
`fixtures/multiqc_data_no_kraken/` (a `--skip_kraken` run), `fixtures/multiqc_data_hostile_ids/`
(adds sample `PRJ042_S08; DROP TABLE` everywhere).

Sample status (pass the file, not the directory, as `sample_status`):
`fixtures/sample_status/one_dropped/failed_samples.tsv` (`PRJ042_S07 trimming no_reads`),
`fixtures/sample_status/none_dropped/failed_samples.tsv` (header only),
`fixtures/sample_status/hostile_id/failed_samples.tsv` (`PRJ042_S07` and
`PRJ042_S08; DROP TABLE filtering no_reads`).

Golden `DESEQ2` bundle: `golden/SRP254919.deseq2/` (task 03; documented in `golden/README.md`).

## 7. Module-local fixtures and network-free tests

- PLAN.md 14.1 item 9: a module may keep small synthetic fixtures, each under 500 KB, in
  `modules/magic/<module>/tests/fixtures/`, with a `README.md` stating the derivation, for cases
  `magic-testdata` does not hold. Address them as `"${moduleTestDir}/fixtures/<file>"`.
- PLAN.md 14.1 item 10: to prove a module needs no network, its `tests/nextflow.config` sets
  `process.containerOptions = '--network none'` (optionally inside `withName`). This works
  because the shared Docker `runOptions` carry no `--network` flag.
- A module's `tests/nextflow.config` holds assignments and blocks only (strict syntax), e.g.
  `process { withName: 'DESEQ2' { ext.args = { params.module_args } } }` with a
  `params { module_args = '' }` default.

## 8. Snapshots

- Snapshot table checksums and the manifest's sorted artifact list (or selected manifest
  fields), plus `versions.yml`. Do not snapshot PNG or PDF checksums: they are not byte-stable
  across runs. Assert instead that each plot file exists, is non-empty and starts with its
  signature (the validator's `E_MAGIC` does this).
- `sanitizeOutput(process.out)` and `getAllFilesFromPath(dir, relative: true, includeDir: true)`
  come from `nft-utils@2.0.0` (`getAllFilesFromDir` still works but is deprecated).
- Run each new test twice; the second run must not rewrite the snapshot.
- Ownership (PLAN.md 14.11 item 10): a later task never regenerates or edits another task's
  snapshot file, including `tests/scaffold/main.nf.test.snap`. If another task's test fails,
  stop, show the failing assertion and the diff, and ask the user. The one exception stays
  (PLAN.md 14.1 item 8, kept by 14.11 item 19): during the freeze, task 11 may update
  `modules/magic/*/tests/*.snap` for version-string changes and record first snapshots of tests
  blocked by a missing package, each listed in its report.

## 9. Pipelines that install these modules

A pipeline that installs these modules or subworkflows must exclude
`modules/magic/**/tests/*` and `subworkflows/magic/**/tests/*` in its own `nf-test.config`
(PLAN.md 14.4 item 7), because those tests need this repository's helper, validator and
`magic_testdata_base` parameter.
