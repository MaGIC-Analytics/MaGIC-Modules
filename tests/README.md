# magic-modules test scaffold

How the modules and subworkflows of this repository are tested, and the shared pieces every
test uses: `nf-test.config`, `tests/config/`, `tests/lib/`, `tests/schemas/` (the summary
schema is not here: it is `magic-rnaseq/assets/summary.schema.json`, with that pipeline's local
module `SUMMARY_JSON`), `tests/scaffold/` and `.github/workflows/`. A change to one of these
files affects every test of the repository.

Contents: 1 running tests and lint, 2 test data, 3 manifest helper, 4 validator, 5 manifest
schema 1.0, 1.1 and 1.2, 6 fixture map, 7 module-local fixtures and network-free tests, 8 snapshots,
9 pipelines that install these modules.

## 1. Running tests and lint

Everything runs through the `nfx` wrapper (never a host install):

```bash
WS=/path/to/workspace                                     # holds magic-modules, magic-containers, magic-testdata
NFX="$WS/magic-containers/containers/magic-devtools/nfx"
cd "$WS/magic-modules"
export NFT_WORKDIR="$WS/.nfx-home/nft/<name>"            # optional: one directory per parallel run, under $WS

$NFX nf-test test modules/magic/<tool>/tests/main.nf.test --profile docker
$NFX nf-test test modules/magic/<tool>/tests/main.nf.test --profile docker --update-snapshot   # first recording only
$NFX nf-core modules lint <tool>                          # e.g. tximport, de/plots
$NFX nf-core subworkflows lint <name>
$NFX nextflow lint modules/magic/<tool>/main.nf
```

- Profile flag: `--profile docker`. The root `nf-test.config` already
  defaults to `docker`; a `--profile X` on the command line replaces that default.
- Several runs sharing one working tree: give each its own `NFT_WORKDIR` and run **only the
  paths you work on**. Never `nf-test test` without a path, never `--all`, never `--fix`,
  never `--update-snapshot` on a test you did not change.
- nf-test keeps its plugins (`nft-utils@2.0.0`, `nft-csv@0.1.0`) in `magic-modules/.nf-test/plugins`
  whatever `NFT_WORKDIR` says. Run one test alone first in a fresh checkout so that the plugins
  are downloaded once; parallel runs then do not race on the download. `.nf-test/` and
  `.nf-test.log` are git-ignored.
- The test working directories land in `$NFT_WORKDIR` (the root `nf-test.config` has
  `workDir = System.getenv("NFT_WORKDIR") ?: ".nf-test"`).
- Shared test configuration: `tests/config/nf-test.config` (strict syntax). Process defaults
  `cpus = 2`, `memory = 6.GB`, `time = 1.h`, ceilings `resourceLimits = [cpus: 4, memory: 15.GB,
  time: 2.h]`; profiles `docker` (`runOptions '-u $(id -u):$(id -g) --platform=linux/amd64'`, no
  `--network` flag), `apptainer`, `singularity`.
- `nextflow lint` skips files named `nf-test.config` by default; to lint the shared test
  configuration use `$NFX nextflow lint -exclude .nextflow tests/config/nf-test.config`.
- Accepted lint messages: Nextflow's "The `when` section is deprecated"
  warning; `test_snap_versions` on the
  `differential_analysis` subworkflow.
- `nf-core modules lint` accepts `ghcr.io/...` container names because `.nf-core.yml` has
  `container-registry: [ghcr.io]` (lint reports "Container prefix is correct:
  ghcr.io/magic-analytics/magic-r-de:1.0.2"). Lint fails
  `has_meta_topics` when `main.nf` emits `topic: versions` and `meta.yml` declares no `topics:`
  section; `nf-core modules lint <tool> --fix` writes that section (inspect the result).
- Self-test of the scaffold: `$NFX nf-test test tests/scaffold/main.nf.test --profile docker`
  (two tests: a real run and a stub run of `SCAFFOLD_SELFTEST`, a small process in the
  community Python image that copies a bundle and summarises the upstream matrix).
- Modules whose container is a local vendor image (`cellranger/*`) keep their stub tests in
  `tests/main.nf.test`, which run in public CI with the container set to a small public image
  (`tests/stub.config`), and the tests of the real tool in `tests/workstation.nf.test`. The
  root `nf-test.config` ignores every `workstation.nf.test` unless `MAGIC_VENDOR_TESTS` is set
  (also when the file is named on the command line), so a run without it, as in CI, never
  starts the vendor image. On a machine that holds the image:
  `MAGIC_VENDOR_TESTS=1 $NFX nf-test test --profile docker --tag cellranger_vendor`.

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
classpath. The scaffold self-test (`tests/scaffold/`) proves that the class loads and works when nf-test is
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
python3 tests/schemas/validate_manifest.py [--schema PATH] [--schema-only] [--published] [--json]
        [--modules LIST | --any-module] [--sections LIST | --any-section] BUNDLE_DIR [BUNDLE_DIR ...]
exit 0  every bundle valid
exit 1  at least one bundle invalid
exit 2  usage error, unreadable schema, or a schema keyword the validator does not implement
default output: one line per problem, "<bundle dir>: <rule code>: <JSON pointer>: <message>"
--json output : {"valid": bool, "bundles": [{"bundle": str, "valid": bool, "errors": [str, ...]}]}
--schema-only : apply E_JSON and E_SCHEMA only
--published   : accept any bundle directory name (E_DIRNAME not applied), for bundles published
                under a pipeline's own folder names; every other rule unchanged
--schema      : defaults to manifest.schema.json beside the script
--modules     : comma-separated module names accepted by E_VOCAB, replacing the default list
                (deseq2,de_plots,pathway,gsva,wgcna,string_ppi; in a 1.2 manifest also
                qc_doublets,integration,annotation,composition,programs_tfs,communication,
                trajectory_velocity,cnv,vdj,pseudobulk,subsets)
--any-module  : any module name of the schema's form
--sections    : comma-separated section names accepted by E_VOCAB, replacing the default list
                (eda,contrast,multi_contrast,pathway,gsva,wgcna,string_ppi; in a 1.2 manifest
                also qc,doublets,integration,annotation,markers,composition,programs,
                communication,trajectory,cnv,vdj,subset)
--any-section : any section name of the schema's form
```

The schema fixes only the form of `module` and `artifacts[].section`; which names are accepted
is an allow-list of the validator. Without these options a 1.0 or 1.1 manifest is checked
against exactly the six RNA-seq modules and their sections, as it always was; a 1.2 manifest
against those names followed by the single-cell modules and their sections (the lists above).
The options replace the default list whatever the schema version. A name list that is empty or
holds a name not of the schema's form is a usage error (exit 2).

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
| `E_VOCAB` | `module` and every `artifacts[].section` are in the active allow-lists (a name that does not have the schema's form is reported as `E_SCHEMA` only); not applied with `--schema-only` |

Unit tests: `python3 -m unittest discover -s tests/schemas -p 'test_*.py' -v` (host Python,
standard library; builds its bundles in a temporary directory, honours `TMPDIR`).
Cross-check against the reference implementation (inside the image only):
`$NFX shell -c 'python3 tests/schemas/crosscheck_jsonschema.py "$MAGIC_TESTDATA_BASE"/rnaseq/de/fixtures/bundles_synthetic/*/*'`.
One known, deliberate difference: Python's `jsonschema` lets `$` match before a final newline,
so it accepts a warning such as `"vst_log2_fallback\n"`, which this validator rejects.

## 5. Manifest schema 1.0, 1.1 and 1.2 (`tests/schemas/manifest.schema.json`)

The fields of the schema (the schema file itself is authoritative). `ID` means
`^[A-Za-z0-9_.-]{1,64}$`.

| Field | Constraint |
|---|---|
| top level | object; exactly these nine keys, all required: `schema_version`, `module`, `analysis_id`, `status`, `status_reason`, `params`, `artifacts`, `metrics`, `warnings` |
| `schema_version` | `"1.0"`, `"1.1"` or `"1.2"` |
| `module` | `^[a-z][a-z0-9_]{0,63}$`; the validator's default allow-list is `deseq2`, `de_plots`, `pathway`, `gsva`, `wgcna`, `string_ppi`, and in a 1.2 manifest also `qc_doublets`, `integration`, `annotation`, `composition`, `programs_tfs`, `communication`, `trajectory_velocity`, `cnv`, `vdj`, `pseudobulk`, `subsets` (`E_VOCAB`) |
| `analysis_id` | string, `ID` |
| `status` | `ok`, `empty`, `skipped` |
| `status_reason` | `null` or one of the closed vocabulary of the manifest's `schema_version` (5.1); must be a string when `status` is `empty` or `skipped` |
| `params` | object; every value a string, number, boolean or `null` (no arrays, no objects) |
| `params.geneset_source`, `params.string_source` | when present: `bundled`, `custom`, `none` |
| `artifacts` | array (may be empty) of artifact objects |
| artifact object | exactly nine keys, all required: `id`, `type`, `format`, `path`, `section`, `kind`, `contrast_id`, `title`, `caption` |
| `artifacts[].id` | `^[A-Za-z0-9_.-]{1,200}$`, built by rule `E_ID` |
| `artifacts[].type` | `table`, `plot`, `data` |
| `artifacts[].format` | `tsv`, `png`, `pdf`, `rds`, `json`, `h5ad`, `h5mu`, `html` |
| `artifacts[].path` | `^[A-Za-z0-9_.-]+(/[A-Za-z0-9_.-]+)*$` (relative, forward slashes, no spaces) |
| `artifacts[].section` | `^[a-z][a-z0-9_]{0,63}$`; the validator's default allow-list is `eda`, `contrast`, `multi_contrast`, `pathway`, `gsva`, `wgcna`, `string_ppi`, and in a 1.2 manifest also `qc`, `doublets`, `integration`, `annotation`, `markers`, `composition`, `programs`, `communication`, `trajectory`, `cnv`, `vdj`, `subset` (`E_VOCAB`) |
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

### 5.1 Closed `status_reason` vocabulary

Every schema version: `no_reference_data`, `no_contrasts`, `no_contrasts_testable`,
`too_few_samples`, `too_few_genes`, `no_genes_pass_filter`, `no_mapped_genes`,
`no_sets_tested`, `no_enriched_sets`, `no_degs`, `no_edges`, `no_modules`, `no_plots`, `stub`.

Schema 1.2 only (a 1.0 or 1.1 manifest with one of them fails `E_SCHEMA` as with any unknown
value):

| Value | Meaning |
|---|---|
| `too_few_cells` | fewer cells than the step's minimum |
| `single_sample_cohort` | one sample left, so a cross-sample step has nothing to do |
| `unsupported_chemistry` | the chemistry cannot give the input the step needs |
| `default_skipped_chemistry` | the step is off by default for this chemistry and was not requested |
| `no_raw_matrix` | the step needs the unfiltered matrix and the input has none |
| `no_velocity_input` | velocity was requested and no splice counts exist |
| `no_matching_cells` | the selection matched no cell |
| `too_few_cell_types` | fewer than two cell types, clusters or groups to compare |
| `modality_absent` | the modality the step reads is not in the run |
| `species_not_supported` | the species has no bundled resource for the step and none was given |
| `cell_limit_exceeded` | the step's only method is refused by a cell cap |
| `skip_flag_set` | the step was turned off by its skip parameter |

The new module names, section names and reasons are gated by version in both places: the schema
picks the `status_reason` vocabulary with `if` `schema_version` is `"1.2"` (`allOf` at the
root), and the validator picks its default allow-lists from `schema_version`.

Stub manifests (every module's `stub:` block): `status: "skipped"`, `status_reason: "stub"`,
`params: {}`, `artifacts: []`, `metrics: {}`, `warnings: []`.

### 5.2 Warnings

Form `code` or `code:detail`. The codes the modules write (the schema checks only the form):

- `DESEQ2`: `apeglm_fallback_ashr:<id>`, `batch_col_missing`,
  `batch_correction_skipped_confounded`, `batch_correction_skipped_single_level`,
  `vst_small_matrix_fallback`, `dispersion_fit_fallback`, `vst_log2_fallback`, `no_degs:<id>`,
  `samples_missing_from_matrix:<n>`, `contrast_skipped_low_replicates:<id>`,
  `low_replication:<id>`, `contrast_skipped_unfittable_design:<id>`,
  `design_unfittable_after_drop`, `size_factors_poscounts_fallback` (`--sf_type ratio` fell
  back to `poscounts` because every gene has a zero in some sample).
- `PATHWAY` and `GSVA`: `db_not_found:<key>`.

**Order of `warnings` in a `deseq2` manifest** (the validator does not
check it, the fixtures and `DESEQ2` follow it):

1. `samples_missing_from_matrix`, then `design_unfittable_after_drop`;
2. per contrast row, in input order, that row's `contrast_skipped_*` or `low_replication` code;
3. the `batch_*` codes;
4. `size_factors_poscounts_fallback` (first of this group because size factors
   come before dispersions), `dispersion_fit_fallback`, `vst_small_matrix_fallback`,
   `vst_log2_fallback`;
5. `apeglm_fallback_ashr:<id>` and `no_degs:<id>`, in contrast row order.

A matrix of fewer than 1000 genes always records `vst_small_matrix_fallback` before any
`vst_log2_fallback`.

**`replicate_correlation` groups** are listed in C-locale order (byte order of UTF-8, which is
Python's `sorted()` of `str`): `B` before `b`, `control` before `treatedA`.

### 5.3 Artifact id rule (`E_ID`)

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

never `"dbs": ["hallmark", "c2"]`. This applies to `--dbs` (`pathway`, `gsva`), `--genes` and
`--color_by` (`de/plots`), `--traits` (`wgcna`) and any other list option. In R, keep the raw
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
| `de_warnings/` | `PRJ042.deseq2` `ok`: `treatedA_vs_control` tested, `treatedB_vs_control` skipped, `PRJ042_S07` removed (`deseq2.samples_removed`), both small-matrix fallbacks | valid | removed samples, a skipped contrast, fallbacks, `deseq2` warning order |
| `no_contrasts/` | `PRJ042.deseq2` `empty` / `no_contrasts_testable` (S04, S06 removed); `PRJ042.de_plots` `ok` (pca, sample_distance only); `PRJ042.pathway`, `PRJ042.string_ppi` `skipped` / `no_contrasts` | valid | no testable contrast: the downstream modules skip |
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

Golden `DESEQ2` bundle: `golden/SRP254919.deseq2/` (documented in `golden/README.md`).

### 6.1 Stage-notebook fixtures (`magic-testdata/scrna/skeleton/`)

Used by the `QUARTO_STAGE` and `QUARTO_ASSEMBLE` tests; derivation in
`magic-testdata/scrna/skeleton/README.md`. Synthetic, analysis `PRJ042`.

- `bundles/PRJ042.mock_py_gpu/` (a 60 x 12 `.h5ad` checkpoint and a table) and
  `bundles/PRJ042.mock_r_anndata/` (a table): manifest schema 1.1, section `single_cell`; they
  validate with `--modules mock_py_gpu,mock_r_anndata --sections single_cell`.
- `frozen/`: the stage notebooks `01_mock_py.qmd` (Jupyter engine) and `02_mock_r.qmd`
  (knitr), their params files and their freeze entries `_freeze/<stage>/`. Each notebook starts
  with a hidden chunk that writes `EXECUTED_<stage>` when it runs, so a test can prove that
  nothing was executed. `01_mock_py` returns a DataFrame as a cell value, so its freeze entry
  holds the two CDN script tags (RequireJS 2.3.6, jQuery 3.5.1) that Quarto records for an HTML
  cell output.

The two modules' tests run the tier images `magic-py-gpu-base` (11.2 GB) and `magic-r-sc-base`
and the assembly image `magic-quarto-assemble`. The `QUARTO_ASSEMBLE` test that re-renders a
published tree in place calls `docker run` on the assembly image from its `then` block and runs
the published `_magic_theme/rebuild_report.sh` exactly as its header comment says, so it needs
the Docker command line beside nf-test (the devtools image and the CI runner have it).

Self-containment is checked twice for the report pages: by the jq rules inside
`rebuild_report.sh` (the module fails on a page that is not self-contained) and by
`selfContainedProblems` in `modules/magic/quarto/assemble/tests/main.nf.test`, which ports the
check of the `quarto/report` tests. The two use the same rules and the same messages; the
`self-containment guard` tests plant one kind of reference each (remote script, stylesheet,
image, `@import` and `url()` inside a CSS `data:` URI, a local file) plus a page that must pass
(a hyperlink and an embedded plotly-like library), and assert that both give the same verdict.
Change both together.

## 7. Module-local fixtures and network-free tests

- A module may keep small synthetic fixtures, each under 500 KB, in
  `modules/magic/<module>/tests/fixtures/`, with a `README.md` stating the derivation, for cases
  `magic-testdata` does not hold. Address them as `"${moduleTestDir}/fixtures/<file>"`.
- To prove a module needs no network, its `tests/nextflow.config` sets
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
- A snapshot changes only when the output it records is meant to change. Never re-record the
  snapshot of a test you did not change (including `tests/scaffold/main.nf.test.snap`) to make
  it pass: a failing snapshot means an output changed; find out why first.

## 9. Pipelines that install these modules

A pipeline that installs these modules or subworkflows must exclude
`modules/magic/**/tests/*` and `subworkflows/magic/**/tests/*` in its own `nf-test.config`,
because those tests need this repository's helper, validator and
`magic_testdata_base` parameter.
