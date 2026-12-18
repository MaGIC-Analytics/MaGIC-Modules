//
// DIFFERENTIAL_ANALYSIS: DESeq2, DE plots, pathway enrichment and the optional GSVA, WGCNA and
// STRING modules, for one or more analyses in one run.
//
// Isolation rule: every per-analysis channel is paired by join on the whole meta
// map and gathered by groupTuple on the whole meta map. No positional or pooling operator is
// used, and no field of the meta map is read, so analyses that share an id but differ in any
// other key stay apart. The reference inputs and the modules' figure-code files are value
// inputs and are the only inputs shared across analyses.
//

include { DESEQ2        } from '../../../modules/magic/deseq2/main'
include { DE_PLOTS      } from '../../../modules/magic/de/plots/main'
include { PATHWAY       } from '../../../modules/magic/pathway/main'
include { GSVA          } from '../../../modules/magic/gsva/main'
include { WGCNA         } from '../../../modules/magic/wgcna/main'
include { STRING_PPI    } from '../../../modules/magic/string/ppi/main'

workflow DIFFERENTIAL_ANALYSIS {

    take:
    ch_matrix             // channel: [ meta, counts, txi ]            txi may be []
    ch_design             // channel: [ meta, metadata, contrasts ]
    ch_geneset_db         // value channel: path or []
    ch_extra_gmt          // value channel: path(s) or []
    ch_string_db          // value channel: path or []
    ch_genes_of_interest  // value channel: path or []
    run_gsva              // boolean
    run_wgcna             // boolean
    run_string_ppi        // boolean

    main:

    //
    // The figure-code file of each plotting module, from the module's own assets/ folder, found by
    // the same relative layout as the include statements above.
    //
    def modules_dir = "${moduleDir}/../../../modules/magic"
    def de_plots_code   = file("${modules_dir}/de/plots/assets/magic_de_plots.R", checkIfExists: true)
    def pathway_code    = file("${modules_dir}/pathway/assets/magic_pathway_plots.R", checkIfExists: true)
    def gsva_code       = file("${modules_dir}/gsva/assets/magic_gsva_plots.R", checkIfExists: true)
    def wgcna_code      = file("${modules_dir}/wgcna/assets/magic_wgcna_plots.R", checkIfExists: true)
    def string_ppi_code = file("${modules_dir}/string/ppi/assets/magic_string_ppi_plots.R", checkIfExists: true)

    //
    // DESEQ2 input: matrix and design paired by the whole meta map. An analysis with a matrix
    // but no design (or the reverse), or a meta map given twice, stops the run.
    //
    ch_deseq2_input = ch_matrix
        .join(ch_design, failOnMismatch: true, failOnDuplicate: true)

    DESEQ2(ch_deseq2_input)

    //
    // Per-contrast results, normalised once to exactly one item per analysis: [ meta, list ]
    // sorted by file name. Several contrasts give a list, one contrast a bare path (wrapped),
    // and no testable contrast no item at all (the optional output is absent), which the
    // remainder join on the always-present contrasts table turns into an empty list.
    //
    ch_results = DESEQ2.out.contrasts
        .join(DESEQ2.out.results, remainder: true)
        .map { meta, _contrasts, results ->
            def files = results == null ? [] : (results instanceof List ? results : [ results ])
            [ meta, files.sort(false) { f -> f.name } ]
        }

    //
    // VST with the optional batch-corrected VST ([] when absent), then the remaining tables,
    // each joined on the whole meta map.
    //
    ch_vst_pair = DESEQ2.out.vst
        .join(DESEQ2.out.vst_batch_corrected, remainder: true)
        .map { meta, vst, vst_batch_corrected -> [ meta, vst, vst_batch_corrected == null ? [] : vst_batch_corrected ] }

    ch_de_plots_input = ch_vst_pair
        .join(DESEQ2.out.normalized_counts, failOnMismatch: true, failOnDuplicate: true)
        .join(DESEQ2.out.sample_metadata, failOnMismatch: true, failOnDuplicate: true)
        .join(DESEQ2.out.contrasts, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_results, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_matrix.map { meta, counts, _txi -> [ meta, counts ] }, failOnMismatch: true, failOnDuplicate: true)

    ch_vst_metadata = DESEQ2.out.vst
        .join(DESEQ2.out.sample_metadata, failOnMismatch: true, failOnDuplicate: true)

    DE_PLOTS(ch_de_plots_input, ch_genes_of_interest, de_plots_code)

    PATHWAY(ch_results, ch_geneset_db, ch_extra_gmt, pathway_code)

    ch_bundles_mixed = DESEQ2.out.bundle
        .mix(DE_PLOTS.out.bundle, PATHWAY.out.bundle)

    if (run_gsva) {
        GSVA(ch_vst_metadata, ch_geneset_db, ch_extra_gmt, gsva_code)
        ch_bundles_mixed = ch_bundles_mixed.mix(GSVA.out.bundle)
    }

    if (run_wgcna) {
        WGCNA(ch_vst_metadata, wgcna_code)
        ch_bundles_mixed = ch_bundles_mixed.mix(WGCNA.out.bundle)
    }

    if (run_string_ppi) {
        STRING_PPI(ch_results, ch_string_db, string_ppi_code)
        ch_bundles_mixed = ch_bundles_mixed.mix(STRING_PPI.out.bundle)
    }

    //
    // Bundles gathered per analysis on the whole meta map, sorted by directory name.
    //
    ch_bundles = ch_bundles_mixed
        .groupTuple()
        .map { meta, dirs -> [ meta, dirs.sort(false) { d -> d.name } ] }

    //
    // The figure-code files of the modules that ran, sorted by name, for the stage notebooks.
    //
    def figure_code_files = [ de_plots_code, pathway_code ] +
        (run_gsva ? [ gsva_code ] : []) + (run_wgcna ? [ wgcna_code ] : []) + (run_string_ppi ? [ string_ppi_code ] : [])
    ch_figure_code = channel.value(figure_code_files.sort(false) { f -> f.name })

    emit:
    bundles     = ch_bundles          // channel: [ meta, [ bundle dirs ] ]
    results     = ch_results          // channel: [ meta, [ per-contrast tables ] ]; [] when no contrast was testable
    vst         = DESEQ2.out.vst      // channel: [ meta, vst ]
    figure_code = ch_figure_code      // value channel: [ figure-code files of the modules that ran ], sorted by name
}
