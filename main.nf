#!/usr/bin/env nextflow
/*
 * TAflank -- bait-anchored discovery of mobile genetic elements in
 * gene flanking regions.
 *
 *   bait -> local BLAST -> Tier A (sequence) -> metadata -> Tier B (record)
 *        -> +/-flank windows -> IS homology + replicon typing
 *
 * The bait is a parameter, so this works for relBE or any other gene.
 * Portable: -profile local | firefly | gadi.
 */

def PY = { params.python_exec ?: 'python3' }
// pangraph_blocks.py / pangraph_annotated.py / pangraph_context_summary.py
// import matplotlib. On this arm64 macOS laptop the Nextflow-wired python
// (params.python_exec) is deliberately the bare system /usr/bin/python3
// (see configs/local.config) and does NOT have matplotlib -- only the base
// Anaconda python here does, reached by bypassing the broken `conda` shell
// wrapper and calling its binary directly. viz_python_exec is that separate
// escape hatch, used ONLY by the matplotlib-dependent processes below;
// everything else keeps using PY(). Falls back to PY() itself where a
// profile has not set it.
def PY_VIZ = { params.viz_python_exec ?: PY() }

// Nextflow parses `--tier_a ''` on the command line as the BOOLEAN true, so an
// "empty means keep everything" filter is unexpressible that way: the value
// arrives as the string "true" and matches nothing. Accept `all` (and a bare
// flag) as the explicit way to disable a filter.
def filterOf = { v ->
    (v == null || v == true || v.toString().toLowerCase() in ['all', 'any', '']) ? '' : v.toString()
}

process BUILD_DB {
    publishDir "${projectDir}/blastdb", mode: 'copy'
    input:  path genome_dir
    output: path "${params.db_name}*", emit: db
    script:
    """
    BLAST_BIN='${params.blast_bin}' ${projectDir}/scripts/build_blastdb.sh \\
        ${genome_dir} ${params.db_name} '${params.db_name} (nextflow)'
    """
}

process BAIT_SEARCH {
    publishDir params.outdir, mode: 'copy', pattern: 'bait_hits.tsv'
    publishDir "${params.outdir}/blast", mode: 'copy', pattern: 'blast/*.tsv', saveAs: { it.split('/')[-1] }
    label 'python'
    cpus params.blast_cpus
    // db_files is empty for a pre-formatted database: nt_prok is far too large
    // to stage per task, so it is referenced by absolute path and left in place.
    input:  path bait
            tuple val(db), path(db_files)
    output: path 'bait_hits.tsv',  emit: hits
            path 'blast/*.tsv',     emit: staged
    script:
    def tax = params.taxonomy ? '--taxonomy' : ''
    """
    BLAST_BIN='${params.blast_bin}' ${PY()} ${projectDir}/scripts/bait_search.py \\
        --bait ${bait} --db ${db} --out bait_hits.tsv \\
        --subregions '${filterOf(params.subregions)}' \\
        --full-qcov ${params.full_qcov} \\
        --paralogue-max-pident ${params.paralogue_max_pident} \\
        --task ${params.blast_task} --evalue ${params.evalue} \\
        --max-target-seqs ${params.max_target_seqs} \\
        --num-threads ${task.cpus} ${tax} \\
        --raw-out blast/01_raw.tsv --kept-out blast/02_tier_a.tsv
    """
}

process IMPORT_BLAST {
    publishDir params.outdir, mode: 'copy', pattern: 'bait_hits.tsv'
    publishDir "${params.outdir}/blast", mode: 'copy', pattern: 'blast/*.tsv', saveAs: { it.split('/')[-1] }
    label 'python'
    // An NCBI web BLAST "Hit Table" download IS outfmt 6, so results from the
    // online search can be filtered and processed by exactly the same code as
    // a local one. It carries no slen/stitle, so metadata must come from
    // esummary -- params.meta_source is forced to 'ncbi' below.
    input:  path hit_table
            path bait
    output: path 'bait_hits.tsv', emit: hits
            path 'blast/*.tsv',   emit: staged
    script:
    """
    ${PY()} ${projectDir}/scripts/import_blast.py \\
        --hit-table ${hit_table} --bait ${bait} --out bait_hits.tsv \\
        --subregions '${filterOf(params.subregions)}' \\
        --full-qcov ${params.full_qcov} \\
        --paralogue-max-pident ${params.paralogue_max_pident} \\
        --raw-out blast/01_raw.tsv --kept-out blast/02_tier_a.tsv
    """
}

process FETCH_METADATA {
    publishDir params.outdir, mode: 'copy'
    label 'python'
    input:  path hits
    output: path 'record_metadata.tsv', emit: meta
    script:
    // 'blast'  -> derive from stitle/slen, NO network. Required on compute
    //             nodes without outbound access, and the only workable mode
    //             for a sweep where one esummary per hit is hopeless.
    // 'cache'  -> rebuild from the on-disk cache, no network.
    // 'ncbi'   -> batched esummary (default for small curated sets).
    def mode = params.meta_source == 'blast' ? '--from-blast'
             : params.meta_source == 'cache' ? '--offline' : ''
    """
    ${PY()} ${projectDir}/scripts/fetch_metadata.py \\
        --accessions ${hits} --col sacc --out record_metadata.tsv \\
        --cache ${params.meta_cache} ${mode}
    """
}

process SELECT_LOCI {
    publishDir params.outdir, mode: 'copy', pattern: '*.tsv'
    publishDir "${params.outdir}/blast", mode: 'copy', pattern: 'blast/*.tsv', saveAs: { it.split('/')[-1] }
    label 'python'
    input:  path hits
            path meta
    output: path 'loci_selected.tsv',  emit: sel
            path 'filter_summary.tsv',  emit: audit
            path 'blast/*.tsv',         emit: staged
    script:
    """
    ${PY()} ${projectDir}/scripts/select_loci.py \\
        --hits ${hits} --meta ${meta} --out loci_selected.tsv \\
        --flank ${params.flank} --tier-a '${filterOf(params.tier_a)}' \\
        --replicon-type '${filterOf(params.replicon_type)}' \\
        --organism '${filterOf(params.organism)}' --min-flank ${params.min_flank} \\
        --summary-out filter_summary.tsv \\
        --blast-out blast/03_selected.tsv
    """
}

process EXTRACT_LOCI {
    publishDir params.outdir, mode: 'copy', pattern: 'loci.tsv'
    publishDir params.loci_dir, mode: 'copy', pattern: '*.fa'
    label 'python'
    input:  path sel
    output: path '*.fa',      emit: loci
            path 'loci.tsv',  emit: table
    script:
    def src = params.genome_dir ? "--fasta-dir ${params.genome_dir}" : ''
    def bdb = params.use_blastdb_seq ? "--blastdb ${params.blastdb_path}" : ''
    // Imported web-BLAST hits have no local copy, so the window comes from NCBI.
    def efe = params.hit_table ? "--efetch --efetch-cache ${params.efetch_cache}" : ''
    """
    BLAST_BIN='${params.blast_bin}' ${PY()} ${projectDir}/scripts/extract_loci.py \\
        --selected ${sel} ${src} ${bdb} ${efe} \\
        --out-dir . --out-table loci.tsv --flank ${params.flank}
    """
}

process IS_SEARCH {
    publishDir "${params.outdir}/is", mode: 'copy'
    label 'python'
    input:  path locus
    output: path "*.is.tsv", emit: hits
    script:
    """
    BLAST_BIN='${params.blast_bin}' ${PY()} ${projectDir}/scripts/is_search.py \\
        --locus ${locus} --db ${params.isfinder_db} \\
        --out ${locus.baseName}.is.tsv \\
        --min-length ${params.is_min_length} --evalue ${params.is_evalue} \\
        --max-target ${params.is_max_target}
    """
}

process PLASMIDFINDER {
    publishDir "${params.outdir}/pf", mode: 'copy'
    label 'python'
    input:  val acc
    output: path "*.pf.tsv", emit: hits
    script:
    // Whole parent replicon, never the window: Inc rep genes are rarely within
    // 20 kb of the bait. Source is a FASTA if we have one, else the BLAST db.
    def fa = file("${params.genome_dir}/${acc}.1.fna")
    def src = (params.genome_dir && fa.exists()) ? "--replicon ${fa}"
            : params.hit_table ? "--efetch --efetch-cache ${params.efetch_cache}"
            : "--blastdb ${params.blastdb_path}"
    """
    BLAST_BIN='${params.blast_bin}' ${PY()} ${projectDir}/scripts/plasmidfinder.py \\
        ${src} --db ${params.plasmidfinder_fa} \\
        --accession ${acc} --out ${acc}.pf.tsv \\
        --min-cov ${params.pf_min_cov} --min-id ${params.pf_min_id}
    """
}

process CARGO_SEARCH {
    publishDir "${params.outdir}/cargo", mode: 'copy'
    label 'python'
    input:  path locus
    output: path "*.cargo.tsv", emit: hits
    script:
    """
    BLAST_BIN='${params.blast_bin}' ${PY()} ${projectDir}/scripts/cargo_search.py \\
        --locus ${locus} --db ${params.cargo_fa} \\
        --out ${locus.baseName}.cargo.tsv \\
        --min-pident ${params.cargo_min_pident} --min-cov ${params.cargo_min_cov}
    """
}

process BAKTA {
    publishDir "${params.outdir}/bakta", mode: 'copy'
    label 'bakta'
    cpus 4
    input:  path locus
    output: tuple val(locus.baseName), path("${locus.baseName}.gff3"), emit: gff
            path "${locus.baseName}.faa",                            emit: faa
    // .faa is what Stage 3 clusters. Without it declared here,
    // publishDir copies only the GFF3 and the proteins die with the
    // work directory -- which on Gadi is \$PBS_JOBFS, gone at job end.
    when:   params.run_bakta
    script:
    """
    bakta --db ${params.bakta_db} --output . --prefix ${locus.baseName} \\
          --threads ${task.cpus} --keep-contig-headers --force \\
          ${params.bakta_args} ${locus}
    """
}

process GENE_BLOCKS {
    publishDir "${params.outdir}/blocks", mode: 'copy'
    label 'python'
    input:  tuple val(lid), path(locus), path(is_tsv), path(cargo_tsv), path(gff)
    output: path "*.blocks.tsv", emit: blocks
    script:
    // Annotation source, in order: Bakta GFF -> parent GenBank -> none.
    // The GenBank fallback exists so this merge is testable before Bakta is
    // available; Bakta cannot run on macOS at all (amrfinderplus has no macOS
    // build). Swapping it in changes the source, not the logic.
    def acc  = lid.split('__')[0]
    def gbk  = file("${params.gbk_dir}/${acc}.1.gbk")
    def gsrc = gff.name != 'NO_GFF' ? "--gff ${gff}"
             : (gbk.exists() ? "--gbk ${gbk}" : '')
    """
    ${PY()} ${projectDir}/scripts/gene_blocks.py \\
        --locus ${locus} --is ${is_tsv} --cargo ${cargo_tsv} ${gsrc} \\
        --out ${lid}.blocks.tsv
    """
}

// ---------------------------------------------------------------------------
// pangraph -- Stage 5's "careful pass" (CLAUDE.md), sequence-homology blocks
// as a complement to the gene-name annotation GENE_BLOCKS already produced
// above, using a true N-way alignment graph (Noll, Molari & Neher 2023)
// rather than pairwise dc-megablast chained outward from the core. Runs on
// the SAME filtered, extracted loci set everything above already built.
// All stages share ${params.flank}, the SAME single parameter EXTRACT_LOCI
// used to cut the windows in the first place -- never override flank on
// just one of these, or the window a locus was extracted at and the window
// these stages analyse drift out of sync with each other.
//
// An earlier version of this pipeline ran a SECOND, independent method here
// (pairwise dc-megablast, chained outward from the core and raising a
// similarity threshold over the resulting matrix) as a cross-check.
// pangraph's real alignment graph subsumes it -- it is not an approximation
// blind to inversions/rearrangements the way the pairwise method was -- so
// that second method (BUILD_FLANKER_BLAST/FLANKER_BLOCKS/FLANKER_GROUPS/
// FLANKER_ANNOTATED/CONTEXT_SUMMARY, scripts/build_flanker_blast.py,
// flanker_annotated.py, context_summary.py) was retired rather than kept
// running in parallel. The shared drawing/colouring primitives it left
// behind live on in scripts/seq_blocks.py, imported by the pangraph scripts
// below; scripts/groups.py (ex flanker_groups.py) is the generic
// similarity-threshold grouping script PANGRAPH_GROUPS uses.
// ---------------------------------------------------------------------------

process BUILD_PANGRAPH_GRAPH {
    publishDir "${params.outdir}/pangraph", mode: 'copy'
    label 'python'
    cpus params.blast_cpus
    // Gates the whole pangraph chain -- see run_pangraph's comment in
    // nextflow.config for why only this one process needs the `when:`.
    when:   params.run_pangraph
    input:  path loci_fa_all
    output: path 'graph.json', emit: graph
    script:
    """
    ${PY()} ${projectDir}/scripts/build_pangraph_graph.py \\
        --loci . --out graph.json --jobs ${task.cpus} \\
        --pangraph-bin '${params.pangraph_bin}'
    """
}

process PANGRAPH_GROUPS {
    publishDir "${params.outdir}/pangraph", mode: 'copy'
    label 'python'
    input:  path pairwise_tsv
    output: path 'pangraph_groups.tsv', emit: groups
    script:
    """
    ${PY()} ${projectDir}/scripts/groups.py \\
        --pairwise ${pairwise_tsv} --out pangraph_groups.tsv \\
        --min-similarity ${params.pangraph_min_similarity}
    """
}

process PANGRAPH_BLOCKS {
    publishDir "${params.outdir}/pangraph", mode: 'copy',
              pattern: 'pangraph_{blocks,pairwise,context_groups}.tsv'
    publishDir "${params.figdir}/pangraph", mode: 'copy',
              pattern: 'pangraph_blocks.{png,svg}'
    label 'python'
    // ALWAYS runs, regardless of run_viz: pangraph_pairwise.tsv is a plain-
    // stdlib table with no plotting dependency (matplotlib is imported
    // lazily inside seq_blocks.py's draw_figure(), only when drawing), and
    // PANGRAPH_GROUPS needs it on every profile, including ones where
    // matplotlib is not yet verified. --no-figure skips only the .png/.svg,
    // which is why they are declared optional.
    //
    // The figure-drawing BRANCH still needs matplotlib, though, and on a
    // containerised profile (gadi/firefly) that only exists inside
    // params.viz_container -- the container every OTHER matplotlib process
    // gets via `label 'viz'` (configs/gadi.config's withLabel: 'viz').
    // This process can't just take that label: it must also run with NO
    // container when run_viz=false, for the --no-figure/table-only branch,
    // on profiles where params.viz_container was never pulled. Hence a
    // directive straight on this process rather than a label: matches
    // `label 'viz'`'s container exactly when run_viz=true, and is a no-op
    // (empty string, same as no container) otherwise. Caught 2026-11-24 on
    // Gadi: ran as bare host python3, "No module named 'matplotlib'".
    container { params.run_viz ? params.viz_container : null }
    //
    // NO --groups here, deliberately: PANGRAPH_GROUPS consumes THIS
    // process's own pairwise.tsv output, so taking pangraph_groups.tsv as
    // an input here would be circular. --groups is swatch-only (see
    // seq_blocks.py's draw_figure() docstring) -- skippable with no loss of
    // the block data itself. PANGRAPH_ANNOTATED runs after PANGRAPH_GROUPS
    // and gets the swatch there instead.
    input:  path loci_fa_all
            path graph_json
            path context_tsv
    output: path 'pangraph_blocks.png', optional: true
            path 'pangraph_blocks.svg', optional: true
            path 'pangraph_blocks.tsv'
            path 'pangraph_pairwise.tsv',       emit: pairwise
            path 'pangraph_context_groups.tsv'
    script:
    def viz  = params.run_viz
    def pybin = viz ? PY_VIZ() : PY()
    def flag  = viz ? '' : '--no-figure'
    """
    ${pybin} ${projectDir}/scripts/pangraph_blocks.py \\
        --graph ${graph_json} --context ${context_tsv} \\
        --outdir . --out-tables . ${flag} --flank ${params.flank} \\
        --row-scale ${params.pangraph_row_scale} \\
        --bait-name '${params.bait_name}'
    """
}

process PANGRAPH_ANNOTATED {
    publishDir "${params.figdir}/pangraph", mode: 'copy',
              pattern: 'pangraph_annotated.{png,svg}'
    label 'viz'
    // Pure figure, no tables-only fallback -- so it is simply skipped (see
    // the workflow{} block) rather than run in a degraded form when
    // run_viz is off.
    when:   params.run_viz
    input:  path graph_json
            path blocks_all
            path context_tsv
            path groups_tsv
            path junctions_tsv
            path summary_tsv
    output: path 'pangraph_annotated.png'
            path 'pangraph_annotated.svg'
    script:
    """
    ${PY_VIZ()} ${projectDir}/scripts/pangraph_annotated.py \\
        --graph ${graph_json} --blocks . --context ${context_tsv} \\
        --groups ${groups_tsv} --junctions ${junctions_tsv} \\
        --summary ${summary_tsv} --outdir . --flank ${params.flank} \\
        --bait-name '${params.bait_name}'
    """
}

process PANGRAPH_CONTEXT_SUMMARY {
    publishDir "${params.figdir}/pangraph", mode: 'copy',
              pattern: 'pangraph_context_summary*.{png,svg}'
    publishDir "${params.outdir}/pangraph", mode: 'copy',
              pattern: 'pangraph_context_summary.xlsx'
    label 'viz'
    // Also needs openpyxl specifically (not just matplotlib+scipy) --
    // verified present alongside matplotlib in the local-profile anaconda
    // python; env/gadi_viz_setup.sh checks for it in the Gadi container too
    // but only WARNS if missing, since it is not needed by the other two
    // viz processes.
    when:   params.run_viz
    input:  path graph_json
            path groups_tsv
            path pairwise_tsv
            path context_tsv
            path summary_tsv
            path replicons_tsv
    output: path 'pangraph_context_summary.png'
            path 'pangraph_context_summary.svg'
            // _shared/_singletons are each only written when that bucket is
            // non-empty (e.g. no singletons at all once every context is
            // shared by >=2 loci), so both are optional.
            path 'pangraph_context_summary_shared.png', optional: true
            path 'pangraph_context_summary_shared.svg', optional: true
            path 'pangraph_context_summary_singletons.png', optional: true
            path 'pangraph_context_summary_singletons.svg', optional: true
            path 'pangraph_context_summary.xlsx'
    script:
    """
    ${PY_VIZ()} ${projectDir}/scripts/pangraph_context_summary.py \\
        --graph ${graph_json} --groups ${groups_tsv} \\
        --pairwise ${pairwise_tsv} --context ${context_tsv} \\
        --summary ${summary_tsv} --replicons ${replicons_tsv} \\
        --outdir . --out-xlsx pangraph_context_summary.xlsx \\
        --flank ${params.flank} --bait-name '${params.bait_name}'
    """
}

process PANGRAPH_CONTEXT_SUMMARY_ANNOTATED {
    // The one-row-per-context summary (above), but with colour_blocks.py's
    // gene/IS arrows drawn on the representative locus's row instead of a
    // plain sequence block -- so "what sits where" and "which loci share
    // this DNA" are readable from a single figure, at the same reduced
    // row count PANGRAPH_CONTEXT_SUMMARY uses.
    publishDir "${params.figdir}/pangraph", mode: 'copy',
              pattern: 'pangraph_context_summary_annotated*.{png,svg}'
    label 'viz'
    when:   params.run_viz
    input:  path graph_json
            path blocks_all
            path groups_tsv
            path pairwise_tsv
            path context_tsv
            path junctions_tsv
            path summary_tsv
    output: path 'pangraph_context_summary_annotated.png'
            path 'pangraph_context_summary_annotated.svg'
            // _shared/_singletons are each only written when that bucket is
            // non-empty -- see PANGRAPH_CONTEXT_SUMMARY's identical note.
            path 'pangraph_context_summary_annotated_shared.png', optional: true
            path 'pangraph_context_summary_annotated_shared.svg', optional: true
            path 'pangraph_context_summary_annotated_singletons.png', optional: true
            path 'pangraph_context_summary_annotated_singletons.svg', optional: true
    script:
    """
    ${PY_VIZ()} ${projectDir}/scripts/pangraph_context_summary_annotated.py \\
        --graph ${graph_json} --blocks . --groups ${groups_tsv} \\
        --pairwise ${pairwise_tsv} --context ${context_tsv} \\
        --junctions ${junctions_tsv} --summary ${summary_tsv} \\
        --outdir . --flank ${params.flank} --bait-name '${params.bait_name}'
    """
}

process CLASSIFY_CONTEXT {
    publishDir params.outdir, mode: 'copy'
    label 'python'
    input:  path loci_tsv
            path is_tsv
            path cargo_tsv
    output: path 'context.tsv', emit: ctx
    script:
    """
    ${PY()} ${projectDir}/scripts/classify_context.py \\
        --loci ${loci_tsv} --is-dir . --cargo-dir . --out context.tsv \
        --ends '${params.vehicle_ends}'
    """
}

process STRUCTURAL_GROUPS {
    publishDir params.outdir, mode: 'copy'
    label 'python'
    // Unconditional, not gated on run_viz -- a standalone analytical
    // deliverable in its own right (OUTPUTS.md's own section), not merely a
    // COLOUR_BLOCKS input. Cheap stdlib union-find, no matplotlib needed.
    input:  path blocks_all
    output: path 'structural_groups.tsv', emit: groups
            path 'structural_pairs.tsv',  emit: pairs
    script:
    """
    ${PY()} ${projectDir}/scripts/structural_groups.py \\
        --blocks . --out structural_groups.tsv --out-pairs structural_pairs.tsv \\
        --ends '${params.vehicle_ends}'
    """
}

process RELBE_JUNCTIONS {
    publishDir params.outdir, mode: 'copy'
    label 'python'
    // Same reasoning as STRUCTURAL_GROUPS: unconditional, documented as its
    // own output (OUTPUTS.md), not merely a COLOUR_BLOCKS input.
    input:  path is_all
            path loci_fa_all
    output: path 'junctions.tsv',         emit: junctions
            path 'junctions_profile.tsv', emit: profile
    script:
    """
    ${PY()} ${projectDir}/scripts/relbe_junctions.py \\
        --is . --loci . --out junctions.tsv --out-profile junctions_profile.tsv
    """
}

process COLOUR_BLOCKS {
    // is_matrix.tsv is the png's own backing data, not a results/ table --
    // both halves (colour_blocks.*, is_matrix.*) are figures/ outputs, per
    // README.md/OUTPUTS.md.
    publishDir "${params.figdir}/colour_blocks", mode: 'copy',
              pattern: 'colour_blocks*.{png,svg}'
    publishDir "${params.figdir}/colour_blocks", mode: 'copy',
              pattern: 'is_matrix.{png,svg,tsv}'
    label 'viz'
    // Gene-identity figure, the complement to PANGRAPH_BLOCKS/ANNOTATED's
    // sequence-identity ones (named IS/cargo blocks, vehicle_class/core_class
    // badges, replicon type) -- see PIPELINE.md/REPORT.md for why both are
    // kept. Was a hand-run-only script until now: easy to miss entirely if
    // you only ever look at what main.nf produces automatically, so wiring
    // it in means every run gets it without needing to already know it
    // exists. Same run_viz gate as the pangraph figures (matplotlib+scipy).
    // --groups/--junctions are wired here too (previously only available by
    // hand-running colour_blocks.py yourself against those two tables), so
    // the Jaccard-grouping swatch and shared-TSD markers appear in the
    // automatic figure as well, not just a manually-invoked one.
    when:   params.run_viz
    input:  path blocks_all
            path context_tsv
            path metadata_tsv
            path groups_tsv
            path junctions_tsv
            path summary_tsv
    output: path 'colour_blocks*.png'
            path 'colour_blocks*.svg'
            path 'is_matrix.png'
            path 'is_matrix.tsv'
    script:
    """
    ${PY_VIZ()} ${projectDir}/scripts/colour_blocks.py \\
        --blocks . --context ${context_tsv} --metadata ${metadata_tsv} \\
        --outdir . --flank ${params.flank} --vehicle-ends '${params.vehicle_ends}' \\
        --style '${params.colour_blocks_style}' \\
        --groups ${groups_tsv} --junctions ${junctions_tsv} \\
        --summary ${summary_tsv} --bait-name '${params.bait_name}'
    """
}

process COLLATE {
    publishDir params.outdir, mode: 'copy'
    label 'python'
    input:  path is_tsv
            path pf_tsv
            path loci_tsv
            path junctions_tsv
    output: path 'mge_hits.tsv'
            path 'replicons.tsv'
            path 'summary.tsv'
    script:
    """
    ${PY()} ${projectDir}/scripts/collate.py \\
        --is-dir . --pf-dir . --loci ${loci_tsv} --junctions ${junctions_tsv} \\
        --out-mge mge_hits.tsv --out-rep replicons.tsv --out-summary summary.tsv \
        --aliases ${projectDir}/assets/replicon_aliases.tsv
    """
}

process COMPOSITE_TRANSPOSONS {
    publishDir params.outdir, mode: 'copy'
    label 'python'
    // Stage 3's "two ISs, same family, same orientation, <30 kb apart,
    // enclosing the core" rule, generalized beyond the two names already
    // hardcoded in --vehicle_ends -- same unconditional, standalone
    // treatment as STRUCTURAL_GROUPS/RELBE_JUNCTIONS (OUTPUTS.md's own
    // section, not merely an input to something else). Reads mge_hits.tsv,
    // so it runs after COLLATE.
    input:  path mge_tsv
    output: path 'composite_transposons.tsv'
    script:
    """
    ${PY()} ${projectDir}/scripts/composite_transposons.py \\
        --mge ${mge_tsv} --out composite_transposons.tsv
    """
}

process RUN_REPORT {
    publishDir params.outdir, mode: 'copy'
    label 'python'
    // Reads only the PUBLISHED tables, so the report is reproducible from
    // results/ alone and never needs the pipeline re-run to regenerate.
    input:  val ready
    output: path 'run_report.txt'
            path 'run_report.tsv'
    script:
    """
    ${PY()} ${projectDir}/scripts/run_report.py \\
        --results ${params.outdir} \\
        --out run_report.txt --tsv run_report.tsv
    """
}

workflow {
    // `--help`/`-help` prints this and exits before any process runs. Must
    // live HERE, as the first statement inside workflow{} -- a top-level
    // `exit` outside this block only logs and does NOT stop the script from
    // proceeding to actually launch the workflow (learned the hard way: an
    // earlier version of this check sat above process BUILD_DB and silently
    // ran the entire pipeline anyway). Kept hand-written (not generated from
    // nextflow.config) because it groups params by what a user is actually
    // deciding, not by declaration order; `./tools/nf config` is the
    // always-in-sync companion for the full dump with CURRENT values, see
    // the pointer at the bottom of this text.
    if (params.help) {
        log.info """
        TAflank -- bait-anchored discovery of mobile genetic elements in gene
        flanking regions. Nothing hardcodes relBE: point --bait at any gene.

        Usage:
          ./tools/nf run main.nf -profile local [options]
          ./tools/nf run main.nf -profile gadi --blastdb /path/to/db --genome_dir '' [options]

        Core
          --bait FILE                 bait sequence [anchors/relBE_seed.fa]
          --subregions STR            named bait parts, e.g. relB:1-240,relE:240-527 ('' to disable)

        Search space (pick ONE way to search)
          --genome_dir DIR            build a local db from these FASTAs [data/public_16/fasta]
          --blastdb PATH              pre-built db, no file extension -- skips BUILD_DB entirely
          --hit_table FILE            import an NCBI web-BLAST hit table instead of searching
          --meta_source STR           ncbi | cache | blast -- 'blast' makes NO network call [ncbi]
          --taxonomy BOOL             also fetch staxids/sscinames, needs taxdb [false]

        Tier A -- sequence filters (two INDEPENDENT reasons to drop a hit)
          --paralogue_max_pident N    below this = PARALOGUE, different gene entirely [90]
          --full_qcov N               below this (but FULL identity) = INCOMPLETE [95]
          --blast_task STR            blastn | megablast -- NOT megablast by default,
                                       it misses 85-92% diverged copies [blastn]

        Tier B -- record filters ('all' disables a filter -- '' means something else, see below)
          --replicon_type STR         plasmid | chromosome | all [plasmid]
          --organism STR              comma-separated, case-insensitive substrings
                                       matched against the organism field, e.g.
                                       'Escherichia coli,Klebsiella pneumoniae';
                                       all | '' keeps every organism [all]
          --tier_a STR                FULL | all [FULL]
          --min_flank N               0 keeps short-flank loci and records them [0]
          --flank N                   window half-width, bp -- shared by extraction AND
                                       every downstream analysis stage, never override
                                       just one of them [20000]

        pangraph -- sequence-homology alignment graph (Noll, Molari & Neher 2023)
          --run_pangraph BOOL          [true]
          --pangraph_min_similarity N  grouping threshold on shared_frac [0.85]
          --pangraph_row_scale N       row height / label scale, pangraph_blocks.png [0.5]

        Annotation (complementary layers, not alternatives to each other)
          --run_bakta BOOL             needs amrfinderplus -- no macOS build, cluster only [false]
          --run_viz BOOL               matplotlib/scipy figures, incl. colour_blocks.py
                                        and the four pangraph figures [true]
          --colour_blocks_style STR    simple | tracks -- colour_blocks.py's own --style;
                                        --groups/--junctions are wired in automatically
                                        either way (STRUCTURAL_GROUPS/RELBE_JUNCTIONS) [simple]
          --vehicle_ends STR           comma-separated IS names bracketing the core --
                                        LINEAGE-SPECIFIC, change for a non-relBE bait
                                        [ISEsa1,ISEsa2]
          --bait_name STR              cosmetic only -- the pangraph/colour_blocks
                                        figures' title/axis-label/anchor text; change
                                        this too for a non-relBE bait or the figures
                                        will still say "relB"/"relBE" [relB+relE]
          --cargo_fa FILE              curated cargo-gene reference [assets/cargo_genes.fa]

        Output
          --outdir DIR                 [results]
          --figdir DIR                 [figures]
          --loci_dir DIR               [loci/plasmids]

        Profiles: -profile local | firefly | gadi | gadi_single

        This lists what you'd actually change. For the FULL parameter dump with
        CURRENT values (every param, no descriptions):
          ./tools/nf config main.nf -profile <name>
        For why each one exists: nextflow.config's own comments, or
        PIPELINE_DESCRIPTION.md §9. For a copy-paste walkthrough: RUNBOOK.md.
        """.stripIndent()
        exit 0
    }

    bait = Channel.fromPath(params.bait, checkIfExists: true)

    // Either build a db from local FASTAs, or point at a pre-formatted one
    // (update_blastdb.pl nt_prok ...). A pre-formatted db is referenced by
    // absolute path and never staged -- nt_prok is far too large to copy per
    // task, and it already contains every sequence we need.
    if (params.hit_table) {
        // Entry point for an NCBI web BLAST result: no database is searched,
        // so BUILD_DB and BAIT_SEARCH are both skipped.
        hits = IMPORT_BLAST(Channel.fromPath(params.hit_table, checkIfExists: true),
                            bait)
    } else if (params.blastdb) {
        db_ch = Channel.value(tuple(params.blastdb, []))
        hits  = BAIT_SEARCH(bait, db_ch)
    } else {
        gdir  = Channel.fromPath(params.genome_dir, checkIfExists: true, type: 'dir')
        db_ch = BUILD_DB(gdir).db.map { f -> tuple(params.db_name, f) }
        hits  = BAIT_SEARCH(bait, db_ch)
    }
    meta    = FETCH_METADATA(hits.hits)
    sel     = SELECT_LOCI(hits.hits, meta.meta)
    loci    = EXTRACT_LOCI(sel.sel)

    loci_fa = loci.loci.flatten()
    is_ch   = IS_SEARCH(loci_fa)

    // Tier C input. Deliberately NOT an annotation pass: ISfinder covers the
    // IS layer and a small curated set covers the cargo families the biology
    // turns on, so classification is cheap. Bakta is for the figure's complete
    // gene track and runs later, on far fewer loci.
    cargo_ch = CARGO_SEARCH(loci_fa)

    // Bakta and ISfinder are COMPLEMENTARY, not alternatives, and independent
    // of each other -- so they run in parallel and are merged afterwards, with
    // the ISfinder element name overriding annotation's generic family label.
    bakta_ch = params.run_bakta ? BAKTA(loci_fa).gff
                                : Channel.empty()

    // IS_SEARCH/CARGO_SEARCH/BAKTA each run independently per locus and can
    // fail or be killed for one locus without touching the others -- Gadi
    // killed 8 IS_SEARCH tasks outright in one 2,079-locus run (2026-12-10).
    // Chaining .join()/.join(remainder:true) to merge them used to crash the
    // whole run over that single killed task: the first two joins (no
    // remainder) silently dropped the locus the moment IS_SEARCH failed, but
    // BAKTA -- never gated on IS_SEARCH/CARGO_SEARCH -- still emitted for it,
    // so the final join saw a tail-of-chain match with no history behind it
    // and padded a tuple of the wrong arity, which crashed the destructuring
    // map below with `Invalid method invocation 'call' ... on _closure91`.
    // Tag-and-group instead of chained joins: every arm here is a plain
    // (lid, [tag, value]) pair, so there is no arity to get wrong, and the
    // locus (via loci_fa, always present) is never dropped -- per CLAUDE.md,
    // it is carried through showing whichever of IS/cargo/Bakta it actually
    // has, with an empty placeholder standing in for the rest.
    no_gff   = file("${projectDir}/assets/NO_GFF")
    no_is    = file("${projectDir}/assets/NO_IS")
    no_cargo = file("${projectDir}/assets/NO_CARGO")

    tagged = loci_fa.map        { f -> tuple(f.baseName, tuple('fa', f)) }
        .mix(is_ch.hits.map     { f -> tuple(f.baseName.replace('.is',''),    tuple('is',    f)) })
        .mix(cargo_ch.hits.map  { f -> tuple(f.baseName.replace('.cargo',''), tuple('cargo', f)) })
        .mix(bakta_ch.map       { lid, gff -> tuple(lid, tuple('gff', gff)) })

    keyed = tagged.groupTuple(by: 0).map { lid, parts ->
        def byTag = parts.collectEntries { p -> [(p[0]): p[1]] }
        tuple(lid, byTag['fa'], byTag['is'] ?: no_is, byTag['cargo'] ?: no_cargo,
                                                       byTag['gff'] ?: no_gff)
    }
    blocks_ch = GENE_BLOCKS(keyed)

    // PlasmidFinder runs on the WHOLE PARENT REPLICON, not the window.
    rep_ch  = loci.table
                  .splitCsv(header: true, sep: '\t')
                  .map { r -> r.accession }
                  .unique()
    pf_ch   = PLASMIDFINDER(rep_ch)

    CLASSIFY_CONTEXT(loci.table, is_ch.hits.collect(), cargo_ch.hits.collect())

    groups    = STRUCTURAL_GROUPS(blocks_ch.blocks.collect())
    junctions = RELBE_JUNCTIONS(is_ch.hits.collect(), loci_fa.collect())

    // Moved ahead of COLOUR_BLOCKS/PANGRAPH_ANNOTATED: both now take
    // collated[2] (summary.tsv, which carries plasmidfinder_replicons --
    // the Inc-type badge) as an input, so COLLATE has to run first.
    collated = COLLATE(is_ch.hits.collect(), pf_ch.hits.collect(), loci.table,
                       junctions.junctions)

    COMPOSITE_TRANSPOSONS(collated[0])

    COLOUR_BLOCKS(blocks_ch.blocks.collect(), CLASSIFY_CONTEXT.out.ctx, meta.meta,
                  groups.groups, junctions.junctions, collated[2])

    // pangraph: sequence-homology blocks (Stage 5's "careful pass"), using
    // the SAME filtered, extracted loci set everything above already built
    // -- not a separate run. PANGRAPH_GROUPS consumes PANGRAPH_BLOCKS' own
    // pairwise.tsv output, so it necessarily runs after it; PANGRAPH_BLOCKS
    // itself does not take pangraph_groups.tsv as an input (see its own
    // comment) to avoid a cycle. CLASSIFY_CONTEXT.out.ctx is referenced
    // here the same way RUN_REPORT already does below -- CLASSIFY_CONTEXT
    // was called above without capturing its process object into a var.
    pangraph       = BUILD_PANGRAPH_GRAPH(loci_fa.collect())
    pangraph_blocks = PANGRAPH_BLOCKS(loci_fa.collect(), pangraph.graph,
                                      CLASSIFY_CONTEXT.out.ctx)
    pangraph_groups = PANGRAPH_GROUPS(pangraph_blocks.pairwise)
    PANGRAPH_ANNOTATED(pangraph.graph, blocks_ch.blocks.collect(),
                       CLASSIFY_CONTEXT.out.ctx, pangraph_groups.groups,
                       junctions.junctions, collated[2])
    PANGRAPH_CONTEXT_SUMMARY(pangraph.graph, pangraph_groups.groups,
                            pangraph_blocks.pairwise, CLASSIFY_CONTEXT.out.ctx,
                            collated[2], collated[1])
    PANGRAPH_CONTEXT_SUMMARY_ANNOTATED(pangraph.graph, blocks_ch.blocks.collect(),
                              pangraph_groups.groups, pangraph_blocks.pairwise,
                              CLASSIFY_CONTEXT.out.ctx, junctions.junctions,
                              collated[2])

    // Last: one readable account of what went in, what each filter removed,
    // and what came out at every layer. Gated on everything else finishing.
    RUN_REPORT(collated[0].mix(blocks_ch, CLASSIFY_CONTEXT.out.ctx,
                               pangraph_blocks.pairwise, pangraph_groups.groups,
                               groups.groups, junctions.junctions)
              .collect())
}
