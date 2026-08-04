// main.nf

// =========================================================
// 2. DEFINE PROCESSES (CUSTOM PATH)
// =========================================================
process FEATURECOUNTS {
    publishDir "${params.outdir}/counts", mode: 'copy'

    input:
    path bam_dir
    path gtf
    val threads

    output:
    path "count_matrix.csv", emit: counts
    path "gene_lengths.csv", emit: lengths

    script:
    """
    Rscript ${projectDir}/scripts/featureCounts.R \\
        --bam_dir ${bam_dir} \\
        --gtf ${gtf} \\
        --threads ${threads} \\
        --outdir .
    """
}

process CALCULATE_TPM {
    publishDir "${params.outdir}/tpm", mode: 'copy'

    input:
    path counts
    path lengths

    output:
    path "tpm_matrix.csv", emit: tpm

    script:
    """
    Rscript ${projectDir}/scripts/calculate_tpm.R \\
        --counts ${counts} \\
        --lengths ${lengths} \\
        --outdir .
    """
}

// =========================================================
// 3. DEFINE PROCESSES (SHARED DOWNSTREAM)
// =========================================================
process FILTER_GENES {
    publishDir "${params.outdir}/filtered", mode: 'copy'

    input:
    val pipeline_mode
    path counts
    path tpm
    val controls

    output:
    path "counts_filtered.csv", emit: counts_filtered
    path "tpm_filtered.csv", emit: tpm_filtered
    path "metadata.csv", emit: metadata

    script:
    """
    Rscript ${projectDir}/scripts/filter_genes.R \\
        --pipeline ${pipeline_mode} \\
        --counts ${counts} \\
        --tpm ${tpm} \\
        --controls ${controls} \\
        --outdir .
    """
}

process ANNOTATE {
    publishDir "${params.outdir}/annotated", mode: 'copy'

    input:
    path counts
    path gtf

    output:
    path "count_annotated.csv", emit: annotated_counts

    script:
    """
    Rscript ${projectDir}/scripts/annotation.R \\
        --counts ${counts} \\
        --gtf ${gtf} \\
        --outdir .
    """
}

process DIFF_EXP {
    publishDir "${params.outdir}/dge", mode: 'copy'

    input:
    path counts
    path metadata

    output:
    path "DE_all_results.csv", emit: dge_results

    script:
    """
    Rscript ${projectDir}/scripts/diff_exp.R \\
        --counts ${counts} \\
        --metadata ${metadata} \\
        --outdir .
    """
}

process ENRICHMENT_PLOTS {
    publishDir "${params.outdir}/enrichment", mode: 'copy'
    
    input:
    path dge_results

    output:
    path "GO_BP_results.csv", emit: go_bp
    path "GO_CC_results.csv", emit: go_cc
    path "GO_MF_results.csv", emit: go_mf
    path "KEGG_results.csv", emit: kegg_results
    path "GO_BP_dotplot.png", emit: go_bp_plot
    path "GO_CC_dotplot.png", emit: go_cc_plot
    path "GO_MF_dotplot.png", emit: go_mf_plot
    path "KEGG_dotplot.png", emit: kegg_plot
    path "*.pdf", optional: true

    script:
    """
    Rscript ${projectDir}/scripts/enrichment_go.R --dge ${dge_results} --ont BP --outdir .
    Rscript ${projectDir}/scripts/enrichment_go.R --dge ${dge_results} --ont CC --outdir .
    Rscript ${projectDir}/scripts/enrichment_go.R --dge ${dge_results} --ont MF --outdir .
    Rscript ${projectDir}/scripts/enrichment_kegg.R --dge ${dge_results} --outdir .
    """
}

process VISUALIZATION {
    publishDir "${params.outdir}/plots", mode: 'copy'

    input:
    path tpm
    path metadata
    path dge_results

    output:
    path "pca_plot.png", emit: pca
    path "volcano_plot.png", emit: volcano
    path "deg_expression_heatmap.png", emit: heatmap
    path "MA_plot.png", emit: ma
    path "sample_correlation_heatmap.png", emit: correlation
    path "*.pdf", optional: true

    script:
    """
    Rscript ${projectDir}/scripts/plot_PCA.R --tpm ${tpm} --metadata ${metadata} --outdir .
    Rscript ${projectDir}/scripts/plot_heatmap.R --tpm ${tpm} --metadata ${metadata} --outdir .
    Rscript ${projectDir}/scripts/plot_gene_heatmap.R --dge ${dge_results} --tpm ${tpm} --metadata ${metadata} --outdir .
    Rscript ${projectDir}/scripts/plot_volcano_ma.R --dge ${dge_results} --outdir .
    """
}

process COMPILE_REPORT {
    publishDir "${params.outdir}/report", mode: 'copy'

    input:
    val pipeline_mode
    path metadata
    path counts
    path dge
    path go
    path kegg
    path pca
    path correlation
    path volcano
    path ma
    path heatmap
    path go_bp_plot
    path go_cc_plot
    path go_mf_plot
    path kegg_plot

    output:
    path "RNAseq_Analysis_Report.docx"

    script:
    """
    # tricking cache to update report
    python ${projectDir}/scripts/generate_report.py \\
        --pipeline ${pipeline_mode} \\
        --metadata ${metadata} \\
        --counts ${counts} \\
        --dge ${dge} \\
        --go ${go} \\
        --kegg ${kegg} \\
        --pca ${pca} \\
        --correlation ${correlation} \\
        --volcano ${volcano} \\
        --ma ${ma} \\
        --heatmap ${heatmap} \\
        --go_bp_plot ${go_bp_plot} \\
        --go_cc_plot ${go_cc_plot} \\
        --go_mf_plot ${go_mf_plot} \\
        --kegg_plot ${kegg_plot} \\
        --outdir .
    """
}

// =========================================================
// 4. WORKFLOW DEFINITION (THE FORK LOGIC)
// =========================================================
workflow {
    
    // Define the GTF channel once for all processes to use
    gtf_ch = Channel.fromPath(params.gtf)

    // THE FORK: Run different steps based on the pipeline parameter
    if (params.pipeline == 'custom') {
        
        bam_dir_ch = Channel.fromPath(params.bam_dir, type: 'dir')
        
        // Run upstream custom steps
        fc_out  = FEATURECOUNTS(bam_dir_ch, gtf_ch, params.threads)
        tpm_out = CALCULATE_TPM(fc_out.counts, fc_out.lengths)
        
        // Pass to filtering step
        filter_out = FILTER_GENES(params.pipeline, fc_out.counts, tpm_out.tpm, params.controls)

    } else if (params.pipeline == 'nextflow') {
        
        // Load nf-core data directly
        nf_counts_ch = Channel.fromPath(params.nf_counts)
        nf_tpm_ch    = Channel.fromPath(params.nf_tpm)
        
        // Skip upstream and pass straight to filtering step
        filter_out = FILTER_GENES(params.pipeline, nf_counts_ch, nf_tpm_ch, params.controls)

    } else {
        error "Invalid parameter: pipeline must be 'custom' or 'nextflow'."
    }

   // THE MERGE: All downstream steps process exactly the same way
    annot_out = ANNOTATE(filter_out.counts_filtered, gtf_ch)
    
    dge_out = DIFF_EXP(annot_out.annotated_counts, filter_out.metadata)
    
    enrich_out = ENRICHMENT_PLOTS(dge_out.dge_results)
    
    viz_out = VISUALIZATION(filter_out.tpm_filtered, filter_out.metadata, dge_out.dge_results)
    
    // GENERATE FINAL REPORT
    COMPILE_REPORT(
        params.pipeline,
        filter_out.metadata,
        annot_out.annotated_counts,
        dge_out.dge_results,
        enrich_out.go_bp,
        enrich_out.kegg_results,
        viz_out.pca,
        viz_out.correlation,
        viz_out.volcano,
        viz_out.ma,
        viz_out.heatmap,
        enrich_out.go_bp_plot,
        enrich_out.go_cc_plot,
        enrich_out.go_mf_plot,
        enrich_out.kegg_plot
    )
}
