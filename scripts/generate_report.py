#!/usr/bin/env python3
import argparse
import pandas as pd
from docx import Document
from docx.shared import Inches


def parse_args():
    parser = argparse.ArgumentParser(description="Generate RNA-seq Word Report")
    parser.add_argument("--pipeline", type=str, default="Unknown", help="Pipeline source (nextflow/custom)")
    parser.add_argument("--metadata", type=str, required=True, help="Path to metadata.csv")
    parser.add_argument("--counts", type=str, required=True, help="Path to count_annotated.csv")
    parser.add_argument("--dge", type=str, required=True, help="Path to DE_all_results.csv")
    parser.add_argument("--go", type=str, required=True, help="Path to GO_BP_results.csv")
    parser.add_argument("--kegg", type=str, required=True, help="Path to KEGG_results.csv")
    parser.add_argument("--pca", type=str, required=True, help="Path to PCA plot PNG")
    parser.add_argument("--correlation", type=str, required=True, help="Path to Sample Correlation plot PNG")
    parser.add_argument("--volcano", type=str, required=True, help="Path to Volcano plot PNG")
    parser.add_argument("--ma", type=str, required=True, help="Path to MA plot PNG")
    parser.add_argument("--heatmap", type=str, required=True, help="Path to Heatmap PNG")
    parser.add_argument("--go_bp_plot", type=str, required=True, help="Path to GO BP plot PNG")
    parser.add_argument("--go_cc_plot", type=str, required=True, help="Path to GO CC plot PNG")
    parser.add_argument("--go_mf_plot", type=str, required=True, help="Path to GO MF plot PNG")
    parser.add_argument("--kegg_plot", type=str, required=True, help="Path to KEGG plot PNG")
    parser.add_argument("--outdir", type=str, default=".", help="Output directory")
    return parser.parse_args()


def add_dataframe_to_doc(doc, df, title, num_rows=5):
    """Helper function to insert a pandas DataFrame as a Word table."""
    doc.add_paragraph(title)
    df_subset = df.head(num_rows).fillna("")
    table = doc.add_table(rows=(df_subset.shape[0] + 1), cols=df_subset.shape[1])
    table.style = 'Table Grid'
    for j, col_name in enumerate(df_subset.columns):
        table.cell(0, j).text = str(col_name)
    for i in range(df_subset.shape[0]):
        for j in range(df_subset.shape[1]):
            table.cell(i + 1, j).text = str(df_subset.iat[i, j])


def main():
    args = parse_args()
    doc = Document()

    # Counters to automatically number your plots and tables
    fig_num = 1
    table_num = 1

    # ---------------------------------------------------------
    # 1. TITLE & SOFTWARE VERSIONS
    # ---------------------------------------------------------
    doc.add_heading('Bulk RNA-seq Analysis Report', 0)

    doc.add_heading('1. Pipeline Overview & Tool Versions', level=2)
    doc.add_paragraph(
        f"This report outlines the differential gene expression and pathway enrichment analysis. "
        f"The upstream quantification was processed via the '{args.pipeline}' pipeline structure. "
        f"Downstream analysis was conducted using Nextflow (v25.10.4), R (v4.3.3), edgeR (v4.0.16), and clusterProfiler (v4.10.0)."
    )

    # ---------------------------------------------------------
    # 2. METADATA & EXPERIMENTAL DESIGN
    # ---------------------------------------------------------
    doc.add_heading('2. Experimental Metadata', level=2)
    doc.add_paragraph("The following table summarizes the samples and their assigned conditions for this analysis:")
    meta_df = pd.read_csv(args.metadata)
    add_dataframe_to_doc(doc, meta_df, f"Table {table_num}. Sample Metadata Overview", num_rows=len(meta_df))
    table_num += 1

    # Insert Sample Correlation Plot
    doc.add_paragraph("")
    doc.add_picture(args.correlation, width=Inches(6.0))
    doc.add_paragraph(
        f"Figure {fig_num}. Sample-to-Sample Correlation heatmap indicating global transcriptomic similarities across conditions.")
    fig_num += 1

    # Insert PCA Plot
    doc.add_paragraph("")
    doc.add_picture(args.pca, width=Inches(6.0))
    doc.add_paragraph(
        f"Figure {fig_num}. Principal Component Analysis (PCA) to assess sample clustering and biological variance.")
    fig_num += 1

    # ---------------------------------------------------------
    # 3. COUNT MATRIX & FILTERING
    # ---------------------------------------------------------
    doc.add_heading('3. Data Processing & Gene Annotation', level=2)
    counts_df = pd.read_csv(args.counts)
    total_genes = len(counts_df)

    doc.add_paragraph(
        f"Raw counts and TPM (Transcripts Per Million) matrices were generated. "
        f"Genes were filtered to remove lowly expressed features prior to differential expression testing. "
        f"Specifically, a gene was retained only if its TPM value was greater than or equal to 1 in at least 50% of the samples belonging to any single experimental group. "
        f"After applying this filter and merging with the GRCh38.110 GTF reference, a total of {total_genes:,} genes remained for downstream analysis."
    )
    add_dataframe_to_doc(doc, counts_df, f"Table {table_num}. Preview: Annotated Count Matrix (Top 5 Rows)")
    table_num += 1

    # ---------------------------------------------------------
    # 4. DIFFERENTIAL EXPRESSION
    # ---------------------------------------------------------
    doc.add_heading('4. Differential Expression Analysis', level=2)
    dge_df = pd.read_csv(args.dge)

    sig_up = len(dge_df[(dge_df['FDR'] < 0.05) & (dge_df['logFC'] >= 1)])
    sig_down = len(dge_df[(dge_df['FDR'] < 0.05) & (dge_df['logFC'] <= -1)])

    doc.add_paragraph(
        f"Differential expression was calculated using the exactTest method in edgeR. "
        f"Significance thresholds were defined as a False Discovery Rate (FDR) < 0.05 and an absolute log2 Fold Change >= 1. "
        f"Applying these parameters yielded {sig_up:,} significantly up-regulated genes and {sig_down:,} significantly down-regulated genes."
    )

    top_10_df = dge_df.sort_values(by='FDR').head(10)[
        ['Geneid_clean', 'GeneName', 'logFC', 'logCPM', 'PValue', 'FDR', 'significance']]
    add_dataframe_to_doc(doc, top_10_df, f"Table {table_num}. Top 10 Most Significant Differentially Expressed Genes",
                         num_rows=10)
    table_num += 1

    # Insert Volcano Plot
    doc.add_paragraph("")
    doc.add_picture(args.volcano, width=Inches(6.0))
    doc.add_paragraph(
        f"Figure {fig_num}. Volcano Plot highlighting the distribution of significant targets (FDR < 0.05, |logFC| >= 1).")
    fig_num += 1

    # Insert MA Plot
    doc.add_paragraph("")
    doc.add_picture(args.ma, width=Inches(6.0))
    doc.add_paragraph(
        f"Figure {fig_num}. MA Plot displaying the log2 fold change against average logCPM. Significant genes are highlighted.")
    fig_num += 1

    # Insert Heatmap
    doc.add_paragraph("")
    doc.add_picture(args.heatmap, width=Inches(6.0))
    doc.add_paragraph(
        f"Figure {fig_num}. Row Z-score Heatmap showing the expression profile of the significantly differentially expressed genes across samples.")
    fig_num += 1

    # ---------------------------------------------------------
    # 5. PATHWAY ENRICHMENT ANALYSIS
    # ---------------------------------------------------------
    doc.add_heading('5. Pathway Enrichment Analysis', level=2)
    go_df = pd.read_csv(args.go, on_bad_lines='skip')
    kegg_df = pd.read_csv(args.kegg, on_bad_lines='skip')

    doc.add_paragraph(
        f"Functional enrichment was performed using clusterProfiler. Only significantly differentially expressed genes were submitted. "
        f"The analysis identified {len(go_df):,} enriched Gene Ontology (Biological Process) terms and {len(kegg_df):,} enriched KEGG pathways."
    )

    add_dataframe_to_doc(doc, go_df[['ID', 'Description', 'p.adjust', 'Count']],
                         f"Table {table_num}. Top 5 Enriched GO Terms", num_rows=5)

    # Insert GO BP Plot
    doc.add_paragraph("")
    doc.add_picture(args.go_bp_plot, width=Inches(6.0))
    doc.add_paragraph(f"Figure {fig_num}. Dotplot of enriched Gene Ontology (GO) Biological Process terms.")
    fig_num += 1

    # Insert GO CC Plot
    doc.add_paragraph("")
    doc.add_picture(args.go_cc_plot, width=Inches(6.0))
    doc.add_paragraph(f"Figure {fig_num}. Dotplot of enriched Gene Ontology (GO) Cellular Component terms.")
    fig_num += 1

    # Insert GO MF Plot
    doc.add_paragraph("")
    doc.add_picture(args.go_mf_plot, width=Inches(6.0))
    doc.add_paragraph(f"Figure {fig_num}. Dotplot of enriched Gene Ontology (GO) Molecular Function terms.")
    fig_num += 1

    # Insert KEGG Plot
    doc.add_paragraph("")
    doc.add_picture(args.kegg_plot, width=Inches(6.0))
    doc.add_paragraph(f"Figure {fig_num}. Dotplot of enriched KEGG pathways.")

    # Save the Document
    output_file = f"{args.outdir}/RNAseq_Analysis_Report.docx"
    doc.save(output_file)
    print(f"Report successfully generated: {output_file}")


if __name__ == "__main__":
    main()