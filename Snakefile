"""
ATAC-Seq Differential Accessibility (DA) Analysis Pipeline
Snakemake workflow - mirrors RNA-Seq_DE_GO_analysis structure

Input:  featureCounts.txt (from nf-core/atacseq consensus peaks)
Output: DA results, peak annotation, GO/KEGG enrichment, motif analysis

Usage:
    snakemake --configfile configs/config_MyProject.yml --cores 8
    snakemake --configfile configs/config_MyProject.yml --cores 8 --dryrun
"""

import os
from pathlib import Path

configfile: "configs/template/config.yml"

# ──────────────────────────────────────────────
# Derived parameters
# ──────────────────────────────────────────────
PAIRS       = [f"{c[0]}_vs_{c[1]}" for c in config["da_analysis"]["pairwise_comparisons"]]
GENE_LISTS  = config["enrichment"]["gene_lists"]          # ["total", "up", "down"]
GO_ONTOS    = config["enrichment"]["go_ontologies"]       # ["BP", "CC", "MF"]
OUT         = config["output_dir"]
RUN_MOTIF      = config.get("motif",        {}).get("run_motif",      False)
RUN_AME        = config.get("motif_ame",    {}).get("run_ame",        False)
RUN_CHROMVAR   = config.get("chromvar",     {}).get("run_chromvar",   False)
RUN_SEQVIEWER  = config.get("seqviewer",    {}).get("run_export",     True)
RUN_OVERLAP    = config.get("peak_overlap", {}).get("run_overlap",    False)
RUN_TIMECOURSE = config.get("timecourse",   {}).get("run_timecourse", False)
RUN_BIGWIG     = config.get("bigwig",       {}).get("collect",        False)
RUN_UPLOAD     = config.get("upload",       {}).get("run_upload",     False)
RUN_IGV_BUNDLE = config.get("igv_bundle",   {}).get("run_bundle",     False)

# TOBIAS footprinting
TOBIAS_CFG        = config.get("tobias", {})
RUN_TOBIAS        = TOBIAS_CFG.get("run_tobias",    False)
TOBIAS_BAM_DIR    = TOBIAS_CFG.get("bam_dir",       "")
TOBIAS_BAM_SUFFIX = TOBIAS_CFG.get("bam_suffix",    ".bam")
TOBIAS_GENOME_FA  = TOBIAS_CFG.get("genome_fasta",  "")
TOBIAS_MOTIF_FILE = TOBIAS_CFG.get("motif_file",    "")
TOBIAS_PEAKS      = TOBIAS_CFG.get("peaks_bed")  or config.get("consensus_peaks_path", "")
TOBIAS_CORES      = TOBIAS_CFG.get("n_cores",       4)
# conditions: 명시적으로 지정되지 않으면 pairwise_comparisons에서 자동 도출
TOBIAS_CONDS = TOBIAS_CFG.get("conditions") or (
    list(dict.fromkeys(
        c for pair in config["da_analysis"]["pairwise_comparisons"] for c in pair
    )) if RUN_TOBIAS else []
)

# ──────────────────────────────────────────────
# Target rule
# ──────────────────────────────────────────────
rule all:
    input:
        # Global QC
        expand("{out}/global_qc/.global_qc_done.flag", out=OUT),
        expand("{out}/global_qc/global_qc_report.html", out=OUT),
        # Per-comparison outputs
        expand("{out}/pairwise/{pair}/final_da_results.csv",   out=OUT, pair=PAIRS),
        expand("{out}/pairwise/{pair}/volcano_plot.png",       out=OUT, pair=PAIRS),
        expand("{out}/pairwise/{pair}/.enrichment_done.flag",  out=OUT, pair=PAIRS),
        expand("{out}/pairwise/{pair}/.go_barplots_done.flag", out=OUT, pair=PAIRS),
        expand("{out}/pairwise/{pair}/final_da_result.xlsx",   out=OUT, pair=PAIRS),
        expand("{out}/pairwise/{pair}/final_go_result.xlsx",  out=OUT, pair=PAIRS),
        # Motif HOMER (optional)
        expand("{out}/pairwise/{pair}/.motif_done.flag", out=OUT, pair=PAIRS)
            if RUN_MOTIF else [],
        # Motif AME (optional)
        expand("{out}/pairwise/{pair}/.motif_ame_done.flag", out=OUT, pair=PAIRS)
            if RUN_AME else [],
        # TOBIAS footprinting (optional, per pair)
        expand("{out}/tobias/{pair}/.tobias_done.flag", out=OUT, pair=PAIRS)
            if RUN_TOBIAS else [],
        # chromVAR (optional, global)
        expand("{out}/chromvar/.chromvar_done.flag", out=OUT)
            if RUN_CHROMVAR else [],
        # Peak overlap (optional, multi-comparison)
        expand("{out}/multi_comparison/.overlap_done.flag", out=OUT)
            if RUN_OVERLAP else [],
        # Time-course (optional)
        expand("{out}/timecourse/.timecourse_done.flag", out=OUT)
            if RUN_TIMECOURSE else [],
        # SeqViewer export (optional)
        expand("{out}/pairwise/{pair}/.seqviewer_export_done.flag", out=OUT, pair=PAIRS)
            if RUN_SEQVIEWER else [],
        # SeqViewer aggregate manifest (optional)
        expand("{out}/seqviewer/seqviewer_manifest.json", out=OUT)
            if RUN_SEQVIEWER else [],
        # BigWig collection (optional)
        expand("{out}/bigwig/.bigwig_done.flag", out=OUT)
            if RUN_BIGWIG else [],
        # IGV bundle (optional)
        expand("{out}/pairwise/{pair}/sig_peaks_igv.bed", out=OUT, pair=PAIRS)
            if RUN_IGV_BUNDLE else [],
        expand("{out}/igv_bundle/.igv_bundle_done.flag", out=OUT)
            if RUN_IGV_BUNDLE else [],
        # Methods section
        expand("{out}/methods_section.md", out=OUT),
        # Summary report
        expand("{out}/summary_report.html", out=OUT),
        # Google Drive upload (optional)
        expand("{out}/.gdrive_upload_done.flag", out=OUT)
            if RUN_UPLOAD else [],


# ──────────────────────────────────────────────
# Rule 0: Global QC (all samples)
# ──────────────────────────────────────────────
rule global_qc_plots:
    input:
        counts   = config["count_matrix_path"],
        metadata = config["metadata_path"],
    output:
        flag = touch("{out}/global_qc/.global_qc_done.flag"),
    params:
        out_dir = "{out}/global_qc",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/global_qc.log"
    shell:
        "Rscript src/analysis/02a_global_qc.R "
        "{params.config} {params.out_dir} > {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 1: Differential Accessibility (per comparison)
# ──────────────────────────────────────────────
rule run_pairwise_da:
    input:
        counts   = config["count_matrix_path"],
        metadata = config["metadata_path"],
    output:
        results = "{out}/pairwise/{pair}/final_da_results.csv",
        counts  = "{out}/pairwise/{pair}/normalized_counts.csv",
    params:
        compare = lambda wc: wc.pair.split("_vs_")[0],
        base    = lambda wc: wc.pair.split("_vs_")[1],
        out_dir = "{out}/pairwise/{pair}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/{pair}_da.log"
    shell:
        "Rscript src/analysis/01_run_pairwise_da.R "
        "{params.config} {params.compare} {params.base} {params.out_dir} "
        "> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 2a: Pairwise QC plots (volcano, MA)
# ──────────────────────────────────────────────
rule pairwise_plots:
    input:
        results = "{out}/pairwise/{pair}/final_da_results.csv",
    output:
        volcano = "{out}/pairwise/{pair}/volcano_plot.png",
        flag    = touch("{out}/pairwise/{pair}/.pairwise_qc_done.flag"),
    params:
        compare = lambda wc: wc.pair.split("_vs_")[0],
        base    = lambda wc: wc.pair.split("_vs_")[1],
        out_dir = "{out}/pairwise/{pair}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/{pair}_plots.log"
    shell:
        "Rscript src/analysis/02c_pairwise_plots.R "
        "{params.config} {params.compare} {params.base} {params.out_dir} "
        "> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 3: Peak annotation + GO/KEGG enrichment
# ──────────────────────────────────────────────
rule peak_annotation_go:
    input:
        results = "{out}/pairwise/{pair}/final_da_results.csv",
        peaks   = config["consensus_peaks_path"],
    output:
        go  = expand(
            "{{out}}/pairwise/{{pair}}/go_enrichment_{geneset}_{onto}.csv",
            geneset=GENE_LISTS, onto=GO_ONTOS
        ),
        kegg = expand(
            "{{out}}/pairwise/{{pair}}/kegg_enrichment_{geneset}.csv",
            geneset=GENE_LISTS
        ),
        flag = touch("{out}/pairwise/{pair}/.enrichment_done.flag"),
    params:
        compare = lambda wc: wc.pair.split("_vs_")[0],
        base    = lambda wc: wc.pair.split("_vs_")[1],
        out_dir = "{out}/pairwise/{pair}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/{pair}_enrichment.log"
    shell:
        "Rscript src/analysis/03_peak_annotation_go.R "
        "{params.config} {params.compare} {params.base} {params.out_dir} "
        "> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 4: GO barplots
# ──────────────────────────────────────────────
rule go_barplots:
    input:
        flag = "{out}/pairwise/{pair}/.enrichment_done.flag",
    output:
        flag = touch("{out}/pairwise/{pair}/.go_barplots_done.flag"),
    params:
        out_dir = "{out}/pairwise/{pair}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/{pair}_barplots.log"
    shell:
        "Rscript src/analysis/04_go_barplots.R "
        "{params.config} {params.out_dir} > {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 5: Motif enrichment (ATAC-specific, optional)
# ──────────────────────────────────────────────
rule motif_enrichment:
    input:
        results = "{out}/pairwise/{pair}/final_da_results.csv",
        peaks   = config["consensus_peaks_path"],
    output:
        flag = touch("{out}/pairwise/{pair}/.motif_done.flag"),
    params:
        compare = lambda wc: wc.pair.split("_vs_")[0],
        base    = lambda wc: wc.pair.split("_vs_")[1],
        out_dir = "{out}/pairwise/{pair}/motif",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/{pair}_motif.log"
    shell:
        "Rscript src/analysis/05_motif_analysis.R "
        "{params.config} {params.compare} {params.base} {params.out_dir} "
        "> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 5b: Motif enrichment (MEME AME, optional)
# ──────────────────────────────────────────────
rule motif_ame_enrichment:
    input:
        results = "{out}/pairwise/{pair}/final_da_results.csv",
        peaks   = config["consensus_peaks_path"],
    output:
        flag = touch("{out}/pairwise/{pair}/.motif_ame_done.flag"),
    params:
        compare = lambda wc: wc.pair.split("_vs_")[0],
        base    = lambda wc: wc.pair.split("_vs_")[1],
        out_dir = "{out}/pairwise/{pair}/motif_ame",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/{pair}_motif_ame.log"
    shell:
        "Rscript src/analysis/05b_motif_analysis_ame.R "
        "{params.config} {params.compare} {params.base} {params.out_dir} "
        "> {log} 2>&1"


if RUN_TOBIAS:
    # ──────────────────────────────────────────────
    # Rule D-1: TOBIAS ATACorrect — Tn5 bias 보정 (조건별 1회)
    # 전제: BAM 인덱스(.bai), genome FASTA 인덱스(.fai) 필요
    # ──────────────────────────────────────────────
    rule tobias_atacorrect:
        input:
            bam    = lambda wc: os.path.join(TOBIAS_BAM_DIR,
                                 wc.cond + TOBIAS_BAM_SUFFIX),
            genome = TOBIAS_GENOME_FA,
            peaks  = TOBIAS_PEAKS,
        output:
            bw = "{out}/tobias/corrected/{cond}_corrected.bw",
        params:
            out_dir = "{out}/tobias/corrected",
            prefix  = "{cond}",
            cores   = TOBIAS_CORES,
        log:
            "{out}/logs/tobias_atacorrect_{cond}.log"
        shell:
            "TOBIAS ATACorrect "
            "--bam {input.bam} "
            "--genome {input.genome} "
            "--peaks {input.peaks} "
            "--outdir {params.out_dir} "
            "--prefix {params.prefix} "
            "--cores {params.cores} "
            "> {log} 2>&1"

    # ──────────────────────────────────────────────
    # Rule D-2: TOBIAS ScoreBigwig — footprint score 계산 (조건별 1회)
    # ──────────────────────────────────────────────
    rule tobias_scorebigwig:
        input:
            bw    = "{out}/tobias/corrected/{cond}_corrected.bw",
            peaks = TOBIAS_PEAKS,
        output:
            bw = "{out}/tobias/footprints/{cond}_footprints.bw",
        params:
            out_dir = "{out}/tobias/footprints",
            prefix  = "{cond}",
            cores   = TOBIAS_CORES,
        log:
            "{out}/logs/tobias_scorebigwig_{cond}.log"
        shell:
            "TOBIAS ScoreBigwig "
            "--signal {input.bw} "
            "--peaks {input.peaks} "
            "--outdir {params.out_dir} "
            "--prefix {params.prefix} "
            "--cores {params.cores} "
            "> {log} 2>&1"

    # ──────────────────────────────────────────────
    # Rule D-3: TOBIAS BINDetect — TF 결합 변화 탐지 (비교군별)
    #           완료 후 tobias_postprocess.R 자동 호출
    # ──────────────────────────────────────────────
    rule tobias_bindetect:
        input:
            bw1    = lambda wc: "{out}/tobias/footprints/{cond}_footprints.bw".format(
                         out=wc.out, cond=wc.pair.split("_vs_")[0]),
            bw2    = lambda wc: "{out}/tobias/footprints/{cond}_footprints.bw".format(
                         out=wc.out, cond=wc.pair.split("_vs_")[1]),
            motif  = TOBIAS_MOTIF_FILE,
            genome = TOBIAS_GENOME_FA,
            peaks  = TOBIAS_PEAKS,
        output:
            results = "{out}/tobias/{pair}/bindetect_results.txt",
            flag    = touch("{out}/tobias/{pair}/.tobias_done.flag"),
        params:
            compare = lambda wc: wc.pair.split("_vs_")[0],
            base    = lambda wc: wc.pair.split("_vs_")[1],
            out_dir = "{out}/tobias/{pair}",
            cores   = TOBIAS_CORES,
            config  = lambda wildcards: workflow.configfiles[0],
        log:
            "{out}/logs/tobias_bindetect_{pair}.log"
        shell:
            "TOBIAS BINDetect "
            "--bigwig {input.bw1} {input.bw2} "
            "--signals {params.compare} {params.base} "
            "--motifs {input.motif} "
            "--genome {input.genome} "
            "--peaks {input.peaks} "
            "--outdir {params.out_dir} "
            "--cores {params.cores} "
            "> {log} 2>&1 && "
            "Rscript src/analysis/tobias_postprocess.R "
            "{params.config} {params.compare} {params.base} {params.out_dir} "
            ">> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 7: chromVAR TF activity (optional, global — runs once for all samples)
# ──────────────────────────────────────────────
rule chromvar_analysis:
    input:
        counts   = config["count_matrix_path"],
        metadata = config["metadata_path"],
        peaks    = config["consensus_peaks_path"],
    output:
        flag = touch("{out}/chromvar/.chromvar_done.flag"),
    params:
        out_dir = "{out}/chromvar",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/chromvar.log"
    shell:
        "Rscript src/analysis/07_chromvar_analysis.R "
        "{params.config} {params.out_dir} "
        "> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 13: Multi-comparison peak overlap (optional)
# ──────────────────────────────────────────────
rule multi_comparison_overlap:
    input:
        expand("{{out}}/pairwise/{pair}/final_da_results.csv", pair=PAIRS),
    output:
        flag = touch("{out}/multi_comparison/.overlap_done.flag"),
    params:
        out_dir = "{out}/multi_comparison",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/multi_comparison_overlap.log"
    shell:
        "Rscript src/analysis/09_peak_overlap.R "
        "{params.config} {params.out_dir} "
        "> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 14: Time-course temporal analysis (optional)
# ──────────────────────────────────────────────
rule timecourse_analysis:
    input:
        da_results  = expand("{{out}}/pairwise/{pair}/final_da_results.csv", pair=PAIRS),
        norm_counts = expand("{{out}}/pairwise/{pair}/normalized_counts.csv", pair=PAIRS),
    output:
        flag = touch("{out}/timecourse/.timecourse_done.flag"),
    params:
        out_dir = "{out}/timecourse",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/timecourse.log"
    shell:
        "Rscript src/analysis/10_timecourse_analysis.R "
        "{params.config} {params.out_dir} "
        "> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 6: Summary Excel table
# ──────────────────────────────────────────────
rule generate_da_summary_table:
    input:
        results = "{out}/pairwise/{pair}/final_da_results.csv",
        flag    = "{out}/pairwise/{pair}/.enrichment_done.flag",
    output:
        da_xlsx = "{out}/pairwise/{pair}/final_da_result.xlsx",
        go_xlsx = "{out}/pairwise/{pair}/final_go_result.xlsx",
    params:
        out_dir = "{out}/pairwise/{pair}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/{pair}_summary_table.log"
    shell:
        "Rscript src/analysis/06_generate_da_table.R "
        "{params.config} {params.out_dir} > {log} 2>&1"


# ──────────────────────────────────────────────
# Rule: IGV — significant DA peaks BED export (optional, per pair)
# ──────────────────────────────────────────────
rule export_igv_bed:
    input:
        results = "{out}/pairwise/{pair}/final_da_results.csv",
    output:
        bed = "{out}/pairwise/{pair}/sig_peaks_igv.bed",
    params:
        out_dir = "{out}/pairwise/{pair}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/{pair}_igv_bed.log"
    shell:
        "Rscript src/analysis/11_export_igv_bed.R "
        "{params.config} {params.out_dir} > {log} 2>&1"


# ──────────────────────────────────────────────
# Rule: IGV bundle — BigWig + consensus peaks + DA BED를 한 폴더로 (optional)
# ──────────────────────────────────────────────
rule bundle_igv:
    input:
        beds = expand("{{out}}/pairwise/{pair}/sig_peaks_igv.bed", pair=PAIRS),
    output:
        flag = touch("{out}/igv_bundle/.igv_bundle_done.flag"),
    params:
        out_dir = "{out}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/igv_bundle.log"
    shell:
        "Rscript src/analysis/12_bundle_igv.R "
        "{params.config} {params.out_dir} > {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 8: SeqViewer parquet export (optional)
# ──────────────────────────────────────────────
rule export_seqviewer:
    input:
        xlsx    = "{out}/pairwise/{pair}/final_da_result.xlsx",
        enr_flag= "{out}/pairwise/{pair}/.enrichment_done.flag",
    output:
        flag = touch("{out}/pairwise/{pair}/.seqviewer_export_done.flag"),
    params:
        compare = lambda wc: wc.pair.split("_vs_")[0],
        base    = lambda wc: wc.pair.split("_vs_")[1],
        out_dir = "{out}/pairwise/{pair}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/{pair}_seqviewer.log"
    shell:
        "Rscript src/analysis/06_export_seqviewer.R "
        "{params.config} {params.compare} {params.base} {params.out_dir} "
        "> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 9: Global QC HTML report
# ──────────────────────────────────────────────
rule global_qc_report:
    input:
        flag = "{out}/global_qc/.global_qc_done.flag",
    output:
        html = "{out}/global_qc/global_qc_report.html",
    params:
        qc_dir = "{out}/global_qc",
        config = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/global_qc_report.log"
    shell:
        "Rscript src/analysis/02d_generate_global_qc_report.R "
        "--config {params.config} "
        "--qc_plots_dir {params.qc_dir} "
        "--output_file {output.html} "
        "> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 10: Methods section Markdown
# ──────────────────────────────────────────────
rule generate_methods_section:
    input:
        # 모든 pairwise DA 완료 후 실행
        expand("{{out}}/pairwise/{pair}/final_da_result.xlsx", pair=PAIRS),
    output:
        md = "{out}/methods_section.md",
    params:
        out_dir = "{out}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/methods_section.log"
    shell:
        "Rscript src/analysis/08_generate_methods_section.R "
        "--config {params.config} "
        "--output-dir {params.out_dir} "
        "--output {output.md} "
        "> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 11: SeqViewer aggregate manifest + ZIP
# ──────────────────────────────────────────────
rule aggregate_seqviewer:
    input:
        flags = expand(
            "{{out}}/pairwise/{pair}/.seqviewer_export_done.flag",
            pair=PAIRS
        ),
    output:
        manifest = "{out}/seqviewer/seqviewer_manifest.json",
    params:
        out_dir = "{out}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/seqviewer_aggregate.log"
    shell:
        "Rscript src/analysis/06b_aggregate_seqviewer.R "
        "{params.config} {params.out_dir} "
        "> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 12: DA Summary HTML report
# ──────────────────────────────────────────────
# ──────────────────────────────────────────────
# Rule: BigWig collection (copy from nf-core output)
# ──────────────────────────────────────────────
rule collect_bigwig:
    output:
        flag = "{out}/bigwig/.bigwig_done.flag",
    params:
        rep_src = lambda wc: config.get("bigwig", {}).get("merged_replicate_dir", ""),
        lib_src = lambda wc: config.get("bigwig", {}).get("merged_library_dir",   ""),
        rep_dst = "{out}/bigwig/merged_replicate",
        lib_dst = "{out}/bigwig/merged_library",
    shell:
        """
        mkdir -p {params.rep_dst} {params.lib_dst}
        if [ -n "{params.rep_src}" ] && [ -d "{params.rep_src}" ]; then
            find "{params.rep_src}" -maxdepth 1 -name "*.bigWig" | while read f; do
                cp -f "$(readlink -f "$f")" "{params.rep_dst}/$(basename $f)"
            done
            echo "merged_replicate: $(ls {params.rep_dst}/*.bigWig 2>/dev/null | wc -l) files copied"
        else
            echo "merged_replicate_dir not set or not found — skipped"
        fi
        if [ -n "{params.lib_src}" ] && [ -d "{params.lib_src}" ]; then
            find "{params.lib_src}" -maxdepth 1 -name "*.bigWig" | while read f; do
                cp -f "$(readlink -f "$f")" "{params.lib_dst}/$(basename $f)"
            done
            echo "merged_library: $(ls {params.lib_dst}/*.bigWig 2>/dev/null | wc -l) files copied"
        else
            echo "merged_library_dir not set or not found — skipped"
        fi
        touch {output.flag}
        """


rule generate_summary_report:
    input:
        # DA results + volcano plots for all pairs
        expand("{{out}}/pairwise/{pair}/final_da_results.csv", pair=PAIRS),
        expand("{{out}}/pairwise/{pair}/volcano_plot.png",     pair=PAIRS),
        expand("{{out}}/pairwise/{pair}/.enrichment_done.flag", pair=PAIRS),
        # methods section must exist first (ensures full pipeline finished)
        "{out}/methods_section.md",
        # Optional analyses — included when enabled so report reflects final state
        expand("{out}/chromvar/.chromvar_done.flag", out=OUT)
            if RUN_CHROMVAR else [],
        expand("{out}/multi_comparison/.overlap_done.flag", out=OUT)
            if RUN_OVERLAP else [],
        expand("{out}/timecourse/.timecourse_done.flag", out=OUT)
            if RUN_TIMECOURSE else [],
        expand("{out}/tobias/{pair}/.tobias_done.flag", out=OUT, pair=PAIRS)
            if RUN_TOBIAS else [],
    output:
        html = "{out}/summary_report.html",
    params:
        out_dir = "{out}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/summary_report.log"
    shell:
        "Rscript src/analysis/07_generate_summary_report.R "
        "--config {params.config} "
        "--output-dir {params.out_dir} "
        "--output {output.html} "
        "> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule: Upload results to Google Drive via rclone (optional)
# ──────────────────────────────────────────────
if RUN_UPLOAD:
    rule upload_to_gdrive:
        input:
            # rclone copies the *entire* {out} directory, so every rule that still
            # writes files under {out} must be a dependency here — otherwise
            # Snakemake may schedule this concurrently with a slow job (e.g. HOMER
            # motif) and rclone will hit a file mid-write and fail the transfer.
            summary    = "{out}/summary_report.html",
            methods    = "{out}/methods_section.md",
            go_tables  = expand("{{out}}/pairwise/{pair}/final_go_result.xlsx", pair=PAIRS),
            motif      = expand("{{out}}/pairwise/{pair}/.motif_done.flag", pair=PAIRS)
                if RUN_MOTIF else [],
            motif_ame  = expand("{{out}}/pairwise/{pair}/.motif_ame_done.flag", pair=PAIRS)
                if RUN_AME else [],
            tobias     = expand("{{out}}/tobias/{pair}/.tobias_done.flag", pair=PAIRS)
                if RUN_TOBIAS else [],
            seqviewer  = expand("{{out}}/pairwise/{pair}/.seqviewer_export_done.flag", pair=PAIRS)
                if RUN_SEQVIEWER else [],
            seqviewer_manifest = "{out}/seqviewer/seqviewer_manifest.json"
                if RUN_SEQVIEWER else [],
            bigwig     = "{out}/bigwig/.bigwig_done.flag"
                if RUN_BIGWIG else [],
            igv_beds   = expand("{{out}}/pairwise/{pair}/sig_peaks_igv.bed", pair=PAIRS)
                if RUN_IGV_BUNDLE else [],
            igv_bundle = "{out}/igv_bundle/.igv_bundle_done.flag"
                if RUN_IGV_BUNDLE else [],
        output:
            flag = touch("{out}/.gdrive_upload_done.flag"),
        params:
            remote      = lambda wc: config.get("upload", {}).get("remote", "gd_pargilbong:"),
            dest_folder = lambda wc: config.get("upload", {}).get("dest_folder", "ATAC-Seq_Results"),
            basename    = lambda wc: Path(wc.out).name,
        log:
            "{out}/logs/upload_to_gdrive.log"
        shell:
            "RCLONE_BIN=$(command -v rclone || echo /home/ngs/program/anaconda3/envs/atac-seq-da-analysis/bin/rclone); "
            "\"$RCLONE_BIN\" copy {wildcards.out} {params.remote}{params.dest_folder}/{params.basename} "
            "--exclude 'logs/upload_to_gdrive.log' "
            "--log-level INFO > {log} 2>&1"
