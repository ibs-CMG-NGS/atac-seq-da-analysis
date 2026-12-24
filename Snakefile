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
RUN_FIG_BUNDLE = config.get("export", {}).get("fig_atlas_bundle", {}).get("enabled", False)

# cmg-data-catalog 연동 (RNA-Seq_DE_GO_analysis Snakefile과 동일 패턴)
COLLECTION   = config.get("collection") or {}
CATALOG_REPO = COLLECTION.get("catalog_repo") or "/home/ngs/ngs-pipeline/cmg-data-catalog"

# GO term_cluster / rrvgo / cross_condition (docs/plan_go_term_clustering.md)
TERM_CLUSTER_ENABLED    = config.get("enrichment", {}).get("term_cluster",    {}).get("enabled", True)
RRVGO_ENABLED           = config.get("enrichment", {}).get("rrvgo",           {}).get("enabled", True)
CROSS_CONDITION_ENABLED = config.get("enrichment", {}).get("cross_condition", {}).get("enabled", False)

# Omnibus test / maSigPro / degPatterns (docs/plan_masigpro_degpatterns_upgrade.md)
RUN_OMNIBUS_TEST       = config.get("da_analysis", {}).get("run_omnibus_test", False)
RUN_MASIGPRO           = config.get("timecourse",   {}).get("masigpro", {}).get("enabled", False)
RUN_COACCESSIBILITY    = config.get("peak_overlap", {}).get("coaccessibility_modules", {}).get("enabled", False)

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
        # Omnibus DA test (optional)
        expand("{out}/omnibus_test_results.csv", out=OUT)
            if RUN_OMNIBUS_TEST else [],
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
        # maSigPro time-series (optional)
        expand("{out}/time_series/.masigpro_done.flag", out=OUT)
            if RUN_MASIGPRO else [],
        # degPatterns co-accessibility modules (optional)
        expand("{out}/coexpression_modules/coaccessibility_module_assignments.csv", out=OUT)
            if RUN_COACCESSIBILITY else [],
        # SeqViewer export (optional)
        expand("{out}/pairwise/{pair}/.seqviewer_export_done.flag", out=OUT, pair=PAIRS)
            if RUN_SEQVIEWER else [],
        # FigRism 그림 번들 (optional)
        expand("{out}/pairwise/{pair}/.fig_bundle_export_done.flag", out=OUT, pair=PAIRS)
            if RUN_FIG_BUNDLE else [],
        expand("{out}/cross_condition/.fig_bundle_export_done.flag", out=OUT)
            if (RUN_FIG_BUNDLE and CROSS_CONDITION_ENABLED) else [],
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
        # GO term_cluster / rrvgo clustered tables — per pair (optional, default on)
        expand("{out}/pairwise/{pair}/final_go_clustered_results.xlsx", out=OUT, pair=PAIRS)
            if TERM_CLUSTER_ENABLED else [],
        expand("{out}/pairwise/{pair}/final_go_rrvgo_clustered_results.xlsx", out=OUT, pair=PAIRS)
            if RRVGO_ENABLED else [],
        # Cross-Condition GO comparison (optional, opt-in — 조건 2개 이상인 프로젝트만)
        expand("{out}/cross_condition/condition_count_log.txt", out=OUT)
            if CROSS_CONDITION_ENABLED else [],
        # term_cluster/rrvgo for timecourse clusters / overlap groups (해당 분석이 켜진 경우만)
        expand("{out}/timecourse/final_go_clustered_results.xlsx", out=OUT)
            if (RUN_TIMECOURSE and TERM_CLUSTER_ENABLED) else [],
        expand("{out}/timecourse/final_go_rrvgo_clustered_results.xlsx", out=OUT)
            if (RUN_TIMECOURSE and RRVGO_ENABLED) else [],
        expand("{out}/multi_comparison/final_go_clustered_results.xlsx", out=OUT)
            if (RUN_OVERLAP and TERM_CLUSTER_ENABLED) else [],
        expand("{out}/multi_comparison/final_go_rrvgo_clustered_results.xlsx", out=OUT)
            if (RUN_OVERLAP and RRVGO_ENABLED) else [],
        # Methods section
        expand("{out}/methods_section.md", out=OUT),
        # Summary report
        expand("{out}/summary_report.html", out=OUT),
        # Google Drive upload (optional)
        expand("{out}/.gdrive_upload_done.flag", out=OUT)
            if RUN_UPLOAD else [],
        # cmg-data-catalog에 실행 기록 (collection.update: true 시)
        expand("{out}/seqviewer/.collection_registered.flag", out=OUT)
            if (RUN_SEQVIEWER and COLLECTION.get("update", False)) else [],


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
# Rule: Omnibus DA test (optional — da_analysis.run_omnibus_test)
# ──────────────────────────────────────────────
rule run_omnibus_da_test:
    input:
        counts   = config["count_matrix_path"],
        metadata = config["metadata_path"],
    output:
        csv = "{out}/omnibus_test_results.csv",
    params:
        config = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/omnibus_da_test.log"
    shell:
        "Rscript src/analysis/01a_run_omnibus_da_test.R "
        "{params.config} {output.csv} > {log} 2>&1"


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
# Rule: term_cluster/rrvgo clustered GO Excel for overlap groups (optional)
# ──────────────────────────────────────────────
rule generate_clustered_go_table_overlap:
    input:
        overlap_flag = "{out}/multi_comparison/.overlap_done.flag",
    output:
        excel = "{out}/multi_comparison/final_go_clustered_results.xlsx",
    params:
        out_dir = "{out}/multi_comparison",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/overlap_clustered_go_table.log"
    shell:
        "Rscript src/analysis/09b_generate_clustered_go_table.R "
        "{params.config} {params.out_dir} > {log} 2>&1"


rule generate_rrvgo_clustered_go_table_overlap:
    input:
        overlap_flag = "{out}/multi_comparison/.overlap_done.flag",
    output:
        excel = "{out}/multi_comparison/final_go_rrvgo_clustered_results.xlsx",
    params:
        out_dir = "{out}/multi_comparison",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/overlap_rrvgo_clustered_go_table.log"
    shell:
        "Rscript src/analysis/09d_generate_rrvgo_clustered_go_table.R "
        "{params.config} {params.out_dir} > {log} 2>&1"


# ──────────────────────────────────────────────
# Rule: degPatterns co-accessibility modules (optional —
# peak_overlap.coaccessibility_modules.enabled)
# ──────────────────────────────────────────────
rule run_coaccessibility_modules:
    input:
        omnibus_csv = "{out}/omnibus_test_results.csv",
    output:
        csv = "{out}/coexpression_modules/coaccessibility_module_assignments.csv",
    params:
        out_dir = "{out}/coexpression_modules",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/coaccessibility_modules.log"
    shell:
        # degPatterns의 깊은 재귀로 인한 스택 크래시 방지(§0-(3), maSigPro와 동일 리스크)
        "ulimit -s unlimited; "
        "Rscript src/analysis/09c_run_coaccessibility_modules.R "
        "{params.config} {input.omnibus_csv} {params.out_dir} > {log} 2>&1"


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
# Rule: term_cluster/rrvgo clustered GO Excel for timecourse clusters (optional)
# ──────────────────────────────────────────────
rule generate_clustered_go_table_timecourse:
    input:
        timecourse_flag = "{out}/timecourse/.timecourse_done.flag",
    output:
        excel = "{out}/timecourse/final_go_clustered_results.xlsx",
    params:
        out_dir = "{out}/timecourse",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/timecourse_clustered_go_table.log"
    shell:
        "Rscript src/analysis/10b_generate_clustered_go_table.R "
        "{params.config} {params.out_dir} > {log} 2>&1"


rule generate_rrvgo_clustered_go_table_timecourse:
    input:
        timecourse_flag = "{out}/timecourse/.timecourse_done.flag",
    output:
        excel = "{out}/timecourse/final_go_rrvgo_clustered_results.xlsx",
    params:
        out_dir = "{out}/timecourse",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/timecourse_rrvgo_clustered_go_table.log"
    shell:
        "Rscript src/analysis/10d_generate_rrvgo_clustered_go_table.R "
        "{params.config} {params.out_dir} > {log} 2>&1"


# ──────────────────────────────────────────────
# Rule: Cross-Condition GO comparison (optional, opt-in — 조건 2개 이상 프로젝트만)
# ──────────────────────────────────────────────
rule run_cross_condition_comparison:
    input:
        # 프로젝트의 모든 pairwise 비교가 끝난 뒤 딱 한 번 실행(pair 단위 wildcard 아님)
        enrichment_flags = expand("{{out}}/pairwise/{pair}/.enrichment_done.flag", pair=PAIRS),
    output:
        log_summary = "{out}/cross_condition/condition_count_log.txt",
    params:
        out_dir = "{out}/cross_condition",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/cross_condition_comparison.log"
    shell:
        "Rscript src/analysis/13_run_cross_condition_comparison.R "
        "{params.config} {params.out_dir} > {log} 2>&1"


# ──────────────────────────────────────────────
# Rule: maSigPro time-series DA (optional — timecourse.masigpro.enabled)
# ──────────────────────────────────────────────
rule run_masigpro_timeseries_atac:
    input:
        da_results  = expand("{{out}}/pairwise/{pair}/final_da_results.csv", pair=PAIRS),
    output:
        # timecourse.masigpro.variants가 설정되면 variant별 하위 디렉토리
        # ({out}/time_series/{label}/...)로 나뉘어 고정 파일 경로 하나로 표현할 수
        # 없으므로(§3B variants 확장) flag로 완료를 추적한다.
        flag = touch("{out}/time_series/.masigpro_done.flag"),
    params:
        out_dir = "{out}/time_series",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/masigpro_timeseries.log"
    shell:
        # see.genes()의 깊은 재귀로 인한 "C stack usage ... too close to the limit"
        # 크래시 방지(RNA-seq 파이프라인에서 실제 발생 전례, §0-(3) 참고)
        "ulimit -s unlimited; "
        "Rscript src/analysis/10c_run_masigpro_timeseries.R "
        "{params.config} {params.out_dir} > {log} 2>&1"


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
# Rule: GO term clustering (Jaccard) — clustered GO Excel (optional, per pair)
# ──────────────────────────────────────────────
rule generate_clustered_go_table:
    input:
        enrichment_flag = "{out}/pairwise/{pair}/.enrichment_done.flag",
    output:
        excel = "{out}/pairwise/{pair}/final_go_clustered_results.xlsx",
    params:
        compare = lambda wc: wc.pair.split("_vs_")[0],
        base    = lambda wc: wc.pair.split("_vs_")[1],
        out_dir = "{out}/pairwise/{pair}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/{pair}_clustered_go_table.log"
    shell:
        "Rscript src/analysis/03b_generate_clustered_go_table.R "
        "{params.config} {params.compare} {params.base} {params.out_dir} "
        "> {log} 2>&1"


# ──────────────────────────────────────────────
# Rule: rrvgo semantic reduction — clustered GO Excel (optional, per pair)
# ──────────────────────────────────────────────
rule generate_rrvgo_clustered_go_table:
    input:
        enrichment_flag = "{out}/pairwise/{pair}/.enrichment_done.flag",
    output:
        excel = "{out}/pairwise/{pair}/final_go_rrvgo_clustered_results.xlsx",
    params:
        compare = lambda wc: wc.pair.split("_vs_")[0],
        base    = lambda wc: wc.pair.split("_vs_")[1],
        out_dir = "{out}/pairwise/{pair}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/{pair}_rrvgo_clustered_go_table.log"
    shell:
        "Rscript src/analysis/03d_generate_rrvgo_clustered_go_table.R "
        "{params.config} {params.compare} {params.base} {params.out_dir} "
        "> {log} 2>&1"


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
        # 06은 아래 결과를 "있으면" 내보낸다: 기다리지 않으면 새 output_dir에서 조용히 빠진다
        chromvar = "{out}/chromvar/.chromvar_done.flag" if RUN_CHROMVAR else [],
        motif    = "{out}/pairwise/{pair}/.motif_done.flag" if RUN_MOTIF else [],
        ame      = "{out}/pairwise/{pair}/.motif_ame_done.flag" if RUN_AME else [],
        tobias   = "{out}/tobias/{pair}/.tobias_done.flag" if RUN_TOBIAS else [],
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
# Rule: FigRism 그림 번들 (export.fig_atlas_bundle.enabled 시). RNA-Seq_DE_GO_analysis와 같은 번들 형식
# ──────────────────────────────────────────────
rule export_da_go_bundle:
    input:
        da       = "{out}/pairwise/{pair}/final_da_results.csv",
        enr_flag = "{out}/pairwise/{pair}/.enrichment_done.flag",
        # go_termcluster_*.csv, go_rrvgo_*.csv는 아래 단계가 만든다
        clustered = "{out}/pairwise/{pair}/final_go_clustered_results.xlsx" if TERM_CLUSTER_ENABLED else [],
        rrvgo     = "{out}/pairwise/{pair}/final_go_rrvgo_clustered_results.xlsx" if RRVGO_ENABLED else [],
    output:
        flag = touch("{out}/pairwise/{pair}/.fig_bundle_export_done.flag"),
    params:
        compare = lambda wc: wc.pair.split("_vs_")[0],
        base    = lambda wc: wc.pair.split("_vs_")[1],
        out_dir = "{out}/pairwise/{pair}",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/{pair}_fig_bundle.log"
    shell:
        "Rscript src/analysis/14_export_da_go_bundle.R "
        "{params.config} {params.compare} {params.base} {params.out_dir} > {log} 2>&1"


rule export_cross_condition_bundle:
    input:
        log_summary = "{out}/cross_condition/condition_count_log.txt",
    output:
        flag = touch("{out}/cross_condition/.fig_bundle_export_done.flag"),
    params:
        out_dir = "{out}/cross_condition",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/cross_condition_fig_bundle.log"
    shell:
        "Rscript src/analysis/15_export_cross_condition_bundle.R {params.config} {params.out_dir} > {log} 2>&1"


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
        # 전체 시료 VST 행렬(atac_norm)을 쓰는 단계
        global_qc = "{out}/global_qc/.global_qc_done.flag",
    output:
        manifest = "{out}/seqviewer/seqviewer_manifest.json",
    params:
        out_dir = "{out}",
        config  = lambda wildcards: workflow.configfiles[0],
        catalog = CATALOG_REPO,
    log:
        "{out}/logs/seqviewer_aggregate.log"
    shell:
        "(Rscript src/analysis/06b_aggregate_seqviewer.R "
        "{params.config} {params.out_dir} && "
        "python {params.catalog}/bin/catalog stamp --manifest {output.manifest} "
        "--pipeline-config {params.config}) > {log} 2>&1"


# ──────────────────────────────────────────────
# Rule 11b: 카탈로그에 실행 기록 (collection.update: true 시). 없으면 project.yaml 초안을
# 만들고, 있으면 자동 필드(runs·design·samples·config 사본)만 갱신한다. 카탈로그 커밋과
# 컬렉션 공개는 NGS core가 검토 후 따로 한다. (RNA-Seq_DE_GO_analysis Snakefile과 동일 패턴)
# ──────────────────────────────────────────────
rule register_collection_run:
    input:
        manifest    = "{out}/seqviewer/seqviewer_manifest.json",
        config_file = lambda wildcards: workflow.configfiles[0],
    output:
        flag = touch("{out}/seqviewer/.collection_registered.flag"),
    params:
        catalog = CATALOG_REPO,
    log:
        "{out}/logs/register_collection_run.log"
    shell:
        "python {params.catalog}/bin/catalog register-run --pipeline atac "
        "--config {input.config_file} > {log} 2>&1"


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
            fig_bundles = expand("{{out}}/pairwise/{pair}/.fig_bundle_export_done.flag", pair=PAIRS)
                if RUN_FIG_BUNDLE else [],
            fig_bundle_cc = "{out}/cross_condition/.fig_bundle_export_done.flag"
                if (RUN_FIG_BUNDLE and CROSS_CONDITION_ENABLED) else [],
            igv_bundle = "{out}/igv_bundle/.igv_bundle_done.flag"
                if RUN_IGV_BUNDLE else [],
            clustered_go = expand("{{out}}/pairwise/{pair}/final_go_clustered_results.xlsx", pair=PAIRS)
                if TERM_CLUSTER_ENABLED else [],
            rrvgo_go   = expand("{{out}}/pairwise/{pair}/final_go_rrvgo_clustered_results.xlsx", pair=PAIRS)
                if RRVGO_ENABLED else [],
            cross_condition = "{out}/cross_condition/condition_count_log.txt"
                if CROSS_CONDITION_ENABLED else [],
            timecourse_clustered = "{out}/timecourse/final_go_clustered_results.xlsx"
                if (RUN_TIMECOURSE and TERM_CLUSTER_ENABLED) else [],
            timecourse_rrvgo     = "{out}/timecourse/final_go_rrvgo_clustered_results.xlsx"
                if (RUN_TIMECOURSE and RRVGO_ENABLED) else [],
            overlap_clustered    = "{out}/multi_comparison/final_go_clustered_results.xlsx"
                if (RUN_OVERLAP and TERM_CLUSTER_ENABLED) else [],
            overlap_rrvgo        = "{out}/multi_comparison/final_go_rrvgo_clustered_results.xlsx"
                if (RUN_OVERLAP and RRVGO_ENABLED) else [],
            omnibus_test = "{out}/omnibus_test_results.csv"
                if RUN_OMNIBUS_TEST else [],
            masigpro     = "{out}/time_series/.masigpro_done.flag"
                if RUN_MASIGPRO else [],
            coaccessibility = "{out}/coexpression_modules/coaccessibility_module_assignments.csv"
                if RUN_COACCESSIBILITY else [],
        output:
            flag = touch("{out}/.gdrive_upload_done.flag"),
        params:
            remote      = lambda wc: config.get("upload", {}).get("remote", "gd_pargilbong:"),
            dest_folder = lambda wc: config.get("upload", {}).get("dest_folder", "ATAC-Seq_Results"),
            basename    = lambda wc: Path(wc.out).name,
            # 연구자용 결과만 올린다. bigwig/는 igv_bundle/bigwig/와 같은 파일이고, motif의 하위 폴더는
            # HOMER 세부 출력(비교당 수백 개)이다: 요약 표·그림은 motif/ 바로 아래에 있다. 서버에는 모두 남는다.
            excludes    = "--exclude '/pairwise/*/motif/*/**' " + (
                "--exclude '/bigwig/**' " if RUN_IGV_BUNDLE else ""),
        log:
            "{out}/logs/upload_to_gdrive.log"
        shell:
            "RCLONE_BIN=$(command -v rclone || echo \"$CONDA_PREFIX/bin/rclone\"); "
            "\"$RCLONE_BIN\" copy {wildcards.out} {params.remote}{params.dest_folder}/{params.basename} "
            "--exclude '/logs/upload_to_gdrive.log' {params.excludes}"
            # Drive 요청 한도에 걸리면 큰 파일이 처음부터 다시 전송된다: 요청 수를 줄인다
            "--drive-chunk-size 128M --transfers 3 --checkers 4 --tpslimit 8 "
            "--log-level INFO > {log} 2>&1"
