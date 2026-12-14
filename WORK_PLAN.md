# ATAC-seq DA Analysis Pipeline — 작업 계획서

작성일: 2026-06-08  
대상 파이프라인: `/home/ngs/ngs-pipeline/atac-seq-da-analysis`

---

## 개요

이 파이프라인은 nf-core/atacseq (2차 분석)의 결과를 받아 Differential Accessibility (DA) 분석부터 downstream 해석까지 수행하는 3차 분석 파이프라인이다.

계획은 두 단계로 구분한다:

- **1단계 (분석 완성)**: ATAC-seq 분야에서 표준으로 요구되는 분석을 과학적으로 올바른 수준으로 구현하고, 결과를 사람이 읽을 수 있는 형식(CSV / TSV / Excel)으로 저장한다.
- **2단계 (도구 연동)**: 1단계에서 생성된 텍스트 결과 파일을 CMG-SeqViewer용 parquet 형식으로 변환한다. 텍스트 파일이 표준화되면 이 파이프라인 외부에서 생성된 결과도 동일하게 수용할 수 있다.

---

## Part 0. 프로젝트별 분석 실행 현황

| 프로젝트 | 비교군 | DA | GO/KEGG | HOMER Motif | chromVAR | Overlap | Timecourse |
|----------|--------|:--:|:-------:|:-----------:|:--------:|:-------:|:----------:|
| 2026-04-ben-mouse-atac | 5개 (3H/6H/1D/2D/3D vs CONTROL) | ✅ | ✅ | ✅ | ✅ | ✅ | ✅ |
| 2025-12-hiy-mouse-atac | 4개 (Acute 1D/3D, Chronic 100/200uM vs Control) | ✅ | ✅ | ⚠️ peaks 부족 | ✅ | ✅ | ✅ |
| 2026-04-pym-mouse-atac | 3개 (GABA/H2O2_1uM/H2O2_10uM vs Veh) | ✅ | ✅ | ⚠️ DA peaks 없음 | ✅ | ✅ | — |

> **ben HOMER**: 2026-06-10 `comment.char` 버그 수정 후 5개 비교군 전체 재실행 완료.  
> **ljh-hiy HOMER**: peaks 부족으로 knownResults 없음 (최대 down=35). `.motif_done.flag` 생성으로 output structure 일치.  
> **pym HOMER**: DA peaks 자체가 0개 (padj<0.05 기준). `.motif_done.flag` 생성으로 output structure 일치.

---

## Part 1. 현재 지원하는 분석 (완성 수준 점검)

### ✅ 완성된 분석

| 분석 | 방법 | 주요 출력 |
|------|------|-----------|
| Differential Accessibility | DESeq2 (LFC shrinkage) | `final_da_results.csv`, `final_da_result.xlsx` |
| Peak Annotation | ChIPseeker | genomic distribution (Promoter/Exon/Intron/...), TSS distance |
| GO/KEGG Enrichment | clusterProfiler | `go_enrichment_*.csv`, `final_go_result.xlsx` |
| QC (Global + Pairwise) | PCA, distance heatmap, volcano, MA | PNG, HTML report |
| Multi-comparison Peak Overlap | UpSet, Venn | `peak_membership_matrix.csv`, `upset_plot.png` |
| Time-course Clustering | Z-score K-means | `da_peaks_temporal_clusters.csv`, trend plots |
| chromVAR TF Activity | JASPAR2020, Wilcoxon | `tf_variability.csv`, `differential_tf/{pair}_diff_tf.csv` |
| HOMER Motif Enrichment | findMotifsGenome.pl | `knownResults.txt`, `top_known_motifs_{dir}.csv`, `motif_enrichment_summary.xlsx`, barplot/dotplot PNG |
| IGV Bundle (2026-06-17 추가) | significant DA peak → BED9(itemRgb) + BigWig/consensus peaks symlink + session XML | `pairwise/{pair}/sig_peaks_igv.bed`, `igv_bundle/igv_session.xml` |

> **2026-06-17 추가 보완**: `06_generate_da_table.R`의 `final_go_result.xlsx`에 cutoff/날짜/GO·KEGG 개수를 정리한 `Analysis_Info` 탭 추가. `09_peak_overlap.R`/`10_timecourse_analysis.R`의 `peak_membership_matrix.csv`/`da_peaks_temporal_clusters.csv`에 `peak_info_path` 기반 `gene_name`/`annotation` 등 컬럼을 peak_id 옆에 자동 주석 (`annotate_with_peak_info()`, `src/utils/load_data.R`). 여러 프로젝트를 한 번에 재실행하기 위한 `run_all.sh` (auto-discover + include/exclude glob 필터) 추가 — 사용법은 `README.md` "5. 여러 프로젝트 일괄 실행" 참고.

---

## Part 2. 추가되어야 하는 분석

ATAC-seq downstream 분석에서 고영향 저널이 요구하는 수준을 기준으로 현재 파이프라인의 공백을 정리한다.

---

### [A] TF Motif Enrichment — HOMER ✅ 완성

**분석 목적**  
DA peak에 어떤 TF binding motif가 통계적으로 enriched 되어 있는지 파악한다. chromatin이 열린 영역에서 어떤 TF가 작동했는가를 설명하는 핵심 분석으로, 리뷰어가 거의 필수적으로 요구한다.

**현황**: 완성. 2026-06-10 기준 두 가지 버그가 수정되어 정상 동작 중.

#### ~~A-1. 버그 수정 — `peaks_to_bed()` 재작성~~ ✅ 완료

수정 파일: `src/analysis/05_motif_analysis.R`

peak_id `Interval_XXXXX` 형식을 `chr:start-end`로 파싱하던 버그를 consensus peaks BED 파일 역조회 방식으로 수정. BED 변환 및 HOMER 실행 정상화.

#### 추가 버그 수정 — `read_homer_tsv()` comment.char ✅ 완료 (2026-06-10)

수정 파일: `src/analysis/05_motif_analysis.R`

R `read.table()` 기본값 `comment.char = "#"`로 인해 knownResults.txt 헤더의 `# of Target Sequences...` 컬럼명이 주석 처리되어 파싱 실패. `comment.char = ""`를 명시적으로 추가하여 수정. 이 버그로 인해 HOMER 실행 자체는 성공했으나 결과 수집/Excel/시각화가 모두 생략되고 있었음.

#### A-2. HOMER 분석 출력 항목 확인 및 정리

HOMER 실행 시 생성되는 파일 구조:

```
motif/{geneset}/
├── knownResults.txt       ← Known motif 전체 결과 (탭 구분)
├── knownResults.html      ← 브라우저용 시각화
├── homerResults.txt       ← De novo motif 결과
├── homerResults.html
└── motifFindingParameters.txt
```

`knownResults.txt` 주요 컬럼:
```
Motif Name | Consensus | P-value | Log P-value | q-value(Benjamini)
| # of Target Sequences with Motif(of N Total)
| % of Targets Sequences with Motif
| # of Background Sequences with Motif(of M Total)
| % of Background Sequences with Motif
```

현재 파이프라인은 상위 20개 motif를 `top_known_motifs_{geneset}.csv`로 저장하고 있다. 이것으로는 부족하므로 아래 항목을 추가한다.

#### A-3. Excel 요약 ✅ 완료

파일: `motif/motif_enrichment_summary.xlsx`

| 시트 | 내용 |
|------|------|
| `Known_UP` | UP peak known motif 전체 (정렬: p-value 오름차순) |
| `Known_DOWN` | DOWN peak known motif 전체 |
| `Known_Summary` | UP/DOWN 상위 20개 나란히 비교 (TF명, p-value, target%, bg%) |
| `Denovo_UP` | UP peak de novo motif |
| `Denovo_DOWN` | DOWN peak de novo motif |

#### A-4. 시각화 ✅ 완료

- **`motif_barplot_up.png`**: UP peak 상위 20개 TF를 `-log10(p-value)` 기준 가로 막대 그래프
- **`motif_barplot_down.png`**: DOWN peak 동일
- **`motif_comparison_dotplot.png`**: UP vs DOWN 공통/특이 TF 비교 (x: target%, y: -log10(p-value), color: UP/DOWN)

---

### [B] chromVAR 결과 보완 — Excel 및 시각화 추가

**분석 목적**  
chromVAR는 peak 단위가 아닌 TF motif 단위로 샘플 간 chromatin accessibility의 변화를 정량화한다. DA와 달리 개별 peak가 아닌 motif-level에서 TF activity를 평가하므로 DA 결과를 보완하는 중요한 분석이다. 현재 CSV는 생성되고 있으나 정리된 요약 Excel과 시각화가 부족하다.

**우선순위**: ★★★ | **난이도**: ★☆☆ | **예상 공수**: 1일

#### B-1. Excel 요약 추가 (신규)

파일: `chromvar/chromvar_summary.xlsx`

| 시트 | 내용 |
|------|------|
| `TF_Variability` | 전체 TF variability 순위 (tf_name, variability, rank) |
| `{pair}_DiffTF` | 비교군별 differential TF 결과 — 유의한 TF (padj < 0.05) 필터링 |
| `DiffTF_Summary` | 비교군 간 공통/특이 활성화 TF 비교 요약 |

구현 위치: `07_chromvar_analysis.R` 마지막 섹션 (openxlsx)

#### B-2. 시각화 보완 (신규)

현재 생성되는 시각화: `tf_deviation_heatmap.png`, `{pair}_diff_tf_plot.png`

추가할 시각화:
- **`{pair}_diff_tf_volcano.png`**: x축 delta z-score, y축 -log10(padj), 유의 TF 라벨
- **`tf_activity_heatmap_by_group.png`**: 조건별 평균 deviation score — 전체 TF 중 상위 가변 TF

---

### [C] MEME-Suite AME 지원 — HOMER 대안 추가

**분석 목적**  
AME (Analysis of Motif Enrichment)는 HOMER와 동일한 목적(DA peak에서 enriched TF motif 탐색)의 MEME-Suite 도구다. JASPAR 또는 MEME 포맷 motif DB를 사용하며, HOMER와 다른 통계 방법(Fisher's exact test 기반)을 적용한다. 두 도구의 결과를 교차 검증하면 신뢰도가 높아진다.

**우선순위**: ★★☆ | **난이도**: ★★☆ | **예상 공수**: 2일

#### C-1. 분석 스크립트 추가 (신규)

파일: `src/analysis/05b_motif_analysis_ame.R`

실행 흐름:
```
DA peak BED (up/down)
  → bedtools getfasta → up_peaks.fa, down_peaks.fa, all_peaks.fa (background)
  → AME: ame --control all_peaks.fa up_peaks.fa JASPAR2020.meme
  → ame_results/{geneset}/ame.tsv
```

config에 추가할 키:
```yaml
motif_ame:
  run_ame: false
  motif_db: ""          # JASPAR2020 CORE .meme 파일 경로
  genome_fasta: ""      # reference genome FASTA (bedtools getfasta용)
  gene_lists: ["up", "down"]
```

Snakemake rule: `rule motif_ame_enrichment` (선택)

#### C-2. 텍스트 출력

`ame_results/{geneset}/ame.tsv` 주요 컬럼:
```
rank | motif_db | motif_id | motif_alt_id | consensus
| p-value | adj_p-value | E-value | pos | neg
```

상위 결과 요약: `top_ame_motifs_{geneset}.csv`

#### C-3. Excel 요약 추가 (신규)

파일: `motif_ame/motif_ame_summary.xlsx`

HOMER Excel과 동일한 시트 구조 적용:

| 시트 | 내용 |
|------|------|
| `AME_UP` | UP peak AME 결과 전체 |
| `AME_DOWN` | DOWN peak AME 결과 전체 |
| `AME_Summary` | UP/DOWN 상위 20개 비교 |

#### C-4. 시각화 추가 (신규)

HOMER A-4와 동일한 형태:
- `ame_barplot_up.png`, `ame_barplot_down.png`
- `ame_comparison_dotplot.png`

---

### [D] TOBIAS BINDetect — TF Footprinting 분석

**분석 목적**  
HOMER와 chromVAR는 "peak가 열려있다"는 사실로부터 TF motif를 추론하지만, 실제로 TF가 결합했는지는 알 수 없다. TOBIAS는 Tn5 insertion bias를 보정한 뒤 motif 주변 footprint 패턴으로 실제 TF 결합 여부와 조건 간 결합 변화를 정량화한다. 이것이 HOMER/chromVAR보다 한 단계 높은 수준의 TF 분석이다.

**우선순위**: ★★☆ | **난이도**: ★★★ | **예상 공수**: 3~5일  
**전제 조건**: merged_replicate BAM 파일, reference genome FASTA, JASPAR motif 파일

#### D-1. 환경 및 config 추가

TOBIAS는 Python 기반으로 별도 conda 환경 또는 현재 환경에 추가 설치가 필요:
```bash
conda install --override-channels -c conda-forge -c bioconda tobias
```

config에 추가할 키:
```yaml
tobias:
  run_tobias: false
  bam_dir: ""           # merged_replicate BAM 디렉토리
  genome_fasta: ""      # reference genome FASTA
  motif_file: ""        # JASPAR .jaspar 또는 .meme 파일
  conditions: []        # 비교할 조건명 목록 (BAM 파일명과 일치)
```

#### D-2. Snakemake rule 구조 (신규 3개 rule)

```
rule tobias_atacorrect   # 조건별 1회: Tn5 bias 보정 → {cond}_corrected.bw
rule tobias_scorebigwig  # 조건별 1회: footprint score → {cond}_footprints.bw
rule tobias_bindetect    # 비교군별: TF 결합 변화 탐지 → bindetect_results.txt
```

각 rule은 shell 명령으로 TOBIAS CLI 호출 (R 스크립트 아님).

#### D-3. 텍스트 출력

`tobias/{pair}/bindetect_results.txt` 주요 컬럼:
```
output_prefix | name | motif_file
| {cond1}_mean_score | {cond1}_bound
| {cond2}_mean_score | {cond2}_bound
| {cond1}_{cond2}_change | {cond1}_{cond2}_pvalue
```

주의: 조건명이 컬럼명에 포함되는 동적 형식. 파싱 시 헤더에서 조건명을 자동 감지해야 함.

#### D-4. Excel 요약 추가 (신규)

파일: `tobias/{pair}/tobias_summary.xlsx`

| 시트 | 내용 |
|------|------|
| `BINDetect_All` | 전체 TF BINDetect 결과 |
| `BINDetect_Sig` | 유의한 TF 필터링 (pvalue < 0.05, |change| 기준 정렬) |
| `Activated_TFs` | cond1에서 더 결합 (change > 0) |
| `Repressed_TFs` | cond2에서 더 결합 (change < 0) |

#### D-5. 시각화 추가 (신규)

- **`bindetect_scatter.png`**: x축 cond1 mean score, y축 cond2 mean score, 대각선 기준 활성화/억제 TF, 유의 TF 라벨링
- **`bindetect_volcano.png`**: x축 footprint_change, y축 -log10(pvalue)

---

### [E] Peak-Gene 발현 상관관계 (향후)

**분석 목적**  
동일 샘플의 ATAC-seq peak accessibility와 RNA-seq gene expression 사이의 상관관계로 peak-gene 연결을 추론한다. 현재 ChIPseeker의 nearest gene 매핑보다 기능적 연결에 더 가까운 해석을 제공한다.

**우선순위**: ★☆☆ | **난이도**: ★★★ | **예상 공수**: 3~5일  
**전제 조건**: 동일 샘플의 RNA+ATAC 쌍 데이터, 최소 6쌍 이상 권장

현재 이 분석의 구현은 샘플 조건 충족 여부 확인 후 검토한다.

---

## Part 3. CMG-SeqViewer 연동 (2단계)

Part 2에서 텍스트/Excel 결과 파일이 완성된 뒤, 각 분석 결과를 parquet으로 변환하여 SeqViewer에 로드할 수 있게 한다.

**핵심 설계 원칙**: parquet 변환 스크립트는 텍스트 파일을 입력으로 받으므로, 이 파이프라인에서 생성된 파일이든 외부 툴에서 생성된 파일이든 규정된 컬럼 형식을 맞추면 동일하게 처리할 수 있다.

### SeqViewer dataset_type별 구현 상태

| dataset_type | 입력 파일 | 구현 상태 |
|---|---|:---:|
| `differential_accessibility` | `final_da_result.xlsx` | ✅ 완성 |
| `go_analysis` | `final_go_result.xlsx` | ✅ 완성 |
| `motif_enrichment` | `motif/{geneset}/knownResults.txt` 또는 `ame.tsv` | ❌ 미구현 |
| `chromvar_diff_tf` | `differential_tf/{pair}_diff_tf.csv` | ❌ 미구현 |
| `chromvar_deviation_matrix` | chromVAR deviation score matrix | ❌ 미구현 |
| `tf_footprint` | `tobias/{pair}/bindetect_results.txt` | ❌ 미구현 |

### SeqViewer 연동 구현 계획

**motif_enrichment parquet** (HOMER/AME 공통)

SeqViewer 표준 컬럼:
```
motif_name     ← TF명 (Motif Name 또는 motif_alt_id에서 추출)
motif_pvalue   ← P-value 또는 p-value
motif_qvalue   ← q-value(Benjamini) 또는 adj_p-value
target_pct     ← % of Targets (문자열 → float)
bg_pct         ← % of Background (HOMER) 또는 neg/(pos+neg) (AME)
direction      ← "up" 또는 "down"
tool           ← "homer" 또는 "ame" (도구 구분용)
```

구현 파일: `src/utils/motif_export.R` (신규) — HOMER와 AME 형식을 모두 파싱하는 공통 함수

**chromvar_diff_tf parquet**

SeqViewer 표준 컬럼:
```
tf_name              ← TF명
delta_zscore         ← 조건 간 deviation score 차이
padj                 ← Wilcoxon 검정 adjusted p-value
mean_zscore_compare  ← 비교군 평균 z-score
mean_zscore_base     ← 기준군 평균 z-score
```

**tf_footprint parquet** (TOBIAS)

SeqViewer 표준 컬럼:
```
motif_name       ← name
cond1_score      ← {cond1}_mean_score
cond2_score      ← {cond2}_mean_score
footprint_change ← {cond1}_{cond2}_change
footprint_pvalue ← {cond1}_{cond2}_pvalue
cond1_bound      ← {cond1}_bound
cond2_bound      ← {cond2}_bound
```

구현 파일: `src/utils/tobias_export.R` (신규)

---

## 전체 작업 우선순위

| 순서 | Task | Part | 우선순위 | 난이도 | 공수 | 상태 |
|------|------|------|----------|--------|------|------|
| 1 | HOMER `peaks_to_bed()` 버그 수정 | 1 | ★★★ | ★☆☆ | 0.5일 | ✅ 완료 |
| 1b | HOMER `read_homer_tsv()` comment.char 버그 수정 | 1 | ★★★ | ★☆☆ | — | ✅ 완료 (2026-06-10) |
| 2 | HOMER Excel 요약 + 시각화 추가 | 1 | ★★★ | ★☆☆ | 0.5일 | ✅ 완료 |
| 3 | chromVAR Excel 요약 + 시각화 보완 | 1 | ★★★ | ★☆☆ | 1일 | 미완 |
| 4 | AME 지원 추가 (스크립트 + Excel + 시각화) | 1 | ★★☆ | ★★☆ | 2일 | 미완 |
| 5 | TOBIAS 파이프라인 (rule + Excel + 시각화) | 1 | ★★☆ | ★★★ | 3~5일 | 미완 |
| 6 | motif_enrichment parquet (HOMER/AME) | 2 | ★★☆ | ★☆☆ | 1일 | 미완 |
| 7 | chromvar_diff_tf parquet | 2 | ★★☆ | ★☆☆ | 0.5일 | 미완 |
| 8 | tf_footprint parquet (TOBIAS) | 2 | ★★☆ | ★☆☆ | 0.5일 | 미완 |
| 9 | Peak-Gene 상관 분석 | 1 | ★☆☆ | ★★★ | 3~5일 | 미완 |

---

## 수정/추가 대상 파일

### 수정
| 파일 | 내용 |
|------|------|
| `src/analysis/05_motif_analysis.R` | `peaks_to_bed()` 재작성, Excel/시각화 섹션 추가 |
| `src/analysis/07_chromvar_analysis.R` | Excel 요약, 추가 시각화 |
| `src/analysis/06_export_seqviewer.R` | motif/chromvar/tobias parquet export 추가 |
| `Snakefile` | AME rule, TOBIAS rule 추가 |
| `configs/template/config.yml` | `motif_ame`, `tobias` 섹션 추가 |

### 신규 추가
| 파일 | 내용 |
|------|------|
| `src/analysis/05b_motif_analysis_ame.R` | MEME AME 실행 + 텍스트/Excel/시각화 |
| `src/utils/motif_export.R` | HOMER/AME → parquet 공통 변환 함수 |
| `src/utils/tobias_export.R` | TOBIAS bindetect_results.txt → Excel/parquet |
