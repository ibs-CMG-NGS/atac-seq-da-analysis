# ATAC-DA GO Term Clustering / rrvgo / Cross-Condition 이식 계획서

> **검토 확정 사항 (2026-08-26)**
> 1. **Phase 0 포함 확정** — `03_peak_annotation_go.R`의 `enrichGO()`/`enrichKEGG()` cutoff를
>    `pvalueCutoff=1.0, qvalueCutoff=1.0`으로 바꿔 raw 전체 결과를 저장하는 작업을 선행 작업으로
>    먼저 진행한다(§7 Phase 0). term_cluster/rrvgo 재실험 시 원본 없이 재실행해야 하는 문제를
>    처음부터 없앤다.
> 2. **스크립트 번호 충돌 수정** — 초안은 RNA-Seq_DE_GO_analysis의 번호(`05b`/`05d`/`12`)를 그대로
>    가져왔으나, ATAC-DA에는 이미 `05b_motif_analysis_ame.R`(motif AME)과 `12_bundle_igv.R`(IGV
>    번들)이 그 번호를 쓰고 있어 충돌한다. ATAC-DA에서 GO 관련 작업은 `03_peak_annotation_go.R`/
>    `04_go_barplots.R`에 있으므로(05번대는 motif 담당), 아래와 같이 번호를 조정한다 — 문서 전체에
>    이미 반영됨:
>    - `05b_generate_clustered_go_table.R` → **`03b_generate_clustered_go_table.R`**
>    - `05d_generate_rrvgo_clustered_go_table.R` → **`03d_generate_rrvgo_clustered_go_table.R`**
>    - `12_run_cross_condition_comparison.R` → **`13_run_cross_condition_comparison.R`**
>    - timecourse용 `10b`/`10d`, overlap용 `09b`/`09d`는 ATAC-DA에 번호 충돌이 없어 원안 그대로 유지.
> 3. **다음 단계**: 이번 세션은 계획 정리까지만 진행하고, 실제 코드 이식(구현)은 별도 세션/요청에서
>    시작한다.
>
> 아래 §7의 Phase 체크리스트가 확정된 실행 순서다(Phase 0 → 1 → 2 → 3 → 4 → 5 → 6, Phase 7은 선택).

> **Phase 0 구현 중 발견 사항 (2026-08-26)** — 실제 conda env(`atac-seq-da-analysis`)의
> `clusterProfiler 4.10.0`으로 직접 검증한 결과, §2 point 1의 전제("`enrichGO()`/`enrichKEGG()`에
> `pvalueCutoff`/`qvalueCutoff`를 실제 컷오프로 넘기면 저장 시점에 결과가 걸러진다")가 **이 버전에서는
> 사실이 아님**이 확인됐다. `pvalueCutoff=0.05, qvalueCutoff=0.25`로 호출하든 `1.0, 1.0`으로 호출하든
> `@result`에 담기는 행(raw pvalue 최대 0.999까지 포함)이 **완전히 동일**하다(랜덤 유전자셋과
> `2026-04-ben-mouse-atac/1D_vs_CONTROL` 실데이터 둘 다로 확인, GO BP/CC/MF CSV byte-identical).
> 즉 **ATAC-DA는 처음부터 raw 전체 결과를 저장해 왔다** — cutoff 인자는 이 clusterProfiler
> 버전에서 사실상 무시된다.
>
> 이로 인해 계획이 다음과 같이 바뀐다:
> - `03_peak_annotation_go.R`의 cutoff를 `1.0/1.0`으로 바꾸는 코드 변경 자체는 **동작상 무의미(no-op)**
>   하지만, 의도를 명시하고 향후 clusterProfiler 버전이 바뀌어 cutoff가 다시 실제로 적용되기 시작해도
>   깨지지 않도록 **그대로 유지**한다(적용 완료, 아래 참고).
> - **더 중요한 실제 버그를 발견**: `06_generate_da_table.R`(→ `final_go_result.xlsx`)이 GO/KEGG CSV를
>   읽어 시트에 쓸 때 **한 번도 유의성 필터링을 하지 않았다** — cutoff가 애초에 저장 시점에 걸러진다는
>   잘못된 전제 위에 짜여 있었기 때문. 실제로는 저장된 CSV가 raw 전체였으므로 **기존에 완료된 모든
>   프로젝트의 `final_go_result.xlsx`에 비유의미 term이 그대로 섞여 들어가 있었다**(예:
>   `2026-04-ben-mouse-atac/1D_vs_CONTROL` TOTAL_BP 시트가 실제로는 4144개 유의미 term이어야 하는데
>   8683개 — raw 전체 — 가 들어가 있었음, 실측 확인). `04_go_barplots.R`은 이미 자체적으로
>   `p.adjust`/`qvalue` 필터를 걸고 있어 영향 없었음. `07_generate_summary_report.R`의 GO 요약
>   테이블도 같은 이유로 미검증 상태였음(top-5가 p-value 정렬이라 실제로 눈에 띄는 오류는 적었지만
>   원칙적으로 비유의미 term이 섞일 수 있는 구조였음).
> - **적용 완료**: `03_peak_annotation_go.R`(cutoff 1.0/1.0 + dotplot용 별도 유의성 필터),
>   `04_go_barplots.R`(qvalue 조건 추가), `06_generate_da_table.R`(GO/KEGG 시트 작성 전 유의성 필터
>   추가 — **실질적 버그 수정**), `07_generate_summary_report.R`(`read_go()`에 유의성 필터 추가 —
>   **실질적 버그 수정**) 네 파일 모두 수정 및 `2026-04-ben-mouse-atac/1D_vs_CONTROL`로 실행 검증 완료.
> - **해결됨 (Phase 6, 2026-08-26)**: 기존 완료 프로젝트들의 `final_go_result.xlsx`/
>   `summary_report.html`을 다시 생성해 비유의미 term을 제거하는 작업은 사용자 확인 후
>   Phase 6 백필에 포함해서 처리 완료(6개 프로젝트 전체). Google Drive 재업로드는 별도이며
>   아직 진행하지 않음 — 사용자가 원할 때 프로젝트별로 확인 후 진행 예정.

---

**작성 배경:** RNA-Seq_DE_GO_analysis 파이프라인에 이미 구현되어 검증된 세 가지 GO 요약/비교
기법 — ① Jaccard 기반 GO term clustering, ② rrvgo 의미론적 축약, ③ Cross-Condition GO 비교
(여러 pairwise 비교에 걸친 공통/방향역전/조건특이 term 분석) — 를 이 저장소(ATAC-DA)의 GO
enrichment 결과에도 동일하게 적용하기 위한 계획서. 두 파이프라인의 GO enrichment 산출물 포맷이
사실상 동일해서(아래 §2 참고) 새로 설계하지 않고 **거의 그대로 이식**하면 된다.

**참고 구현체(그대로 베낄 코드)**: `RNA-Seq_DE_GO_analysis` 저장소의
- `src/analysis/03_enrichment_analysis.R` — term_cluster/rrvgo 핵심 로직(해당 저장소 내 라인 기준 약 486~720행)
- `src/analysis/05b_generate_clustered_go_table.R` — Jaccard 클러스터링 CSV 취합 → CMG Excel
- `src/analysis/05d_generate_rrvgo_clustered_go_table.R` — rrvgo 축약 CSV 취합 → CMG Excel
- `src/analysis/12_run_cross_condition_comparison.R` — Cross-Condition GO 비교 (공통/방향역전/
  조건특이/혼재 term + dot plot·heatmap·UpSet 시각화 + rrvgo 재적용)
- `docs/RRVGO_CLUSTERED_GO_FORMAT.md` — 두 Excel의 컬럼 스펙 문서
- `docs/plan_cross_condition_go.md` — Cross-Condition 분석의 원 설계 문서(알고리즘 상세 설명)

---

## 1. 배경 및 목적

ATAC-DA의 `03_peak_annotation_go.R`는 DA peak → 최근접 유전자(ChIPseeker) → `enrichGO()`/
`enrichKEGG()` ORA를 수행하는데, RNA-seq 쪽이 겪었던 것과 동일한 문제(유의 GO term이 너무 많고
서로 의미적으로 중복됨)를 그대로 갖고 있다. 오히려 peak→gene 매핑 특성상(promoter/enhancer
경계가 모호하고 한 유전자에 여러 peak가 매핑될 수 있음) 중복/노이즈가 RNA-seq보다 더 심할 수
있어 이 요약 기법의 효용이 같거나 더 클 것으로 예상된다.

현재 ATAC-DA에는 term_cluster/rrvgo에 해당하는 기능이 전혀 없다(raw ORA만 수행). 추가로, 여러
pairwise 비교(시간 경과·용량 등)를 갖는 프로젝트가 다수라 "조건 간 공통/방향역전/조건특이 term"을
보는 Cross-Condition GO 비교도 term_cluster/rrvgo와 함께 이식 범위에 포함한다(§3C).

---

## 2. 기존 파이프라인 접점 — RNA-seq 대비 동일한 점 / 다른 점

### 거의 동일한 점 (이식이 쉬운 이유)

| 항목 | RNA-Seq_DE_GO_analysis | ATAC-DA |
|---|---|---|
| GO 결과 파일명 | `go_enrichment_{geneset}_{ont}.csv` | `go_enrichment_{gs_name}_{ont}.csv` (**동일 패턴**) |
| KEGG 결과 파일명 | `kegg_enrichment_{geneset}.csv` | `kegg_enrichment_{gs_name}.csv` (**동일 패턴**) |
| gene set 이름 | `total`/`up`/`down` | `total`/`up`/`down` (**동일**, config `enrichment.gene_lists`) |
| ontology | `BP`/`CC`/`MF` | `BP`/`CC`/`MF` (**동일**, config `enrichment.go_ontologies`) |
| species/organism_db 설정 | `config$databases[[species]]$organism_db` | **동일한 키 구조** (human/mouse 둘 다 이미 있음) |
| 순서 보장 flag | `.enrichment_done.flag` | **동일한 이름의 flag 존재** (Snakefile `peak_annotation_go` rule output) |
| enrichGO 호출 방식 | `clusterProfiler::enrichGO()` | 동일 |
| 실행 CLI 패턴 | `Rscript 03_enrichment_analysis.R --config ... --geneset ... --ontology ...` (task별 개별 호출) | `Rscript 03_peak_annotation_go.R <config> <compare> <base> <output_dir>` (한 번 호출에 gene_lists×ontology 전체 루프) — **ts/coexpr(11_run_group_enrichment.R)와 같은 "한 스크립트가 전체 루프" 스타일** |

### 다르고 주의해야 할 점

1. **`enrichGO()`/`enrichKEGG()` 호출 시 이미 `pvalueCutoff`/`qvalueCutoff`를 실제 컷오프(0.05/0.25)로
   넘긴다** (`03_peak_annotation_go.R` 283~304행). RNA-seq는 반대로 `pvalueCutoff=1.0, qvalueCutoff=1.0`으로
   호출해서 "테스트된 term 전체"를 CSV에 저장하고, term_cluster/rrvgo/cross_condition 등 **각 소비자가 자기
   cutoff로 나중에 필터링**하는 구조다. ATAC은 지금 저장 시점에 이미 걸러져 있어서:
   - term_cluster/rrvgo의 기본 cutoff(FDR<0.05, FE>2.0)가 저장 시 cutoff(qvalue<0.25)보다 엄격하면 문제없이
     동작한다(이미 필터링된 부분집합을 다시 필터링하는 것뿐).
   - 다만 **향후 다른 qvalue_cutoff로 term_cluster/rrvgo를 실험해보고 싶을 때 원본이 없어서 재실행이 필요**하다.
   - **권장**: `03_peak_annotation_go.R`의 `enrichGO()`/`enrichKEGG()` 호출을 RNA-seq와 동일하게
     `pvalueCutoff = 1.0, qvalueCutoff = 1.0`으로 바꾸고, "보고용 필터링"(현재 min_count, dotplot 표시 등)은
     그대로 유지하되 CSV 저장 자체는 전체를 저장하도록 리팩터링하는 것을 1차 과제로 포함할지 검토.
     (독립적으로 진행 가능한 선행 작업이며, 이번 term_cluster/rrvgo 이식과 별개로도 가치 있음)

2. **`enrichGO(..., readable = TRUE)`** — ATAC은 이미 `readable=TRUE`로 호출해서 결과의 `geneID` 컬럼이
   **Entrez ID가 아니라 이미 gene SYMBOL**이다. RNA-seq는 `readable=FALSE`로 Entrez ID를 유지하고
   `05b`/`05d`가 별도로 `convert_entrez_column_to_symbols()`(mapIds 기반)를 호출해 symbol로 바꾼다.
   **이식 시 이 심볼 변환 단계를 통째로 생략**해야 한다(이미 심볼이므로 다시 mapIds에 넣으면 안 됨 —
   symbol을 다시 ENTREZID keytype으로 조회하면 실패하거나 잘못된 결과가 나옴).

3. **min_gene_count 필터가 이미 저장 시점에 적용됨**(`Count >= min_count`, 기본 2) — RNA-seq는 이 필터를
   저장 시점에 걸지 않는다(참고만 하면 됨, 동작에 지장 없음).

4. **KEGG는 term_cluster/rrvgo 대상에서 제외**(RNA-seq와 동일한 정책 유지 권장) — term 수가 적고
   큐레이션이 잘 되어 있어 축약 실익이 낮다는 판단이 RNA-seq와 동일하게 적용됨.

---

## 3. 이식 대상 및 산출물

### A. Jaccard 기반 Term Clustering

**추가 위치**: `03_peak_annotation_go.R`의 GO enrichment 루프 뒤에 블록 추가(RNA-seq
`03_enrichment_analysis.R`의 term_cluster 블록을 그대로 이식, geneID 심볼 변환 로직만 제거).

**산출물** (pair 폴더 안):
- `go_termcluster_{gs_name}_{ont}.csv` — cluster 배정 (ID, Description, GeneRatio, BgRatio,
  FoldEnrichment, pvalue, p.adjust, qvalue, Count, geneID, cluster)
- `go_termcluster_{gs_name}_{ont}.png` — treeplot 시각화 (best-effort, 실패해도 CSV는 유지)

**신규 스크립트**: `03b_generate_clustered_go_table.R` (RNA-seq 버전 그대로 복사 후 symbol 변환
로직만 제거 — `geneID`가 이미 symbol이므로 `d$geneSymbol <- d$geneID`로 대체)
→ 산출물: `final_go_clustered_results.xlsx` (Gene Set × Ontology 시트, `cluster_id` 컬럼,
`docs/RRVGO_CLUSTERED_GO_FORMAT.md` 스펙과 동일 계약 유지 권장)

**config 추가** (`enrichment.term_cluster`, RNA-seq template과 동일 키):
```yaml
enrichment:
  term_cluster:
    enabled: true
    fdr_cutoff: 0.05
    fold_enrichment_cutoff: 2.0
    similarity_cutoff: 0.7
    n_clusters: 5
    hclust_method: average
    show_top_n: 30
```

### B. rrvgo 의미론적 축약

**추가 위치**: 위와 같은 스크립트에 이어서(같은 블록, RNA-seq `03`의 rrvgo 블록 그대로 이식 —
symbol 변환 불필요 이슈는 이쪽엔 해당 없음, rrvgo는 GO ID만 사용).

**산출물**:
- `go_rrvgo_{gs_name}_{ont}.csv` (go/cluster/parent/score/size/term/parentTerm/...)
- `go_rrvgo_scatter_{gs_name}_{ont}.png`, `go_rrvgo_treemap_{gs_name}_{ont}.png`

**신규 스크립트**: `03d_generate_rrvgo_clustered_go_table.R` (RNA-seq 버전 그대로, symbol 변환만
`d$geneSymbol <- d$geneID`로 대체 — 이쪽도 join 대상인 `go_enrichment_*.csv`의 geneID가 이미 symbol)

**config 추가** (`enrichment.rrvgo`, RNA-seq template과 동일 키):
```yaml
enrichment:
  rrvgo:
    enabled: true
    fdr_cutoff: 0.05
    fold_enrichment_cutoff: 2.0
    method: Rel
    threshold: 0.7
    score_by: fdr
```

### C. Cross-Condition GO 비교

**적용 대상 확인**: 이 저장소의 프로젝트 config를 확인해보니, pairwise 비교가 3개 이상이거나
자연스러운 acute/chronic류 2분할이 이미 존재하는 프로젝트가 여럿 있다 — 오히려 RNA-seq
쪽 자매 프로젝트(같은 실험의 RNA-seq 버전)와 **조건 구성이 그대로 대응**된다:

| ATAC 프로젝트 | 조건 수 | RNA-seq 대응 프로젝트 | 추천 `groups` |
|---|---|---|---|
| `config_2025-12-hiy-mouse-atac.yaml` | 4 (Acute_1D/3D, Chronic_24H/48H vs Control) | `2025-12-hiy-mouse-rna` | `acute: [Acute_1D_vs_Control, Acute_3D_vs_Control]`, `chronic: [Chronic_24H_vs_Control, Chronic_48H_vs_Control]` |
| `config_2025-09-hiy-human-atac.yaml` | 4 (동일 패턴) | `2025-09-hiy-human-rna` | 위와 동일 (조건명 그대로) |
| `config_2026-04-pym-mouse-atac.yaml` | 3 (GABA/H2O2_1uM/H2O2_10uM vs Veh) | `2026-04-pym-mouse-rna` | groups 없이 공통 term 분석만 (RNA-seq에서와 동일 판단 — 자연스러운 2분할 없음) |
| `config_2026-04-ben-mouse-atac.yaml` | 5 (3H/6H/1D/2D/3D vs CONTROL) | `2026-05-ben-mouse-rna` | `early: [3H_vs_CONTROL, 6H_vs_CONTROL]`, `late: [1D_vs_CONTROL, 2D_vs_CONTROL, 3D_vs_CONTROL]` |
| `config_2026-06-jjh-mouse-atac.yaml` | 3 (10min/1H/4H vs Ctrl) | (RNA-seq 대응 없음) | groups 없이 공통 term만, 또는 early=[10min,1H]/late=[4H] 시도 |
| `config_2026-08-kty-human-atac.yaml` | **1** (Axl_ICD vs mock) | — | **적용 대상 아님** (cross_condition은 조건 2개 이상 필요) |

RNA-seq 쪽에서 이미 이 정확한 실험 설계로 cross_condition을 돌려본 결과(방향역전 term의 낮은
gene Jaccard, hiy-mouse의 DOWN 쪽 압도적 우세 등)가 있으니, ATAC 결과와 **RNA-seq 결과를
나란히 비교하는 것 자체가 의미 있는 후속 분석**이 될 수 있다(크로마틴 접근성 변화와 발현 변화가
같은 방향/시점에서 일어나는지).

**신규 스크립트**: `13_run_cross_condition_comparison.R` (RNA-seq 버전 기반, 아래만 조정)
- `load_condition_direction()`이 읽는 파일 경로는 동일(`pairwise/{condition}/go_enrichment_{direction}_{ont}.csv`,
  KEGG는 `kegg_enrichment_{direction}.csv`) — **경로 패턴 변경 불필요**
- `convert_entrez_to_symbols()` 호출부 전부 제거(§2의 readable=TRUE 이슈와 동일 — geneID가 이미 symbol)
- 나머지(공통 term A/방향역전 B/조건특이 C/혼재 D, dot plot/heatmap 이산화 색상, UpSet, semantic
  filtering, source data CSV export)는 **RNA-seq 버전과 100% 동일 로직**

**산출물** (RNA-seq와 동일한 파일명 패턴, `{output_dir}/cross_condition/` 아래):
- `common_{up|down}_{loose|strict}_{ont}.csv` (+ `_rrvgo_{ont}.csv` semantic 버전)
- `flip_*_{ont}.csv`, `exclusive_*_{ont}.csv`, `mixed_*_{ont}.csv`, `gene_overlap_summary_{ont}.csv`
- `cross_condition_dotplot[_semantic|_mixed]_{ont}.png`, `cross_condition_heatmap[_semantic|_mixed]_{ont}.png`
- `cross_condition_plot_data[_semantic|_mixed]_{ont}.csv` (그림 재현용 source data)
- `upset_{UP|DOWN}_{ont}.png` + `upset_membership_{UP|DOWN}_{ont}.csv`
- `condition_count_log.txt` (Snakemake 고정 output으로 사용, §4 참고)

**config 추가** (`enrichment.cross_condition`, RNA-seq template과 동일 키 — 프로젝트별로 위 표의
`groups`만 채워 넣으면 됨):
```yaml
enrichment:
  cross_condition:
    enabled: true
    go_ontologies: [BP, KEGG]
    fdr_cutoff: 0.05
    fold_enrichment_cutoff: 2.0
    min_conditions_common: null   # null이면 round(조건 수 * 0.75)
    sparsity_warn_threshold: 20
    gene_overlap_jaccard_warn: 0.3
    groups:
      acute: [Acute_1D_vs_Control, Acute_3D_vs_Control]
      chronic: [Chronic_24H_vs_Control, Chronic_48H_vs_Control]
    flips:
      - [acute, chronic, UP]
      - [acute, chronic, DOWN]
    exclusives:
      - label: acute_only_up
        target: [Acute_1D_vs_Control, Acute_3D_vs_Control]
        absent: [Chronic_24H_vs_Control, Chronic_48H_vs_Control]
        direction: UP
      - label: chronic_only_up
        target: [Chronic_24H_vs_Control, Chronic_48H_vs_Control]
        absent: [Acute_1D_vs_Control, Acute_3D_vs_Control]
        direction: UP
    visualization:
      enabled: true
      dotplot_max_terms: 60
      cluster_terms: true
      cluster_method: average
    semantic_filtering:
      enabled: true
      method: null
      threshold: null
```

**추가 의존성**: `r-ggupset` (UpSet plot), `r-pheatmap`(이미 있음) — `r-ggupset`만 §5에 추가 필요.

### D. 기존 timecourse/multi_comparison GO 결과에도 term_cluster/rrvgo 적용

ATAC-DA에는 이미 `10_timecourse_analysis.R`(K-means 기반 시간축 peak cluster)와
`09_peak_overlap.R`(pairwise 비교 간 UpSet/Venn overlap group)이 있고, **둘 다 그룹별로
`go_enrichment/`에 GO 결과를 이미 저장하고 있다.** RNA-seq의 `11_run_group_enrichment.R`이
time_series/coexpression_modules의 그룹별(cluster/module) GO 결과에 term_cluster/rrvgo를
적용한 것과 정확히 같은 확장을 여기 두 스크립트에도 적용한다.

**RNA-seq 대비 파일명/구조 차이 (이식 시 조정 필요)**:

| 항목 | RNA-seq `11_run_group_enrichment.R` | ATAC `10_timecourse_analysis.R` | ATAC `09_peak_overlap.R` |
|---|---|---|---|
| GO 결과 파일명 | `go_enrichment_{cluster1..k,module1..k,all}_{BP\|CC\|MF}.csv` | `go_enrichment/cluster_{k}_{ont}.csv` | `go_enrichment/group_{safe_pat}_{ont}.csv` |
| ontology | BP/CC/MF 리스트 순회 | **단일 ontology**(`config$timecourse$go_ontology`, 리스트 아님) | **단일 ontology**(동일) |
| KEGG | 있음 | 없음 | 없음 |
| "전체 합산"(TOTAL) 그룹 | `gene_lists[["all"]]`로 존재 | **없음** (cluster별만) | **없음** (overlap group별만) |
| `readable=TRUE` (geneID=symbol) | 아니오(Entrez 유지) | **예** | **예** |
| enrichGO 호출 시 cutoff | 없음(1.0/1.0, 전체 저장) | `pvalueCutoff=0.05, qvalueCutoff=0.25` 하드코딩 | 동일하게 하드코딩 |

**작업 항목**:
1. 두 스크립트 각각의 GO enrichment 루프 뒤에 term_cluster(Jaccard)+rrvgo 블록 추가
   (symbol 변환 로직 제거는 §2와 동일하게 적용). 단일 ontology라 RNA-seq처럼 ontology
   루프를 돌 필요 없이 그 하나의 ont에 대해서만 수행하면 됨.
2. 그룹 순회 루프(`for (k in seq_len(n_clusters))`, `for (i in seq_len(nrow(overlap_df)))`)
   안에서 직접 term_cluster/rrvgo를 계산하거나, RNA-seq처럼 GO enrichment 루프가 끝난 뒤
   저장된 `go_enrichment/*.csv`를 다시 읽어 별도 단계로 처리해도 무방(둘 다 `03`/`11`에서
   실제로 쓰인 패턴).
3. 집계 스크립트 신설(각각 별도 파일 권장, 05b/05d를 그대로 복붙하지 말고 파일명 패턴만
   교체): `10b_generate_clustered_go_table.R`/`10d_generate_rrvgo_clustered_go_table.R`
   (timecourse), `09b_generate_clustered_go_table.R`/`09d_generate_rrvgo_clustered_go_table.R`
   (overlap) — 산출물은 각각 `timecourse/final_go_clustered_results.xlsx` /
   `timecourse/final_go_rrvgo_clustered_results.xlsx`, `multi_comparison/final_go_clustered_results.xlsx` /
   `multi_comparison/final_go_rrvgo_clustered_results.xlsx`.
4. (선택) 세 곳(03/10/09)에 term_cluster/rrvgo 코드가 그대로 3벌 중복되므로, `src/utils/`에
   공용 함수로 뽑아 `source()`하는 리팩터링을 고려할 만함 — 다만 이번 계획서의 필수 범위는
   아니고, RNA-seq도 03과 11에 각각 인라인으로 둔 전례가 있어 중복 자체가 문제는 아님.
5. **config는 동일 키를 재사용** — `enrichment.term_cluster`/`enrichment.rrvgo`가 이미 §A/B에서
   추가되므로 timecourse/overlap 스크립트도 같은 config 섹션을 그대로 읽으면 됨(별도 config
   키 신설 불필요).

**Snakefile**: `timecourse_analysis`/`multi_comparison_overlap` rule 뒤에 각각
`generate_clustered_go_table_timecourse`/`generate_rrvgo_clustered_go_table_timecourse`,
`generate_clustered_go_table_overlap`/`generate_rrvgo_clustered_go_table_overlap` rule을
추가(§4의 pairwise용 rule과 동일 패턴, input이 `.timecourse_done.flag`/`.overlap_done.flag`인
점만 다름).

---

## 4. Snakefile 통합

RNA-seq의 `generate_clustered_go_table`/`generate_rrvgo_clustered_go_table` rule을 그대로
본떠서 ATAC-DA `Snakefile`에 추가:

```python
rule generate_clustered_go_table:
    input:
        script = "src/analysis/03b_generate_clustered_go_table.R",
        config_file = lambda wildcards: workflow.configfiles[0],
        enrichment_flag = "{out}/pairwise/{pair}/.enrichment_done.flag",
    output:
        excel = "{out}/pairwise/{pair}/final_go_clustered_results.xlsx"
    params:
        compare = lambda wc: wc.pair.split("_vs_")[0],
        base    = lambda wc: wc.pair.split("_vs_")[1],
        out_dir = "{out}/pairwise/{pair}",
    log:
        "{out}/logs/{pair}_clustered_go_table.log"
    shell:
        "Rscript {input.script} {input.config_file} {params.compare} {params.base} {params.out_dir} > {log} 2>&1"

rule generate_rrvgo_clustered_go_table:
    # 위와 동일한 패턴, 05d + final_go_rrvgo_clustered_results.xlsx

rule run_cross_condition_comparison:
    input:
        script = "src/analysis/13_run_cross_condition_comparison.R",
        config_file = lambda wildcards: workflow.configfiles[0],
        # 프로젝트의 모든 pairwise 비교가 끝난 뒤 딱 한 번 실행(pair 단위 wildcard 아님)
        enrichment_flags = expand("{{out}}/pairwise/{pair}/.enrichment_done.flag", pair=PAIRS),
    output:
        log_summary = "{out}/cross_condition/condition_count_log.txt"
    params:
        out_dir = "{out}/cross_condition",
        config  = lambda wildcards: workflow.configfiles[0],
    log:
        "{out}/logs/cross_condition_comparison.log"
    shell:
        "Rscript {input.script} {params.config} {params.out_dir} > {log} 2>&1"
```

`rule all`에는 RNA-seq와 동일하게 각 `enrichment.term_cluster.enabled`/`enrichment.rrvgo.enabled`
(기본 `true`)와 `enrichment.cross_condition.enabled`(기본 `false`, 옵트인 — §3C 표에서 조건이
2개 이상인 프로젝트에만 켬) 설정에 따라 조건부로 포함.

---

## 5. environment.yml 추가 의존성

현재 `atac-seq-da-analysis/environment.yml`에는 `bioconductor-clusterprofiler`,
`bioconductor-enrichplot`, `r-pheatmap`은 이미 있음. 아래를 추가해야 함(RNA-seq
`environment.yml` 참고):

```yaml
  - bioconductor-rrvgo
  - bioconductor-gosemsim
  - bioconductor-ggtree       # treeplot() 렌더링에 필요
  - bioconductor-hdo.db       # enrichplot 의미 유사도 계산 의존성
  - bioconductor-go.db
  - r-igraph
  - r-ggraph
  - r-shadowtext              # treeplot 라벨 렌더링
  - r-ggupset                 # Cross-Condition UpSet plot (§3C)
```

---

## 6. 검증 절차 (권장 순서)

1. `bioconductor-rrvgo` 등 위 의존성을 conda env에 설치 (`conda install -n <env> -c bioconda -c conda-forge ...`)
2. 이미 완료된 프로젝트 하나로 스크립트 단위 테스트 — 예: `output/2026-04-ben-mouse-atac/pairwise/{pair}/`
   (이미 `go_enrichment_*.csv`가 존재하므로 `03_peak_annotation_go.R` 전체를 다시 안 돌려도, 이식한
   term_cluster/rrvgo 블록만 별도 스크립트로 분리해서 기존 CSV를 바로 읽게 만들면 더 빠르게 검증 가능
   — RNA-seq도 초반에 이 방식으로 실데이터 먼저 검증 후 backfill했음)
3. `05b`/`05d` 신규 스크립트를 기존 완료 프로젝트에 직접 호출해서 xlsx 산출물 확인
4. `13_run_cross_condition_comparison.R`은 §3C 표에서 조건이 이미 여러 개인 프로젝트
   (`2025-ljh-hiy-mouse`, `2025-09-hiy-human-atac`, `2026-pym-mouse`, `2026-ben-mouse`,
   `2026-06-jjh-mouse-atac`)로 바로 실데이터 검증 가능 — `2026-08-kty-human-atac`은 조건 1개라 제외
5. §3D(timecourse/overlap)는 이미 `timecourse/go_enrichment/`, `multi_comparison/go_enrichment/`
   산출물이 있는 `2026-04-ben-mouse-atac`, `2026-06-jjh-mouse-atac` 등으로 바로 검증 가능
6. Snakefile rule 연동 후 dry-run(`snakemake -n`)으로 DAG 확인
7. 기존 완료 프로젝트들에 대해 새 output만 타겟팅하는 저비용 백필 진행(전체 파이프라인 재실행 아님 —
   `.enrichment_done.flag`/`.timecourse_done.flag`/`.overlap_done.flag`만 있으면 됨)

---

## 7. Phase 구분 및 체크리스트

- [x] **Phase 0 (완료, 2026-08-26)**: `03_peak_annotation_go.R`의 `enrichGO()`/`enrichKEGG()`를
      `pvalueCutoff=1.0, qvalueCutoff=1.0`으로 변경. 위 "Phase 0 구현 중 발견 사항" 참고 —
      실측 결과 이 변경은 CSV 내용에 영향 없음(clusterProfiler 4.10.0에서 cutoff가 애초에
      `@result`를 필터링하지 않았음, 기존 CSV가 이미 raw 전체였음이 확인됨 → **CSV 백필 불필요**).
      대신 dotplot 표시용 유의성 필터를 `03`에 명시적으로 추가했고, 같은 잘못된 전제 위에 있던
      `04_go_barplots.R`/`06_generate_da_table.R`/`07_generate_summary_report.R`에도 유의성
      필터를 추가(`06`/`07`은 실질적 버그 수정). `2026-04-ben-mouse-atac/1D_vs_CONTROL`로 03/06
      재실행 검증 완료(TOTAL_BP 시트가 8683→4144개 유의미 term으로 정정됨).
- [x] **Phase 1 (완료, 2026-08-26)**: Jaccard term_cluster 이식 — `03_peak_annotation_go.R`에
      term_cluster 블록 추가, `03b_generate_clustered_go_table.R` 신설(symbol 변환 로직 제거),
      `configs/template/config.yml`에 `enrichment.term_cluster` 추가, `environment.yml`에
      `bioconductor-ggtree`/`r-shadowtext` 추가(둘 다 이미 설치돼 있었음 — 재현성 위해 명시).
      `2026-04-ben-mouse-atac/1D_vs_CONTROL`로 03/03b 재실행 검증: `go_termcluster_*.csv` 6개
      (UP/DOWN × BP/CC/MF) 정상 생성, `final_go_clustered_results.xlsx` 6시트·867 클러스터,
      `cluster_id` 파일 전체 유일성 확인(867/867 unique). treeplot PNG 생성 시 `Invalid edge
      matrix for <phylo>` 경고가 종종 뜨지만 ggtree가 tbl_df fallback으로 처리해 PNG는 정상
      저장됨(CSV/Excel에는 영향 없음, best-effort 설계 의도대로 동작).
- [x] **Phase 2 (완료, 2026-08-26)**: rrvgo 이식 — `03_peak_annotation_go.R`에 rrvgo 블록 추가,
      `03d_generate_rrvgo_clustered_go_table.R` 신설, `configs/template/config.yml`에
      `enrichment.rrvgo` 추가, `environment.yml`에 rrvgo/gosemsim/hdo.db/go.db/igraph/ggraph
      추가(rrvgo만 실제 신규 설치 필요했음 — `conda install -n atac-seq-da-analysis -c bioconda
      -c conda-forge bioconductor-rrvgo` 완료, 나머지는 이미 설치돼 있었음).
      `2026-04-ben-mouse-atac/1D_vs_CONTROL`로 03/03d 재실행 검증: `go_rrvgo_*.csv`/scatter/treemap
      png 6세트 정상 생성(예: UP_BP 2139→135 parent groups), `final_go_rrvgo_clustered_results.xlsx`
      6시트·326클러스터·`cluster_id` 전역 유일성 확인, `Representative Term`/`Algorithm` 컬럼도
      스펙대로 채워짐.
- [x] **Phase 3 (완료, 2026-08-26)**: Cross-Condition GO 비교 이식 — `13_run_cross_condition_comparison.R`
      신설(symbol 변환 로직 제거, `here`/CMG-SeqViewer parquet export(Phase 6 원본의 `export_seqviewer`
      블록)는 §3C 계획 범위에 없어 의도적으로 생략 — 필요해지면 별도 요청으로 추가), `environment.yml`에
      `r-ggupset` 추가(신규 설치 완료), `configs/template/config.yml`에 `enrichment.cross_condition`
      추가(기본 `enabled: false`, 예시 groups/flips/exclusives 주석), §3C 표의 5개 프로젝트 config에
      실제 `cross_condition` 섹션 작성 완료(`2025-ljh-hiy-mouse`/`2025-09-hiy-human-atac`: acute/chronic
      groups+flips+exclusives, `2026-ben-mouse`: early/late groups+flips+exclusives, `2026-pym-mouse`/
      `2026-06-jjh-mouse-atac`: groups 없이 공통 term만). 실데이터 검증 3건 모두 통과:
      `2026-04-ben-mouse-atac`(groups+flip+exclusive+mixed 전체 경로, 14시트 Excel, rrvgo 재적용까지 정상),
      `2026-04-pym-mouse-atac`(유의 term 0개 — "No Results" placeholder 경로 검증),
      `2026-06-jjh-mouse-atac`(groups 없음이지만 실제 공통 term 존재 — "No groups configured" 로그 후
      common/rrvgo/시각화 정상 진행, 10시트 Excel). 알려진 엣지 케이스 1건 발견: `mixed_late`처럼 후보
      term이 매우 많을 때(예: 1766개) heatmap PNG 높이가 cairo 최대 surface 크기(약 32767px)를 넘으면
      `png()` 디바이스 생성이 실패함 — RNA-seq 원본과 동일한 수식이라 이식으로 인한 새 결함은 아니고,
      기존 tryCatch(best-effort) 설계대로 해당 PNG 1개만 건너뛰고 CSV/dotplot/나머지는 정상 저장됨
      (수정하지 않고 기록만 남김).
- [x] **Phase 4 (완료, 2026-08-26)**: 기존 `10_timecourse_analysis.R`/`09_peak_overlap.R`의
      그룹별 GO 결과에도 term_cluster/rrvgo 적용(§3D) — 두 스크립트에 `apply_term_cluster_rrvgo()`
      헬퍼 함수(03의 인라인 블록을 함수화 — up/down 게이트 없이 매 cluster/overlap-group에
      적용, 단일 ontology라 ontology 루프 없음) 추가, `10b`/`10d`/`09b`/`09d` 집계 스크립트
      신설(파일명이 cluster 개수·overlap 패턴 이름에 따라 동적으로 정해져 config 대신 glob으로
      실제 생성된 `go_termcluster_*`/`go_rrvgo_*` 파일을 찾아 순회). `09_peak_overlap.R`은
      기존에 `run_go_for_group()`이 `as.data.frame(res)`를 반환해 S4 enrichResult 정보가
      소실되던 걸 `res`(S4 객체) 반환으로 바꿔 term_cluster/rrvgo가 필요한 `@result` 클로닝을
      할 수 있게 함(CSV 저장 시점에 `as.data.frame()` 적용으로 이동, 동작 결과는 동일).
      `2026-04-ben-mouse-atac`으로 10/10b/10d + 09/09b/09d 전체 실행 검증: timecourse 2개 cluster
      모두 term_cluster(1247/964 유의 term → 910/696 클러스터)+rrvgo(111/95 parent groups)
      정상 생성, `final_go_clustered_results.xlsx`(2시트·452클러스터)/`final_go_rrvgo_clustered_results.xlsx`
      (2시트·185클러스터) 정상 저장; multi_comparison 9개 overlap 그룹 전부 term_cluster/rrvgo
      정상 생성, 두 집계 xlsx(9시트·1398클러스터 / 9시트·534클러스터) 정상 저장.
- [x] **Phase 5 (완료, 2026-08-26)**: Snakefile 통합 — `TERM_CLUSTER_ENABLED`/`RRVGO_ENABLED`/
      `CROSS_CONDITION_ENABLED` 파생 변수 추가, §3A/B용 `generate_clustered_go_table`/
      `generate_rrvgo_clustered_go_table`(pair당), §3C용 `run_cross_condition_comparison`
      (모든 pair의 `.enrichment_done.flag` 의존, pair 단위 아님), §3D용 timecourse/overlap
      전용 4개 rule(`generate_clustered_go_table_timecourse`/`_rrvgo_`, `_overlap`/`_rrvgo_`)
      추가, `rule all`과 `upload_to_gdrive`(공유 산출물 업로드 전 모두 기다려야 하는 기존 관행)
      양쪽에 조건부 포함. `snakemake --cores 1 -n` dry-run 2건으로 검증: `2026-04-ben-mouse-atac`
      (term_cluster/rrvgo/cross_condition/timecourse/overlap 전부 활성 — 이미 이번 세션에서
      수동 생성해둔 산출물은 최신으로 인식해 재실행 대상에서 제외되고, 아직 없는 4개 pair의
      `final_go_clustered_results.xlsx`만 정확히 스케줄됨), `2026-08-kty-human-atac`(조건 1개 —
      `run_cross_condition_comparison`이 job 목록에서 완전히 빠짐, term_cluster/rrvgo만 스케줄).
- [x] **Phase 6 (완료, 2026-08-26)**: 기존 완료 프로젝트 6개(config 있는 전부 — `2025-12-hiy-mouse-atac`,
      `2026-06-jjh-mouse-atac`, `2026-08-kty-human-atac`, `2026-04-ben-mouse-atac`, `2025-09-hiy-human-atac`,
      `2026-04-pym-mouse-atac`) 백필 완료. `output/2026-04-pym-mouse-atac-fc1`은 대응하는 config 파일이
      없어 범위 제외. Snakemake `--forcerun peak_annotation_go [multi_comparison_overlap]
      [timecourse_analysis]`로 명시적 파일 타겟만 지정해서 실행(`upload_to_gdrive`는 모든 config가
      `run_upload: true`라 기본 `all` 타겟을 쓰면 자동으로 Google Drive에 재업로드되므로 의도적으로
      제외 — 업로드는 사용자 확인 후 별도 진행 예정). term_cluster/rrvgo는 모든 프로젝트,
      cross_condition은 `2026-08-kty-human-atac`(조건 1개) 제외 나머지 5개, Phase 0에서 보류했던
      `final_go_result.xlsx`/`summary_report.html` 유의성 필터 버그 수정도 이 백필로 함께 적용됨
      (peak_annotation_go 재실행이 `.enrichment_done.flag`를 갱신해 자연히 cascade됨).
      **실행 중 발견한 문제**: `2025-12-hiy-mouse-atac`/`2025-09-hiy-human-atac`의
      `output/.../pairwise/`에 현재 config의 `pairwise_comparisons`에 없는 leftover 디렉토리
      (`Chronic_100uM_vs_Control`, `Chronic_200uM_vs_Control` — metadata에 실제로 없는 조건,
      예전 네이밍 방식의 잔재)가 남아 있었음. 최초 백필 스크립트가 `ls pairwise/`로 pair 목록을
      뽑는 바람에 이 무효 pair까지 타겟에 넣어 `run_pairwise_da`가 DESeq2 design 오류로 실패
      (해당 2개 project만 부분 실패, exit 1). config의 `da_analysis.pairwise_comparisons`에서
      직접 pair를 도출하도록 고쳐 두 프로젝트만 재실행해서 완전히 정리함. 최종 검증: 6개 프로젝트
      전체의 모든 유효 pair에 `final_go_clustered_results.xlsx`/`final_go_rrvgo_clustered_results.xlsx`/
      `final_go_result.xlsx` 존재 확인, overlap/timecourse 대상 프로젝트 전부 해당 xlsx 확인,
      cross_condition 대상 5개 프로젝트 전부 `condition_count_log.txt` 확인, `final_go_result.xlsx`
      유의성 필터 실측 재확인(예: hiy-human Acute_1D TOTAL_BP 972/8293).
- [ ] (선택) **Phase 7**: RNA-seq 쪽 동일 실험(hiy-mouse/human, pym, ben)의 cross_condition 결과와
      ATAC 결과를 나란히 비교하는 후속 분석 — 크로마틴 접근성 변화와 발현 변화의 일치/불일치 여부
      확인. 이번 계획서 범위 밖이며 필요 시 별도 계획서로 분리 권장.
