# ATAC-DA Cross-Dataset(프로젝트 간) 비교 계획서

> 본 문서는 `plan_go_term_clustering.md`(GO 클러스터링/rrvgo/cross-condition)와
> `plan_masigpro_degpatterns_upgrade.md`(omnibus/maSigPro/degPatterns)와는 별개의,
> 세 번째 계획 문서다. 앞의 두 계획서가 다루는 것은 **한 프로젝트 안의 여러 조건**
> 비교였다면(같은 peakset 공유), 이 문서는 **서로 다른 프로젝트(데이터셋) 2개 이상**을
> 비교하는 것을 다룬다 — peak_id/좌표가 데이터셋마다 독립적이고 genome build/종까지
> 다를 수 있어(예: `2025-12-hiy-mouse-atac`=mm39, `2025-09-hiy-human-atac`=hg38)
> 접근 방식이 근본적으로 다르다.

## 0. 배경 및 확정된 범위

사용자 요청(구체 예시: `hiy-mouse-atac` vs `hiy-human-atac`, 각각 Acute_1D/3D,
Chronic_24H/48H vs Control 구조):

- **A. Acute/Chronic 시계열(TS)**: 이미 완료됨(`plan_masigpro_degpatterns_upgrade.md`
  Phase 6a) — `timecourse.masigpro.variants`로 두 프로젝트 모두 acute/chronic 각각
  독립 실행 검증 끝남. **재사용만 하면 됨, 이 문서의 작업 범위 아님.**
- **B. Control/Acute_1D/Chronic_24H 3조건만 묶은 coexpression(degPatterns)**: 기존
  Phase 6b에서 5조건 전체로 돌린 버전은 이미 있음(그대로 유지) — **여기에 3조건만
  포함하는 별도 variant를 추가**(사용자 확정: "추가, 병행"). `09c_run_coaccessibility_modules.R`이
  이미 `include_groups`를 지원하므로, `10c_run_masigpro_timeseries.R`에 이미 구현한
  `variants` 패턴을 그대로 이식하면 된다.
- **C. Cross-species pair별 비교**: mouse/human 4개 대응 pair
  (Acute_1D/Acute_3D/Chronic_24H/Chronic_48H each vs Control) **전부**(사용자 확정)를
  GO term 수준에서 비교. 좌표/유전자 ID는 종마다 다르지만 **GO ID는 종 공용 온톨로지**라
  ortholog 매핑 없이 직접 비교 가능 — `13_run_cross_condition_comparison.R`의
  common/flip/exclusive 로직을 "조건"이 아니라 "데이터셋(종)"을 축으로 재사용하고,
  pair별 직접 산점도(mouse vs human의 signed -log10FDR)를 추가로 그린다.
- **D. 기본 ATAC 결과 비교**: DA peak 수(up/down) 비교 막대그래프, peak annotation
  (genomic feature) 비율 비교 + 카이제곱 검정. genome build/종과 무관하게 항상 가능.

B/C/D는 지금까지 이 저장소에 없던 **"cross-project" 비교**라는 새로운 축이다.
기존 Snakefile은 프로젝트 1개의 `configfile`에 묶여 있는 구조라(전역 `config`
변수가 단일 프로젝트를 가리킴), 이 문서의 신규 스크립트들은 **Snakemake 룰
체인에 엮지 않고 독립 실행되는 스크립트**로 설계한다(여러 config 경로를 인자로
직접 받음) — 이미 완료된 프로젝트 2개 이상을 사후에 비교하는 메타분석 성격이라
파이프라인 각 프로젝트의 `rule all`에 억지로 끼워 넣을 이유가 없다.

---

## 1. B. Coexpression 3조건 variant 추가

### 대상 스크립트: `09c_run_coaccessibility_modules.R` 수정

`10c_run_masigpro_timeseries.R`에 이미 구현된 `variants`(전체 파이프라인을
`include_groups`로 서브셋한 뒤 `label` 하위 디렉토리에 독립 실행) 패턴을 그대로
이식한다. 현재 `09c`는 단일 실행만 지원하므로 본문 전체를 `for (variant in variants)`
루프로 감싼다(스크립트 구조는 `10c`와 거의 동일하게 이미 한 번 해본 리팩터링).

**config 변경** (`peak_overlap.coaccessibility_modules` 하위, 기존과 병존):
```yaml
peak_overlap:
  coaccessibility_modules:
    enabled: true
    padj_cutoff: 1.0e-6
    min_peaks: 10
    max_peaks: 5000
    min_cluster_size: 5
    include_groups: null   # variants 미설정 시에만 사용(하위 호환)
    variants:               # 설정되면 include_groups 대신 이걸 사용
      - label: "acute1d_chronic24h"
        include_groups: ["Control", "Acute_1D", "Chronic_24H"]
```

`2025-12-hiy-mouse-atac`/`2025-09-hiy-human-atac` 둘 다에 위 `variants` 추가.
출력: `coexpression_modules/acute1d_chronic24h/coaccessibility_module_assignments.csv`
등(기존 전체 5조건 버전은 `coexpression_modules/` 바로 아래에 그대로 유지).

---

## 2. C. Cross-Species GO Term 비교

### 신규 스크립트: `src/analysis/20_run_cross_species_go_comparison.R`

`13_run_cross_condition_comparison.R`을 기반으로 하되 핵심 차이:
- 원본은 **한 프로젝트**의 `project_dir`가 고정이고 "조건"만 여러 개
  (`pairwise/{condition}/go_enrichment_*.csv`). 이 스크립트는 **여러 프로젝트**의
  `project_dir`가 다르므로, "조건" 대신 `(dataset_label, project_dir, pair)` 3-tuple
  목록을 받는다 — `load_condition_direction()`의 경로 생성 부분만 이렇게 바뀌고
  나머지(A. common/flip/exclusive/mixed, rrvgo 재적용, dot plot/heatmap/UpSet)는
  `13`과 거의 동일 로직을 재사용.
- `groups`는 정확히 `{mouse: [mouse_Acute_1D, mouse_Acute_3D, mouse_Chronic_24H, mouse_Chronic_48H],
  human: [human_Acute_1D, ...]}`로 고정(종 자체가 "그룹") — 즉 "공통(common)"은
  "두 종 모두에서 유의", "flip"은 "한 종에서는 UP인데 다른 종에서는 DOWN".
- **신규 시각화** (13에는 없음): pair별 직접 산점도 — 각 pair(Acute_1D 등)마다
  mouse의 signed -log10(FDR) vs human의 signed -log10(FDR)을 GO term 단위로 산점도에
  놓고, 대각선 근처(같은 방향)와 벗어난 점(반대 방향/종특이)을 색으로 구분. 이게
  "각 pair에서 비교"라는 요청에 가장 직접적으로 답하는 그림이라 common/flip 표보다
  이 산점도가 핵심 산출물이 된다.

**신규 config**: 프로젝트 config를 확장하지 않고 별도 파일
`configs/cross_dataset_hiy-mouse-vs-human.yaml`:
```yaml
output_dir: "output/cross_species_hiy-mouse-vs-human"
datasets:
  - label: "mouse"
    config: "configs/config_2025-12-hiy-mouse-atac.yaml"
  - label: "human"
    config: "configs/config_2025-09-hiy-human-atac.yaml"
pairs:
  - "Acute_1D_vs_Control"
  - "Acute_3D_vs_Control"
  - "Chronic_24H_vs_Control"
  - "Chronic_48H_vs_Control"
go_ontologies: [BP, KEGG]
fdr_cutoff: 0.05
fold_enrichment_cutoff: 2.0
semantic_filtering:
  enabled: true
```

**Usage**: `Rscript src/analysis/20_run_cross_species_go_comparison.R
configs/cross_dataset_hiy-mouse-vs-human.yaml`(단일 인자, 프로젝트 config들은
파일 안에서 참조).

**산출물** (`output_dir` 아래): `common_{up|down}_{loose|strict}_{ont}.csv`,
`flip_*_{ont}.csv`(mouse→human 방향역전), `pair_scatter_{pair}_{ont}.png`
(신규, pair별 직접 산점도) + `pair_scatter_data_{pair}_{ont}.csv`(source data),
기존 `13`과 동일한 dot plot/heatmap/UpSet.

---

## 3. D. 기본 ATAC 결과 비교

### 신규 스크립트 1: `src/analysis/21_compare_da_counts.R`

각 데이터셋의 매칭 pair에서 `final_da_results.csv`를 읽어
`classify_da_peaks()`(기존 `load_data.R` 유틸 재사용)로 up/down 개수를 센 뒤,
데이터셋 × pair 그룹 막대그래프. 통계 검정은 불필요(카운트 비교는 기술 통계).

### 신규 스크립트 2: `src/analysis/22_compare_peak_annotation.R`

각 데이터셋의 매칭 pair에서 `peak_annotation_total.csv`의 `annotation` 컬럼을
`03_peak_annotation_go.R`의 `FEATURE_ORDER`/카테고리 분류 로직(Promoter/5'UTR/
3'UTR/Exon/Intron/Downstream/Distal Intergenic)으로 그대로 재분류 →
[데이터셋 × 카테고리] contingency table → **카이제곱 검정**(`chisq.test()`,
기대빈도 5 미만 셀 많으면 시뮬레이션 p-value로 자동 대체) → 누적 막대그래프
(파이차트 아님 — 2개 이상 비교엔 파이차트가 부적절, §D 사용자 질문에 대한 답).
pair별로 반복(같은 프로젝트 내 total/up/down 세트별로도 반복 가능하게 옵션화).

**신규 config**: `20`과 같은 `configs/cross_dataset_hiy-mouse-vs-human.yaml`을
`21`/`22`도 함께 사용(동일 `datasets`/`pairs` 재사용, 스크립트 인자도 동일 패턴).

**산출물**: `da_count_comparison.png`+`.csv`, `peak_annotation_comparison_{pair}.png`+
`peak_annotation_chisq_{pair}.csv`(카이제곱 통계량/p-value/자유도).

---

## 4. Snakefile 통합 여부

**통합하지 않음** — §0에서 밝힌 대로 이미 완료된 프로젝트 2개 이상을 사후 비교하는
메타분석이라, 각 프로젝트의 `rule all`에 억지로 끼워 넣지 않고 독립 스크립트로
직접 `Rscript` 실행한다(이 세 스크립트끼리도 서로 의존성 없음 — 순서 무관하게
개별 실행 가능). 필요해지면 추후 별도의 경량 `Snakefile.cross_dataset`을 고려할
수 있으나 이번 범위 밖.

---

## 5. Phase 구분 및 체크리스트

- [x] **Phase 1** (완료, 2026-08-27): `09c_run_coaccessibility_modules.R`에 `variants`
  이식 완료. `10c_run_masigpro_timeseries.R`와 동일한 패턴으로 omnibus 유의 peak
  필터링/metadata·counts 로딩/peak_info/term_cluster·rrvgo 헬퍼/org_db 로딩을 루프
  밖 공통 코드로 옮기고, `include_groups` 필터링·VST·degPatterns·플롯·CSV/xlsx
  저장·GO enrichment는 루프 안에서 variant별로 수행하도록 리팩터링. `max_peaks`
  안전장치(default 5000, R-squared 기준 랭킹 truncate)도 함께 이식.
  `configs/config_2025-12-hiy-mouse-atac.yaml`/`configs/config_2025-09-hiy-human-atac.yaml`
  양쪽에 `peak_overlap.coaccessibility_modules.variants`로 `label: null`(기존 5조건
  전체 버전, 하위 디렉토리 없이 `coexpression_modules/` 바로 아래 유지)과
  `label: "acute1d_chronic24h"`(`include_groups: [Control, Acute_1D, Chronic_24H]`)
  두 항목 추가. 두 프로젝트 모두 실행 검증 완료:
  - hiy-mouse: 전체 버전(기존 결과와 동일) + acute1d_chronic24h 버전 모두 정상 완료.
  - hiy-human: 전체 버전(131 peak → 1 module, term_cluster 7→2 clusters, rrvgo 7→2
    parent groups, 기존 Phase 6b 결과와 동일) + acute1d_chronic24h 버전(9 샘플,
    131 peak → 1 module "module_3", GO 8 terms → term_cluster 3 clusters/rrvgo 2
    parent groups) 모두 정상 완료.
  - **버그 발견 및 수정**: `DEGreport::degPatterns`가 그룹 수가 적을 때(3개 그룹,
    9 샘플) 내부 자동 height-cut 클러스터링 경로에서
    `Error in dimnames(x) <- dn : length of 'dimnames' [2] not equal to array extent`
    (`degPatterns -> .select_genes -> cutree -> colnames<-`)로 크래시하는 것을 발견.
    원인은 Kendall 상관거리 행렬의 tie로 추정. `nClusters`를 명시적으로 넘기면 이
    버그 경로를 우회함을 확인 — `degPatterns` 기본 호출이 실패하면
    `nClusters = length(unique(metadata[[group_var]]))`로 재시도하고, 그마저 실패하면
    해당 variant를 건너뛰는 tryCatch-fallback 패턴을 추가. 재시도 경로에서 두 번째
    잠재 오류(`could not find function "set"`, dendextend 관련)도 발견되어
    `library(dendextend)`를 suppressPackageStartupMessages 블록에 추가해 해결.
    (module 번호가 "module_3"처럼 비연속적으로 나오는 것은 `see.genes` 클러스터
    ID 부여 방식에 따른 정상 동작이며 버그 아님 — 확인 완료.)
  - **버그 수정**: `vapply(variants_cfg, function(v) v$label, character(1))`가
    `label: null` YAML 항목에서 R `NULL`(length 0)을 반환해 vapply의 length-1
    요구사항을 깨뜨려 크래시 — `v$label %||% "(전체 샘플)"`로 수정
    (`09c_run_coaccessibility_modules.R`, `10c_run_masigpro_timeseries.R` 양쪽 모두).
- [x] **Phase 2** (완료, 2026-08-28): `20_run_cross_species_go_comparison.R` 작성
  (`13_run_cross_condition_comparison.R` 기반, A. common/B. flip/C. exclusive/D. mixed +
  rrvgo 재적용 + dot plot/heatmap/UpSet 로직 재사용) + pair별 산점도 신규 추가.
  `configs/cross_dataset_hiy-mouse-vs-human.yaml` 작성(datasets: mouse/human, pairs 4개,
  go_ontologies: [BP, KEGG]). `mouse`/`human` 실행 검증 완료(41개 파일 생성: common/flip/
  mixed CSV, `final_cross_species_go_results.xlsx`, pair_scatter 3쌍(BP+KEGG), dot plot/
  heatmap/UpSet(BP+KEGG)).
  - **13과의 구조 차이**: "조건" 축을 `{dataset_label}::{pair}` 합성 id로, groups는
    데이터셋(종) 라벨로 고정. flips/exclusives는 config에 명시하지 않고 데이터셋
    라벨 조합에서 자동 생성(`combn(dataset_labels, 2)` 기반 양방향 flip, 데이터셋별
    UP/DOWN exclusive).
  - **KEGG ID 정규화**: KEGG pathway ID가 organism prefix(hsaNNNNN/mmuNNNNN)를 포함해
    그대로 비교하면 항상 불일치하므로 `normalize_kegg_id()`(prefix 제거)로 같은
    reference pathway 번호를 공유하는 키로 정규화 — 이 정규화가 없으면 KEGG common/flip
    분석이 항상 0건이 됨을 사전에 인지하고 반영.
  - **gene symbol Jaccard**: 종별 표기 대소문자 차이(mouse "Bdnf" vs human "BDNF") 보정을
    위해 `gene_set_for()`에 `toupper()` 정규화 추가. 정식 ortholog 매핑은 아니라 참고용
    지표(주석으로 명시).
  - **rrvgo IC 근사**: cross-species 비교 결과(common_strict)에 rrvgo 재적용 시 IC는
    `dataset_labels[1]`(mouse)의 organism_db 하나만 사용해 근사(GO 그래프 구조는
    species-neutral이지만 term별 information content는 종별 주석 빈도 기반이라는 한계,
    주석으로 명시).
  - **실행 검증 결과 요약**: `min_conditions_common`(기본 `round(0.75*8)=6`, 8=2종×4pair)
    기준으로는 common(양쪽 다수 조건에서 공통) term이 BP/KEGG 모두 0건 — 개별 조건(특히
    mouse Acute_3D/Chronic_24H/48H up, human 다수 down)의 유의 GO term 수 자체가 0~수십
    개로 희소해(`sparsity_warn_threshold=20` 경고 다수 발생) 6개 조건 동시 충족이 매우
    엄격한 기준이었기 때문 — 버그가 아니라 실제 데이터 희소성 반영. flip은
    `flip_DOWN_mouse_to_UP_human`에서 35 term 발견(mouse DOWN ↔ human UP, 전부
    low-overlap 플래그 — 유전자 수준 오버랩은 낮지만 GO term 수준에서는 방향이 역전).
    `Chronic_24H_vs_Control`은 mouse/human 양쪽 모두 up/down 유의 GO term이 원본 CSV
    단계에서부터 0건이라(헤더만 존재) pair_scatter가 자동 스킵됨(정상 동작, 확인 완료 —
    `draw_pair_scatter()`가 `ids` 비어있으면 메시지 없이 `next`).
- [x] **Phase 3** (완료, 2026-08-28): `21_compare_da_counts.R`, `22_compare_peak_annotation.R`
  작성(20/21/22 모두 `configs/cross_dataset_hiy-mouse-vs-human.yaml`의 동일한
  `datasets`/`pairs`를 재사용). 두 스크립트 모두 mouse/human 실행 검증 완료.
  - **`21_compare_da_counts.R`**: 각 프로젝트 config의 `da_analysis.padj_cutoff`/
    `log2fc_cutoff`로 `classify_da_peaks()`(`src/utils/load_data.R` 재사용) 호출,
    up 위/down 아래로 나눈 signed 막대그래프(dataset facet x pair). 결과가 종 간
    뚜렷한 비대칭을 보임: mouse는 DOWN 우세(Acute_1D 63 up/1077 down, Chronic_48H
    69 up/738 down), human은 UP 우세(Acute_1D 16377 up/161 down, Chronic_48H 6745
    up/24 down) — 정성적으로 흥미로운 패턴이라 그대로 저장(스크립트 버그 아님,
    `final_da_results.csv`의 실제 DESeq2 결과를 그대로 집계한 값).
  - **`22_compare_peak_annotation.R`**: `peak_annotation_{total|up|down}.csv`의
    `annotation` 컬럼을 `03_peak_annotation_go.R`의 `FEATURE_ORDER`/`FEATURE_COLORS`
    카테고리 분류 로직 그대로 재사용해 [데이터셋 x 카테고리] contingency table 생성 →
    `chisq.test()`(기대빈도 5 미만 셀 있으면 `simulate.p.value=TRUE, B=10000`으로 자동
    대체) → 누적 막대그래프(파이차트 아님). `gene_lists`(기본 `["total"]`, config의
    `peak_annotation_comparison.gene_lists`로 up/down도 옵션화 가능) x pair 조합마다
    반복. 유효 3개 pair(Acute_1D/Acute_3D/Chronic_48H) 모두 p<0.01로 mouse/human 간
    genomic feature 비율이 유의하게 다름을 확인(예: Acute_1D — human Promoter 59% vs
    mouse Promoter 39%).
  - 두 스크립트 모두 `Chronic_24H_vs_Control`은 mouse/human 양쪽 다 유의 DA peak이
    0개라(Phase 2에서 이미 확인된 것과 동일 원인) `final_da_results.csv`엔 행이 있지만
    유의 peak이 없어 up=down=0으로 집계되고, `peak_annotation_total.csv` 자체가
    (0 peak이라) 생성되지 않아 22에서 자동 스킵됨 — 두 스크립트 모두 정상 동작.
  - 산출물(`output/cross_species_hiy-mouse-vs-human/`): `da_count_comparison.png`+`.csv`,
    `peak_annotation_comparison_{pair}_{gene_list}.png`,
    `peak_annotation_contingency_{pair}_{gene_list}.csv`(원시 카운트),
    `peak_annotation_chisq_summary.csv`(전체 pair/gene_list 통계량 통합 — 계획서 원안의
    pair별 개별 `peak_annotation_chisq_{pair}.csv` 대신 단일 요약 파일로 구현, 내용은
    동일하게 X-squared/df/p-value 포함).
- [x] **Phase 4** (완료, 2026-08-28): 산출물 종합 검토 — Phase 1~3에서 생성된 모든
  프로젝트/스크립트 산출물을 육안 확인, 추가 시각화 조정 불필요로 판단.
  - `da_count_comparison.png`: mouse(DOWN 우세)/human(UP 우세)의 뚜렷한 비대칭 패턴이
    명확하게 드러남.
  - `peak_annotation_comparison_Acute_1D_vs_Control_total.png`: human Promoter 59%
    vs mouse Promoter 39% 등 카테고리별 비율 차이가 누적 막대그래프로 잘 구분되고,
    subtitle의 카이제곱 통계량도 정상 표기됨.
  - `pair_scatter_Chronic_48H_vs_Control_mouse_vs_human_BP.png`: mouse-specific(회색,
    DOWN 쪽)/human-specific(초록, UP 쪽)/discordant(빨강, mouse DOWN ↔ human UP) 3개
    군집이 시각적으로 명확히 분리되어 렌더링됨 — concordant(둘 다 유의, 같은 방향) 사례가
    없다는 것도 데이터 자체의 특성으로 확인(버그 아님).
  - `cross_species_dotplot_BP.png`: human 조건은 주황(UP), mouse 조건은 파랑(DOWN)으로
    35개 flip term이 전부 검은 테두리(direction-flip)로 표시되어 B(flip) 분석 결과와
    일치.
  - `upset_UP_BP.png`: human 세 조건 각각의 단독 UP term이 가장 큰 막대(99/62/48개)를
    이루고, 조건 간 교집합은 상대적으로 적은 패턴이 정상적으로 표시됨.
  - Plan 3(scope B/C/D) 전체 완료. Scope A(TS)는 이미 Plan 2 Phase 6a에서 완료되어
    이번 문서 범위에 포함되지 않았음(§0 참고).

## 6. Addendum (2026-08-29): 배경(consensus peak) 지형 비교 + 종 내부 enrichment 검정

Phase 3까지의 `22_compare_peak_annotation.R` "total"은 이름과 달리 실제로는
**유의 DA peak 전체(up+down, `classify_da_peaks()`가 padj/lfc로 이미 필터링한
것)**였다 — padj 필터 이전, 그 실험에서 관찰된 consensus peak 전체(배경/baseline
지형)와는 다른 것이었다는 걸 사용자가 지적해 발견. QC 성격의 배경 지형과, 배경 대비
DA peak이 특정 카테고리에 쏠려 있는지(enrichment/depletion) 보는 종 내부 검정이
빠져 있었음.

- **`03_peak_annotation_go.R`**: `res_df$peak_id` 전체(필터 이전)를 `da_sets`와
  분리된 `dist_sets$background`로 추가 → `peak_annotation_background.csv`/
  `peak_distribution_background.png` 생성(GO enrichment 루프에는 미포함 — 배경
  전체에 GO enrichment는 의미 없음). 이어서 total/up/down 각각을 background와
  카테고리별(Promoter/5'UTR/3'UTR/Exon/Intron/Downstream/Distal Intergenic) 2x2
  Fisher's exact test(BH 보정)로 비교 → `peak_annotation_enrichment.csv` +
  log2(Odds Ratio) 막대그래프(`peak_annotation_enrichment.png`, GeneSet별 facet).
- **`configs/cross_dataset_hiy-mouse-vs-human.yaml`**: `peak_annotation_comparison.gene_lists:
  ["background", "total"]` 추가 — `22_compare_peak_annotation.R`은 코드 변경 없이
  (원래도 config의 `gene_lists`를 그대로 읽는 구조) background cross-species 비교를
  자동으로 수행.
- **재실행**: mouse/human 4개 pair 모두 `03`을 다시 돌려 background 생성(GO/KEGG는
  변경 없어 재계산 생략 — 이미 저장된 `peak_annotation_{total|up|down}.csv`를
  재사용하는 백필 스크립트로 background/enrichment만 추가 계산), `22`도 재실행.
  - **Cross-species background 비교** (`peak_annotation_chisq_summary.csv`,
    gene_list=background): 4개 pair 전부 X²=387~449, p=1.4e-80~6.4e-94로
    total(DA)보다도 훨씬 강하게 유의 — mouse/human의 배경 chromatin 지형 자체가
    이미 크게 다름(mouse consensus peak 대비 human consensus peak이 Promoter
    비중이 다소 낮음: 배경 Promoter% mouse 45.0% vs human 41.6%, Acute_1D 기준).
    Chronic_24H_vs_Control은 total(DA)에서는 human 쪽 유의 peak이 0개라 비교가
    스킵됐지만, background는 두 종 다 존재하므로 스킵 없이 비교됨(X²=428.5,
    p=2.1e-89) — background 축이 total 축보다 pair 커버리지가 더 넓다는 부수 효과.
  - **종 내부 enrichment** (`peak_annotation_enrichment.csv`, pair당): 종 간 배경
    지형 차이를 통제하고 나면 "처리 효과"의 방향이 오히려 반대로 드러남 — human
    Acute_1D는 up(=총 유의 peak 대부분)이 자기 배경 대비 Promoter에 유의하게
    enrich(OR=1.99, p≈0, Exon/Intron/Distal Intergenic은 유의하게 depleted)되는
    반면, mouse Acute_1D는 total이 자기 배경 대비 오히려 Promoter에서 약하게
    depleted(OR=0.78, p=0.0004)되고 Intron에서 약하게 enrich(OR=1.15, p=0.036)됨.
    즉 Phase 3에서 본 "human Promoter 59% vs mouse Promoter 39%"(total peak 기준)
    차이는 배경 자체의 차이(45% vs 42%, 크지 않음)로는 설명되지 않고, 각 종의
    처리 반응 방향이 실제로 다르다는 걸 이 검정이 뒷받침함.
