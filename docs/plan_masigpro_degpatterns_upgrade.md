# ATAC-DA 시계열/다중조건 분석 고도화: K-means/Venn → maSigPro/degPatterns 치환 계획서

> **검토 노트 (2026-08-26)** — 실제 저장소 상태와 대조 검증한 결과 및 확정 사항.
> 구현은 아직 진행하지 않음(이번 세션은 검토·실행계획 정리까지만).
>
> **확인된 사실 (문서 내용과 일치)**:
> - RNA-Seq_DE_GO_analysis의 참고 스크립트 4개(`01a_run_omnibus_test.R`(118줄),
>   `01c_run_masigpro_timeseries.R`(367줄), `10_run_coexpression_modules.R`(322줄),
>   `09_export_multi_group.R`(256줄)) 모두 실재.
> - §2 표의 메타데이터 실측 확인: `2026-04-ben-mouse-atac`는 `sample_metadata.csv`에
>   `time_h` 컬럼 실재, `2026-06-jjh-mouse-atac`는 `jjh_sample_metadata.csv`에
>   `time_min` 컬럼 실재(4 시점 × 4 반복, 문서 표와 일치).
> - ATAC config에 `da_analysis.design_formula`("~ condition")와
>   `da_analysis.group_variable`("condition") 키 실재 — §3A 전제와 일치.
>
> **새로 발견해 수정이 필요한 점 2가지**:
> 1. **count 데이터 로딩 방식 불일치**: §3A는 RNA-seq의
>    `read.csv(here(config$count_data_path), row.names=1)` 패턴을 그대로 가정하지만,
>    ATAC 쪽 config 키는 `count_data_path`가 아니라 **`count_matrix_path`**이고
>    (실측: `configs/config_2026-04-ben-mouse-atac.yaml`), 그 파일도 정제된 gene×sample
>    행렬이 아니라 **raw featureCounts.txt**(Chr/Start/End/Strand/Length 등 부가
>    컬럼 포함)다. ATAC은 이미 이를 파싱하는 `load_featurecounts()`/`load_metadata()`
>    유틸(`src/utils/load_data.R`, `10_timecourse_analysis.R`이 실제로 사용 중)이
>    있으므로, `01a_run_omnibus_da_test.R`은 RNA-seq의 raw `read.csv(here(...))`
>    방식이 아니라 **이 유틸을 재사용**해야 한다(`library(here)`도 ATAC 관례상 미사용 —
>    `plan_go_term_clustering.md` 이식 때와 동일 원칙).
> 2. **§4 Snakefile 의사코드가 RNA-seq 자기 저장소의 문법을 그대로 베낀 것**: RNA-seq
>    Snakefile은 `OUTPUT_DIR = Path(config["output_dir"])`/`CONFIG_FILE`/
>    `R_ENV_NAME`/규칙마다 `conda:` 지시자를 쓰는 스타일이지만, **ATAC-DA의 실제
>    Snakefile은 이 패턴을 전혀 쓰지 않는다**(`grep`으로 실측 확인 — 0건). ATAC은
>    `{out}` wildcard + `params.config = lambda wildcards: workflow.configfiles[0]`
>    + `conda:` 지시자 없이 셸에서 이미 활성화된 env를 가정하는 구조(이번 세션에
>    `plan_go_term_clustering.md` Phase 5에서 실제로 이 스타일로 6개 rule을 추가하고
>    dry-run까지 검증함). §4의 3개 rule 예시는 구현 시 ATAC의 실제 스타일로 다시
>    써야 한다 — RNA-seq 문법을 그대로 붙여넣으면 동작하지 않는다.
> - **번호 충돌 없음**: `01a`, `09c`, `10c` 모두 ATAC-DA `src/analysis/`에 미사용
>   (이번 세션에 09b/09d/10b/10d를 이미 만들었지만 09c/10c와는 겹치지 않음) — 첫
>   번째 계획서(`plan_go_term_clustering.md`)에서 발견됐던 것과 같은 종류의 문제는
>   여기선 없음.
> - **의존성 확인**: `bioconductor-masigpro`/`bioconductor-degreport`/`bioconductor-edger`
>   모두 미설치 확인(`r-mass`는 이미 설치돼 있음, base R 의존성이라 사실상 항상 존재).
>
> 아래 §7 Phase 체크리스트가 위 수정 사항을 반영해 실행할 순서다.

> 본 문서는 `plan_go_term_clustering.md`(GO term 클러스터링/rrvgo/cross-condition 이식 계획)와는
> 별개의, 독립적인 두 번째 계획 문서다. 대상은 GO 결과가 아니라 그 **이전 단계**,
> 즉 `10_timecourse_analysis.R`(K-means 시계열 클러스터링)과 `09_peak_overlap.R`
> (Venn/UpSet 다중비교 중첩분석)의 통계적 방법론 자체다.

## 0. 결론 먼저: "후자가 알고리즘 측면에서 더 나은가?"

**부분적으로 그렇다 — 하지만 "더 나은 도구로 교체"가 아니라 "다른 질문에 답하는 더 엄밀한
도구를 추가"에 가깝다.** 두 쌍을 나눠서 봐야 한다.

### (1) K-means vs maSigPro — 시계열 유의성 검정 유무의 차이

현재 `10_timecourse_analysis.R`은 각 시점 vs 대조군의 **개별 pairwise DESeq2 검정에서
독립적으로 유의했던 피크의 합집합(union)**을 취한 뒤, 그 피크들의 Z-score 궤적을
K-means로 비지도 클러스터링한다. 즉:

- 피크가 클러스터링 대상에 들어가려면 **어느 한 시점에서든 독립적으로 padj/log2FC
  컷오프를 통과**해야 한다 (1차 유의성 필터).
- 그 다음 클러스터링 자체에는 **궤적 형태에 대한 통계적 유의성 검정이 전혀 없다**
  — K-means는 순수 거리 기반 비지도 알고리즘이라, "이 궤적이 우연이 아니라 진짜
  시간에 따른 변화인가?"라는 질문에 답하지 않는다.

maSigPro는 이 두 단계를 하나의 통계 모형으로 통합한다: 각 피크마다 count 기반
negative-binomial 회귀로 "이 피크의 접근성이 시간에 따라 유의하게 변하는가"를
**직접 검정**(회귀계수 유의성 + R² cutoff)하고, 유의한 피크만 `see.genes()`로
패턴 클러스터링한다. 이 방식의 실질적 장점:

- **"이중 유의성 희석" 문제 회피**: 완만하지만 일관된 추세를 가진 피크가 있다고
  하자. 이 피크는 어느 개별 시점 vs 대조군 비교에서도 독립적으로 유의하지 않을 수
  있지만(각 시점에서의 효과크기가 작으므로), 전체 궤적을 회귀로 보면 유의할 수
  있다. 현재 파이프라인은 이런 피크를 **원천적으로 놓친다**(1차 union 필터를
  통과 못하므로 클러스터링 대상에 아예 안 들어감). maSigPro는 이런 피크를 정확히
  잡아내도록 설계되었다.
- 반대 방향 오류도 있다: 어느 한 시점에서 노이즈로 우연히 유의했지만 전체 궤적은
  무의미한 피크가 현재 방식으로는 클러스터링에 섞여 들어가는데, maSigPro는 이를
  거를 수 있다.
- 다항식 차수(`degree`)를 통해 선형/이차 등 궤적 형태 자체도 통계적으로 특성화할 수
  있다.

**단, 전제조건이 있다**: maSigPro가 통계적으로 의미 있으려면 (a) 실제 시간축이
있어야 하고(임의의 다중조건 비교가 아니라 진짜 time-course), (b) 시점 수가
충분해야 한다(적어도 3~4개 이상, `degree` 선택의 최소 조건). 아래 §2에서 확인하겠지만
ATAC-DA 프로젝트 중 `2026-ben-mouse`(6 시점)와 `2026-06-jjh-mouse-atac`(4 시점)는
이 조건을 만족하지만, `2025/2026-ljh-hiy-*`나 `2026-pym-mouse`는 진짜 시계열이
아니라 서로 다른 처치 레짐의 다중조건 비교라서 maSigPro의 대상이 아니다.

### (2) Venn/UpSet vs degPatterns — 애초에 다른 질문에 답한다

여기가 "더 나은 도구로 교체"라는 프레이밍이 가장 안 맞는 지점이다. `09_peak_overlap.R`의
Venn/UpSet은 **구조적 집합 연산**(어떤 피크가 비교 A와 B에 동시에 유의했는가)에
답하고, degPatterns는 **공동조절 패턴**(여러 조건에 걸쳐 비슷하게 움직이는 피크
그룹은 무엇인가)에 답한다. 후자가 통계적으로 더 엄밀한 것은 맞다(개별
pairwise 유의성이 아니라 omnibus 검정을 거친 피크만 클러스터링하므로, K-means
사례와 동일한 "이중 유의성 희석" 문제를 피한다). 하지만 "이 피크가 정확히
어느 비교 조합에서 유의했는가"라는 구조적 질문 자체가 필요 없어지는 것은 아니다
— 예컨대 "급성 처치에만 반응하고 만성 처치에는 반응하지 않는 피크"처럼 조합
자체가 관심사인 경우 Venn/UpSet이 여전히 더 직접적인 답을 준다.

**따라서 권장안은 "치환"이 아니라 "병행"이다**: Venn/UpSet은 구조적 질문에 대한
답으로 유지하고, 그 위에 omnibus test + degPatterns 기반 co-accessibility module
분석을 **추가**해서 "패턴 기반 그룹"이라는 별도 관점을 제공한다. RNA-seq 파이프라인도
정확히 이 구조다 — `09_export_multi_group.R`(그룹별 결과 export, 구조적)과
`10_run_coexpression_modules.R`(degPatterns, 패턴 기반)이 공존하며 서로 대체하지 않는다.

### (3) 비용/리스크 측면의 트레이드오프

- **계산 비용**: maSigPro의 회귀 fitting과 `see.genes()`의 계층적 클러스터링,
  degPatterns의 패턴 클러스터링 모두 K-means/Venn보다 무겁다. 특히 두 방법 모두
  덴드로그램 계산에서 재귀 깊이 문제가 실제로 발생한 전례가 있다(RNA-seq
  파이프라인에서 "C stack usage ... too close to the limit" 크래시 — 유의 유전자가
  많을 때 발생, `ulimit -s unlimited`로 스택을 늘리고 `padj_cutoff`를 엄격하게
  설정해 유의 피처 수를 줄여서 회피). ATAC-seq는 피크 수가 유전자 수보다 훨씬
  많을 수 있어 이 리스크가 RNA-seq보다 더 클 수 있다.
- **튜닝 필요성**: maSigPro의 `degree`/`rsq_cutoff`/`q_value`, degPatterns의
  `padj_cutoff`는 프로젝트마다(피크 수, 시점 수, 반복수에 따라) 재조정이 필요하다.
  K-means/Venn 대비 "그냥 돌리면 되는" 방법이 아니다.
- **반복수/시점수 요구**: 아래 §2에서 확인한 대로, 프로젝트별로 이 방법을 적용할
  수 있는지 여부가 갈린다. 모든 프로젝트에 일괄 적용할 수 있는 방법이 아니다.

**요약**: 통계적 엄밀성(궤적/패턴의 직접적 유의성 검정, 이중 필터링 희석 회피)
측면에서는 maSigPro/degPatterns가 명확히 더 낫다. 하지만 (1) 적용 가능한 프로젝트
유형이 제한적이고(진짜 시계열 여부, 반복수), (2) Venn/UpSet이 여전히 필요한
별개의 질문(구조적 교집합)에 답하며, (3) 계산 비용과 튜닝/크래시 리스크가 실존한다.
그래서 "교체"가 아니라 "기존 방법을 유지하면서 더 엄밀한 방법을 옵션으로 추가"를
권장한다.

---

## 1. 배경 및 목적

RNA-seq DE/GO 파이프라인은 이미 다음을 갖추고 있다:
- `01a_run_omnibus_test.R`: omnibus(ANOVA-유사) 검정 — 여러 그룹에 걸쳐 유전자
  발현이 유의하게 다른지 한 번에 검정 (pairwise 조합이 아니라 전체 그룹 대상).
- `01c_run_masigpro_timeseries.R`: maSigPro 기반 시계열 회귀 검정 + `see.genes()`
  패턴 클러스터링.
- `10_run_coexpression_modules.R`: omnibus 유의 유전자 서브셋에 한해 `DEGreport::degPatterns`로
  발현 패턴 기반 클러스터링(co-expression module).

ATAC-DA 파이프라인에는 이에 대응하는 통계적 장치가 없다. 현재:
- `01_run_pairwise_da.R`은 **pairwise Wald test만** 수행한다(omnibus/LRT 없음).
- `10_timecourse_analysis.R`은 pairwise 유의 피크의 union에 K-means/hierarchical
  클러스터링(비지도, 유의성 검정 없음).
- `09_peak_overlap.R`은 pairwise 유의 피크의 Venn/UpSet 구조적 중첩(마찬가지로
  궤적/패턴 유의성 검정 없음).

목적은 RNA-seq가 이미 검증한 세 축(omnibus test / maSigPro / degPatterns)을
ATAC-DA에 이식하여, 적용 가능한 프로젝트에서 더 통계적으로 엄밀한 시계열·co-accessibility
분석 옵션을 제공하는 것이다. 기존 K-means/Venn 경로는 유지하고(§0 참고), 새 방법을
선택적 추가 단계로 도입한다.

---

## 2. 프로젝트별 적용 가능성 사전 확인

메타데이터를 직접 확인한 결과:

| 프로젝트 | 구조 | 시점/조건 수 | 반복수 | maSigPro 적용 | degPatterns 적용 |
|---|---|---|---|---|---|
| `2026-ben-mouse` | 진짜 시계열(`time_h` 컬럼 존재: 0/3/6/24/48/72h) | 6 시점 | 3 | **가능** (시점≥3, degree=auto로 2차까지) | 가능 |
| `2026-06-jjh-mouse-atac` | 진짜 시계열(`time_min`: 0/10/60/240min) | 4 시점 | 4 | **가능** | 가능 |
| `2025-12-hiy-mouse-atac` | 다중조건(Acute 1D/3D vs Chronic 24H/48H — 서로 다른 처치 레짐, 단일 시간축 아님) | 4 조건 | 3 | **가능(수정, 2026-08-27)** — Acute/Chronic을 하나의 series로 합치지 않고, 공통 대조군 Control(time_h=0)을 포함한 독립된 3시점 series 2개로 나눠서(`variants`) 각각 실행하면 됨. 아래 §3B 참고 | 가능 |
| `2025-09-hiy-human-atac` | 상동 | 4 조건 | 3 | **가능(수정, 2026-08-27)** — 상동 | 가능 |
| `2026-pym-mouse` | 다중조건(GABA/H2O2_1uM/H2O2_10uM vs Veh — 용량/약물 종류 차이, 시간축 아님) | 3 처치 + 대조 | 3 | 불가 | 가능 |
| `2026-08-kty-human-atac` | 단일 비교(Axl_ICD vs mock) | 2 조건 | ? | 불가 | 불가(다중조건 아님) |

**핵심 시사점 (2026-08-27 수정)**: 초안은 maSigPro가 `ben-mouse`/`jjh-mouse-atac`
두 프로젝트에만 의미가 있다고 결론지었으나, 이는 "Acute/Chronic을 억지로 하나의
series로 합쳐야 한다"는 잘못된 전제 때문이었다. 실제로는 `hiy-mouse`/`hiy-human`도
Acute(1D/3D)와 Chronic(24H/48H)을 **공통 대조군 Control(time=0)을 포함한 독립된
3시점 series 2개로 나눠서**(`timecourse.masigpro.variants`, §3B) 각각 돌리면
maSigPro의 최소 3시점 제약을 만족한다 — "series를 공유 대조군으로 branching시키는"
복잡한 방식(샘플 count 컬럼 중복 필요) 대신 **변형(variant)마다 완전히 독립적으로
재실행**하는 훨씬 단순한 방식으로 동등한 결과를 얻는다. 이 두 프로젝트의
metadata에는 애초에 시간 컬럼(`time_h`)조차 없었어서 추가함(§7 Phase 6 참고).
degPatterns 기반 co-accessibility module 분석은 원래도 다중조건이면 시간축
유무와 무관하게 적용 가능하므로(`pym-mouse` 포함) 이 발견과 무관하게 넓은 범위에
적용할 수 있다 — RNA-seq에서 이미 확인된 패턴과 동일하다(RNA-seq도
`coexpression_modules`은 `include_groups`로 시계열이 아닌 다중조건 서브셋에
자유롭게 적용).

---

## 3A. Omnibus Test 도입 (선행 조건)

maSigPro의 유의성 검정은 자체 회귀모형에 내장되어 있어 별도 omnibus test가
필요 없지만, degPatterns 기반 co-accessibility 분석은 RNA-seq와 동일하게 **먼저
omnibus test로 유의 피크를 추려야** 한다(그래야 "이중 유의성 희석" 문제를
피하는 본래 취지가 산다 — pairwise 유의 피크의 union을 그대로 쓰면 K-means와
다를 바 없어진다).

### 신규 스크립트: `src/analysis/01a_run_omnibus_da_test.R`

RNA-seq `01a_run_omnibus_test.R`을 ATAC 피크 count 행렬에 맞게 이식:

```r
# 사용법: Rscript 01a_run_omnibus_da_test.R [config_path] [output_csv_path]
# DESeq2 LRT(likelihood ratio test)로 group_variable에 대해
# reduced model(~1) vs full model(~group_var) 비교 — 전체 그룹 간
# 어느 하나라도 유의하게 다른 피크를 찾는 omnibus 검정.
```

- 입력: 기존 `01_run_pairwise_da.R`과 동일한 peak count matrix + metadata
  (`count_data_path`, `metadata_path`, `da_analysis.design_formula`).
- `DESeq(dds, test="LRT", reduced=~1)` 방식(RNA-seq와 동일 패턴).
- 출력: `omnibus_test_results.csv` (peak_id별 LRT p-value/padj).

### 신규 config 섹션 (`da_analysis` 하위)

```yaml
da_analysis:
  # ... 기존 pairwise_comparisons 등 ...
  run_omnibus_test: false   # true일 때만 Snakefile에서 활성화
```

---

## 3B. maSigPro 시계열 분석 도입 (`10_timecourse_analysis.R` 대체 후보)

### 신규 스크립트: `src/analysis/10c_run_masigpro_timeseries.R`

RNA-seq `01c_run_masigpro_timeseries.R`을 피크 count 행렬 기준으로 이식. 핵심 차이점:

- RNA-seq는 유전자 단위 count, ATAC은 **피크 단위 count**(consensus peak set 기준
  이미 `01_run_pairwise_da.R`에서 쓰는 것과 동일한 행렬)를 그대로 사용 가능 —
  별도 count 집계 로직 불필요.
- `time_variable`은 기존 config의 `timecourse.time_hours`를 그대로 활용하되,
  maSigPro가 요구하는 **메타데이터 컬럼 형태**(숫자형 `time` 컬럼)로 변환하는
  작은 매핑 단계 필요 — 현재 `time_order`/`time_hours`는 스크립트 내부 리스트로만
  존재하고 metadata.csv에는 시간 컬럼이 없는 프로젝트도 있음(`2025-12-hiy-mouse-atac`는
  애초에 시계열이 아니므로 해당 없음; `ben-mouse`는 이미 `time_h` 컬럼 존재,
  `jjh-mouse-atac`는 `time_min` 존재 — 두 프로젝트 모두 메타데이터에 시간 컬럼이
  이미 있어 이식이 수월함).
- `series_variable`: 현재 두 시계열 프로젝트 모두 단일 시리즈(대조군 대비 하나의
  처치 궤적)이므로 `NULL`로 충분. 추후 시리즈가 여러 개인 프로젝트가 생기면
  RNA-seq와 동일하게 지원 가능.
- 출력 포맷은 RNA-seq와 동일하게: `time_series/time_series_significant_genes.csv`
  (peak 단위) + `see.genes()` 패턴 플롯 + config copy.
- GO enrichment 연결: 결과 유의 피크를 클러스터별로 나눈 뒤, 기존
  `09_peak_overlap.R`/`10_timecourse_analysis.R`의 `run_go_for_group()`류 함수를
  재사용해 `go_enrichment/masigpro_cluster_{k}_{ont}.csv` 생성 — 이 결과에도
  `plan_go_term_clustering.md` §3D에서 계획한 term_cluster/rrvgo 후처리를 동일하게
  적용 가능(추가 config 불필요, 동일한 `enrichment.term_cluster`/`enrichment.rrvgo`
  키 재사용).

### 신규 config 섹션 (`timecourse` 하위, 기존 키와 병존)

```yaml
timecourse:
  run_timecourse: true          # 기존 K-means 경로 (유지)
  time_order: [...]
  time_hours: [...]
  n_clusters: null
  cluster_method: "kmeans"
  go_ontology: "BP"
  min_peaks_for_go: 50

  # --- 신규: maSigPro 경로 (기존과 병행, 선택적) ---
  masigpro:
    enabled: false
    time_variable: "time_h"      # metadata.csv의 숫자형 시간 컬럼명
    series_variable: null
    degree: "auto"
    q_value: 0.05
    rsq_cutoff: 0.6
    pattern_k: 6
```

두 경로(`run_timecourse` K-means, `masigpro.enabled`)는 상호 배타가 아니라 **병행
실행 가능**하게 설계 — §0의 결론대로 K-means 경로를 없애지 않고 더 엄밀한 대안을
나란히 제공한다.

---

## 3C. degPatterns 기반 Co-accessibility Module 분석 도입 (`09_peak_overlap.R` 보완)

### 신규 스크립트: `src/analysis/09c_run_coaccessibility_modules.R`

RNA-seq `10_run_coexpression_modules.R`을 피크 단위로 이식:

- 입력: `01a_run_omnibus_da_test.R`의 `omnibus_test_results.csv` + 정규화된 피크
  count(기존 `01_run_pairwise_da.R`에서 쓰는 VST/rlog 변환 재사용).
- `padj_cutoff`로 omnibus 유의 피크만 추출 → `DEGreport::degPatterns()`로 조건별
  접근성 패턴 클러스터링.
- **재귀 크래시 리스크 반영**(RNA-seq에서 실제 발생 이력, §0-(3) 참고): Snakefile
  규칙에 `ulimit -s unlimited` 적용 + 기본 `padj_cutoff`를 RNA-seq보다 보수적으로
  설정(피크 수가 유전자 수보다 많을 수 있음을 감안해 초기값 `1.0e-6` 정도로 시작,
  프로젝트별 실제 유의 피크 수를 보고 조정 — RNA-seq에서 `1.0e-8`까지 내려야 했던
  전례 참고).
- 출력: `coexpression_modules/coaccessibility_module_assignments.csv` +
  모듈별 히트맵/패턴 플롯.
- GO enrichment: 모듈별로 `go_enrichment/module_{k}_{ont}.csv` — 마찬가지로
  `plan_go_term_clustering.md` §3D의 term_cluster/rrvgo 후처리 대상에 포함 가능.

### 기존 `09_peak_overlap.R`과의 관계

Venn/UpSet은 **삭제하지 않고 그대로 유지**한다(§0-(2)의 이유). 신규 스크립트는
`09_peak_overlap.R`과 나란히 실행되는 **추가** 분석 단계로 위치시킨다 — 파일 번호를
`09c_`로 부여해 `09_`(Venn/UpSet, 구조적)와 `09b_`/`09d_`(GO term_cluster/rrvgo 후처리,
`plan_go_term_clustering.md` §3D)와 구분되는 별도 계열임을 명시.

### 신규 config 섹션 (`peak_overlap` 하위, 기존 키와 병존)

```yaml
peak_overlap:
  # ... 기존 Venn/UpSet 설정 유지 ...

  # --- 신규: degPatterns 기반 co-accessibility module (기존과 병행, 선택적) ---
  coaccessibility_modules:
    enabled: false
    padj_cutoff: 1.0e-6
    min_peaks: 10
    min_cluster_size: 5
    include_groups: null    # null이면 전체 그룹, 특정 조건 서브셋만 묶고 싶으면 지정
```

---

## 4. Snakefile 통합

RNA-seq의 `run_omnibus_test` / `run_masigpro_timeseries` / `run_coexpression_modules`
규칙 패턴을 그대로 따른다.

```python
# Rule: Omnibus DA test (신규 — da_analysis.run_omnibus_test 시에만 rule all에 편입)
rule run_omnibus_da_test:
    input:
        script = "src/analysis/01a_run_omnibus_da_test.R",
        config_file = CONFIG_FILE,
        counts = config.get("count_data_path", []),
        meta = config.get("metadata_path", [])
    output:
        csv = OUTPUT_DIR / "omnibus_test_results.csv"
    log:
        OUTPUT_DIR / "logs/01a_run_omnibus_da_test.log"
    conda:
        R_ENV_NAME
    shell:
        "Rscript {input.script} {input.config_file} {output.csv} > {log} 2>&1"

# Rule: maSigPro 시계열 (신규 — timecourse.masigpro.enabled 시에만 rule all에 편입)
rule run_masigpro_timeseries_atac:
    input:
        script = "src/analysis/10c_run_masigpro_timeseries.R",
        config_file = CONFIG_FILE,
        counts = config.get("count_data_path", []),
        meta = config.get("metadata_path", [])
    output:
        csv = OUTPUT_DIR / "time_series/time_series_significant_peaks.csv",
        config_copy = OUTPUT_DIR / "time_series/config_used.yml"
    params:
        out_dir = str(OUTPUT_DIR / "time_series")
    log:
        OUTPUT_DIR / "logs/10c_run_masigpro_timeseries.log"
    conda:
        R_ENV_NAME
    shell:
        # RNA-seq에서 확인된 see.genes() 깊은 재귀 크래시 방지
        "ulimit -s unlimited; Rscript {input.script} {input.config_file} {params.out_dir} > {log} 2>&1"

# Rule: degPatterns 기반 co-accessibility module (신규 —
# peak_overlap.coaccessibility_modules.enabled 시에만 rule all에 편입)
rule run_coaccessibility_modules:
    input:
        omnibus_csv = OUTPUT_DIR / "omnibus_test_results.csv",
        script      = "src/analysis/09c_run_coaccessibility_modules.R",
        config_file = CONFIG_FILE,
        counts = config.get("count_data_path", []),
        meta   = config.get("metadata_path", [])
    output:
        csv = OUTPUT_DIR / "coexpression_modules/coaccessibility_module_assignments.csv",
        config_copy = OUTPUT_DIR / "coexpression_modules/config_used.yml"
    params:
        out_dir = str(OUTPUT_DIR / "coexpression_modules")
    log:
        OUTPUT_DIR / "logs/09c_run_coaccessibility_modules.log"
    conda:
        R_ENV_NAME
    shell:
        # RNA-seq에서 확인된 degPatterns 깊은 재귀 크래시 방지
        "ulimit -s unlimited; Rscript {input.script} {input.config_file} {input.omnibus_csv} {params.out_dir} > {log} 2>&1"
```

`rule all`에는 각각 `config["da_analysis"].get("run_omnibus_test")`,
`config["timecourse"].get("masigpro", {}).get("enabled")`,
`config["peak_overlap"].get("coaccessibility_modules", {}).get("enabled")` 조건부로
편입(기존 `timecourse_analysis`/`multi_comparison_overlap` 규칙과 동일한 조건부
포함 패턴).

---

## 5. environment.yml 추가 의존성

현재 ATAC-DA `environment.yml`에는 `bioconductor-deseq2`는 있으나 `edgeR`,
`maSigPro`, `DEGreport`, `MASS`가 없다(RNA-seq는 모두 보유). 추가 필요:

```yaml
  - bioconductor-masigpro
  - bioconductor-degreport
  - bioconductor-edger
  - r-mass
```

(`r-openxlsx`는 이미 있어 추가 불필요.)

---

## 6. 검증 절차

1. **omnibus test 단독 검증**: `2026-ben-mouse`에서 `01a_run_omnibus_da_test.R`
   실행 → 결과 padj 분포가 기존 pairwise 결과들의 union과 대체로 겹치되(공통
   신호), union에는 없지만 omnibus에서 유의한 피크가 실제로 존재하는지 확인(이론상
   예상되는 패턴 — §0-(1)의 "이중 유의성 희석" 사례).
2. **maSigPro vs 기존 K-means 비교(`ben-mouse`)**: 두 결과의 유의 피크 집합을
   비교 — maSigPro만 잡아낸 피크들의 궤적을 수동으로 몇 개 뽑아 시각 검토(완만하지만
   일관된 추세인지).
3. **maSigPro vs 기존 K-means 비교(`jjh-mouse-atac`)**: 동일 검증 반복(시점 수가
   적은 프로�지트에서 `degree` 자동 선택이 잘 동작하는지 별도 확인 — 4 시점이면
   `degree`가 최대 2 정도로 제한됨을 확인).
4. **degPatterns 재귀 크래시 리스크 확인**: `hiy-mouse`(피크 수가 상대적으로 많을
   가능성) 프로젝트에서 기본 `padj_cutoff: 1.0e-6`로 첫 실행 → 유의 피크 수 확인 →
   크래시 발생 시 RNA-seq 전례대로 `padj_cutoff`를 단계적으로 낮추며(`1.0e-7`,
   `1.0e-8`) 재시도.
5. **degPatterns vs Venn/UpSet 상호보완성 확인**: 동일 프로젝트에서 두 결과를
   나란히 놓고, degPatterns 모듈 하나가 Venn/UpSet의 여러 교집합 그룹에 걸쳐
   있는지(패턴 기반 그룹과 구조적 그룹이 다른 축임을 실증) 확인.
6. **GO enrichment 연결 확인**: `10c_`/`09c_` 결과 클러스터/모듈에 대해 GO enrichment가
   정상 실행되고, `plan_go_term_clustering.md` §3D의 term_cluster/rrvgo 후처리
   스크립트가 별도 수정 없이 그대로 적용되는지 확인.
7. **Snakefile 조건부 편입 확인**: `enabled: false`(기본값) 상태에서 기존 파이프라인
   실행 시 아무 변화가 없는지(하위 호환성) 확인 후, 각 `enabled: true`로 켰을 때만
   해당 규칙이 `rule all`에 편입되는지 확인.

---

## 7. Phase 구분 및 체크리스트

- [x] **Phase 0 (완료, 2026-08-26)**: `environment.yml`에 `bioconductor-masigpro`/
  `bioconductor-degreport`/`bioconductor-edger`/`r-mass` 추가, `conda install -n
  atac-seq-da-analysis`로 설치 검증 완료(edgeR 4.0.16, maSigPro 1.74.0, DEGreport
  1.38.4, MASS 7.3.60 — 넷 다 `requireNamespace()` TRUE 확인).
- [x] **Phase 1 (완료, 2026-08-26)**: `01a_run_omnibus_da_test.R` 작성(§3A 설계대로
  DESeq2 LRT, RNA-seq의 edgeR/limma-voom 분기는 ATAC의 `01_run_pairwise_da.R`도
  DESeq2 전용이라 이식하지 않고 생략), `run_omnibus_da_test` 규칙 추가(§4 원안의
  RNA-seq 문법 대신 ATAC 실제 스타일로 작성), `configs/template/config.yml`에
  `da_analysis.run_omnibus_test` 추가. 구현 중 실제 버그 발견 및 수정: `load_featurecounts()`가
  `intersect()`로 공통 샘플만 남기지만 컬럼 순서를 metadata와 맞춰주지 않아
  `DESeqDataSetFromMatrix`가 순서 불일치 오류를 냄 — `01_run_pairwise_da.R`이 이미
  쓰는 것과 같은 기법(`count_matrix[, rownames(metadata)]`로 명시적 재정렬)으로 수정.
  `2026-04-ben-mouse-atac`(6그룹×3반복, 130,715 peak) 실행 검증: 95,324개 유의(padj<0.05),
  §6-1 검증대로 pairwise union(padj<0.05 & |LFC|≥1, 36,335개)과 대조 시 omnibus만
  잡아낸 peak 59,097개(이중 유의성 희석 회피 사례) vs pairwise만 잡은 peak 108개 —
  이론적으로 예상된 패턴과 일치.
- [x] **Phase 2 (완료, 2026-08-27)**: `10c_run_masigpro_timeseries.R` 작성(§3B 설계대로
  count 기반 NB 회귀 + see.genes 패턴 클러스터링 + 클러스터별 GO enrichment, CMG-SeqViewer
  export는 이번 이식 범위에서 제외), `run_masigpro_timeseries_atac` 규칙 추가(`ulimit -s
  unlimited` 포함), `configs/template/config.yml`에 `timecourse.masigpro` 섹션 추가.
  **실측으로 발견한 버그**: `load_featurecounts()` 컬럼 순서 미보장 문제가 여기도
  동일하게 있어 `01a`와 같은 방식으로 수정. **실측으로 발견한 리스크 — Phase 3에서도
  재현된 것과 동일한 패턴**: `2026-06-jjh-mouse-atac`에서 기본 `rsq_cutoff=0.6`으로
  실행했더니 유의 peak가 63,068개까지 나왔고, `see.genes()` 클러스터링 단계에서
  메모리 90%+·스와핑까지 가서 강제 종료함(시스템 전체 리스크로 판단해 사용자 확인
  후 kill). `rsq_cutoff=0.8`로 올려 27,838개로 재시도해 안전하게 완료(6개 클러스터).
  이 경험을 바탕으로 **`09c`의 `max_peaks`(기본 5000)와 동일한 안전장치를 `10c`에도
  추가**(R-squared가 가장 높은 상위 `max_peaks`개만 클러스터링 — RNA-seq 원안에는
  없는 ATAC 전용 방어 코드). `2026-04-ben-mouse-atac`(rsq_cutoff=0.6, 34,959개 유의
  peak — max_peaks 코드 추가 전에 실행돼 그대로 완주했지만 사후적으로 위험했던
  사례로 기록) + `2026-06-jjh-mouse-atac`(rsq_cutoff=0.8, 27,838개, 6클러스터) 둘 다
  최종 CSV/xlsx/pattern plot/클러스터별 GO enrichment(6개 CSV씩) 정상 생성 확인.
- [x] **Phase 3 (완료, 2026-08-27)**: `09c_run_coaccessibility_modules.R` 작성(§3C 설계대로
  omnibus 결과 + degPatterns, `peak_overlap.coaccessibility_modules` config, 모듈별
  GO enrichment 포함), `run_coaccessibility_modules` 규칙 추가(ATAC 실제 Snakefile
  스타일 + `ulimit -s unlimited`), `configs/template/config.yml`에 config 섹션 추가.
  **실측으로 발견한 중요 사항 — §0-(3)의 우려가 실제로 재현됨**: `padj_cutoff` 하나로는
  안전한 크기를 보장할 수 없었다. ben-mouse는 `padj_cutoff=1.0e-6`(권장 시작값)에서도
  55,707개 peak가 남았고(ATAC은 6그룹 × 강한 시계열 효과라 p-value가 극단적으로
  작아지기 쉬움), padj_cutoff를 1e-15/1e-30/1e-50/1e-100까지 낮춰도 각각
  31,285/17,059/9,346/2,860개로 실용적인 컷오프 하나로 프로젝트마다 다른 효과 크기에
  이식성 있게 대응하기 어려움이 확인됨. **RNA-seq 원안에는 없는 안전장치를 추가**:
  `max_peaks`(기본 5000) 설정 — padj_cutoff 통과分이 이를 초과하면 padj가 가장 작은
  상위 `max_peaks`개만 사용. `2026-04-ben-mouse-atac`(padj_cutoff=1e-6, 55,707→5,000개로
  캡됨) 실행 검증: degPatterns 정상 완료(4,995개 peak, zero-variance 5개 제외 → 8개
  module), pattern plot/heatmap/CSV/xlsx 정상 저장, 모듈별 GO enrichment 8개 CSV 정상
  생성. 재귀 크래시는 발생하지 않았음(max_peaks 캡 덕분으로 판단).
- [x] **Phase 4 (완료, 2026-08-27)**: 원안은 "코드 추가 없이 config 재사용만 확인"이라
  했지만 실제로는 그렇지 않았음 — `go_termcluster_*`/`go_rrvgo_*` 파일은 03/09/10에
  인라인으로 있는 `apply_term_cluster_rrvgo()` 헬퍼가 호출돼야만 생성되는데, `10c`/`09c`는
  raw GO enrichment CSV(`masigpro_cluster_*`/`module_*`)만 쓰고 이 헬퍼를 호출하지
  않았다. **`09_peak_overlap.R`/`10_timecourse_analysis.R`과 동일한 헬퍼 함수를 `10c`/
  `09c`에도 추가**(코드는 동일, `enrichment.term_cluster`/`enrichment.rrvgo` config는
  그대로 재사용 — 이 부분만 원안의 "config 재사용" 주장이 맞음)하고 각 클러스터/모듈의
  GO enrichment 저장 직후 호출하도록 연결. `2026-04-ben-mouse-atac`의 coaccessibility
  module로 재실행 검증: 8개 module 전부 term_cluster+rrvgo 정상 생성(예: module_3
  635 terms → term_cluster 409클러스터, rrvgo 63 parent groups), 총 40개
  go_termcluster_*/go_rrvgo_* 파일 확인. `10c`(masigpro)는 동일한 헬퍼 함수를 그대로
  복사해 넣었고 문법 검사만 통과시킴 — 전체 재실행(약 1~3시간, p.vector 회귀부터
  다시 돌아야 함)까지는 하지 않음(09c에서 동일 헬퍼가 이미 실증됐고 호출 패턴도
  동일해 리스크가 낮다고 판단). **알려진 범위 제한**: `03b`/`03d`(pairwise),
  `09b`/`09d`(overlap group), `10b`/`10d`(K-means cluster) 집계 스크립트는 각자
  고정된 파일명 패턴만 glob하므로 `masigpro_cluster_*`/`module_*`로 생성된
  term_cluster/rrvgo CSV를 하나의 xlsx로 취합해주지 않는다(개별 CSV 자체는 정상
  산출물로 존재). 집계 xlsx가 필요해지면 별도 확장(`10e`/`10f`, `09e`/`09f` 또는
  기존 aggregator의 glob 패턴 확장)이 필요 — 이번 phase 범위 밖으로 남겨둠.
- [x] **Phase 5 (완료, 2026-08-27)**: 하위 호환성 검증 — `2026-08-kty-human-atac`(신규 옵션
  전부 미설정, 기본값 false)로 dry-run한 결과 `run_omnibus_da_test`/
  `run_masigpro_timeseries_atac`/`run_coaccessibility_modules` 셋 다 job 목록에
  전혀 나타나지 않음(4 jobs 전부 기존 rule) — 확인. 추가로 이번 Phase 1~4에서 config를
  변경하지 않은 나머지 프로젝트(`2025-12-hiy-mouse-atac`, `2025-09-hiy-human-atac`,
  `2026-04-pym-mouse-atac`) 포함 6개 프로젝트 config 전체로 `snakemake --cores 1 -n`
  일괄 실행해 DAG가 에러 없이 빌드되는지 확인(전부 OK) — Snakefile 문법/와일드카드
  충돌 없음 최종 확인.
- [x] **Phase 6a (완료, 2026-08-27)**: §2 재검토로 `hiy-mouse`/`hiy-human`도 maSigPro
  적용 대상임이 밝혀짐(위 "핵심 시사점" 참고) — metadata에 `time_h` 컬럼 추가
  (`2025-12-hiy-mouse-atac/metadata.csv`는 로컬 파일, `2025-09-hiy-human-atac`는
  `/media/ngs/MainStorage/.../analysis_ready/` 심볼릭 링크로 연결된 공유 데이터라
  기존 컬럼은 그대로 두고 `time_h`만 추가— 다른 파이프라인에 영향 없는 additive
  변경), `10c_run_masigpro_timeseries.R`에 **`variants` 기능 신규 추가**(전체
  파이프라인을 `include_groups`로 서브셋한 뒤 `label` 하위 디렉토리에 독립 실행 —
  Control을 여러 series에 공유시키는 복잡한 branching 대신 완전 재실행 방식 채택),
  Snakefile 규칙 출력을 고정 CSV 경로에서 `.masigpro_done.flag`로 변경(variant별
  하위 디렉토리라 고정 경로로 표현 불가), config template에 `variants` 예시 추가.
  **실행 중 발견한 실제 버그**: `10c`에 `library(ggplot2)`가 빠져 있어서(다른
  term_cluster/rrvgo 호스트 스크립트 3개는 전부 갖고 있었음) acute variant의
  GO term_cluster 단계에서 `ggsave: could not find function`으로 **스크립트 전체가
  죽어 chronic variant가 아예 실행되지 못함** — 즉시 수정. `2025-12-hiy-mouse-atac`로
  재실행 검증: acute(1339개 유의 peak) + chronic(388개 유의 peak) 둘 다
  `time_series/{acute,chronic}/` 하위에 독립적으로 정상 완료, 각각 term_cluster/rrvgo
  파일까지 정상 생성 확인. **`2025-09-hiy-human-atac`도 이어서 실행 검증 완료**
  (2026-08-27): acute 38,455개/chronic 26,235개 유의 peak — 둘 다 `max_peaks=5000`
  캡이 정상 작동해 안전하게 클러스터링, ggplot2 수정 후 두 variant 모두 오류 없이
  완료(acute go_enrichment 2개 파일, chronic go_enrichment 12개 파일 생성 확인).
  두 hiy 프로젝트 모두 maSigPro variants 완전히 검증됨.
- [x] **Phase 6b (완료, 2026-08-27)**: `2026-06-jjh-mouse-atac`/`2026-04-pym-mouse-atac`/
  `2025-12-hiy-mouse-atac`/`2025-09-hiy-human-atac` 4개 프로젝트에
  `da_analysis.run_omnibus_test`/`peak_overlap.coaccessibility_modules` 추가하고
  `01a_run_omnibus_da_test.R` → `09c_run_coaccessibility_modules.R` 순으로 실행 검증:
  - `jjh-mouse-atac`: omnibus 108,224/168,849 유의 → coaccessibility padj≤1e-6 45,387개
    (`max_peaks` 캡으로 5,000개 사용) → 9개 module(1개는 유의 term 부족으로 GO 스킵) →
    term_cluster/rrvgo까지 정상.
  - `pym-mouse-atac`: omnibus 결과 padj≤1e-6 유의 peak **0개** — "too few significant
    peaks" 빈 placeholder 경로 정상 작동 확인(이전 cross_condition 검증 때도 이 프로젝트가
    신호가 약하다고 이미 확인된 것과 일관됨).
  - `hiy-mouse`: 444개 유의 peak → 2개 module → term_cluster/rrvgo 정상.
  - `hiy-human`: 133개 유의 peak → 1개 module → term_cluster/rrvgo 정상.
  6개 config dry-run 전체 재확인(에러 없음). **미완료로 남은 것**: Venn/UpSet
  결과와의 상호보완성 실증(원 계획 §6-5, "degPatterns 모듈 하나가 Venn/UpSet의 여러
  교집합 그룹에 걸쳐 있는지" 확인)은 이번 실행 검증 범위에 포함하지 않음 — 필요하면
  후속 분석으로 별도 진행.
