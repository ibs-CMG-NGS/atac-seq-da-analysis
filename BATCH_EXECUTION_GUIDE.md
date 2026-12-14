# ATAC-Seq DA Analysis 배치 실행 가이드

## 📋 개요

여러 프로젝트를 한 번에 실행하기 위한 설정 기반 배치 실행 시스템입니다.
Config 파일에 프로젝트를 추가하기만 하면 자동으로 실행됩니다.

## 🚀 빠른 시작

### 기본 실행 (모든 활성화된 프로젝트)

```bash
cd /home/ngs/ngs-pipeline/atac-seq-da-analysis
python3 run_batch_analysis.py
```

### 특정 프로젝트만 실행

```bash
# "ben" 이름을 포함한 프로젝트만 실행
python3 run_batch_analysis.py --project ben

# 정확히 일치하는 프로젝트
python3 run_batch_analysis.py --project 2026-04-ben-mouse-atac
```

### 동시 실행 프로젝트 수 제어

```bash
# 3개 프로젝트를 동시에 실행
python3 run_batch_analysis.py --max-parallel 3
```

### Dry-run 모드

```bash
# 실제 실행하지 않고 계획만 보기
python3 run_batch_analysis.py --dry-run
```

### 설정된 프로젝트 목록 확인

```bash
python3 run_batch_analysis.py --list-projects
```

## ⚙️ 설정 파일 (`projects_config.yaml`)

### 프로젝트 추가 방법

```yaml
projects:
  - name: "2026-new-project"              # 프로젝트 이름 (고유)
    config_file: "config_2026_new.yaml"   # 해당 프로젝트의 Snakemake config
    enabled: true                         # true = 실행, false = 건너뜀
    description: "New project description"
```

### 실행 설정

```yaml
execution:
  cores: 8                    # Snakemake 코어 수
  max_parallel: 2             # 동시 실행 프로젝트 수
  log_dir: "/tmp/logs"        # 로그 저장 경로
  extra_args: ""              # 추가 Snakemake 옵션
```

## 📊 실행 예시

### 예시 1: 모든 프로젝트 실행 (max_parallel=2)

```bash
$ python3 run_batch_analysis.py

2026-06-28 15:30:45 - INFO - ATAC-Seq DA Analysis 배치 실행 시작
2026-06-28 15:30:45 - INFO - 실행할 프로젝트 (5개):
2026-06-28 15:30:45 - INFO -   1. 2025-12-hiy-mouse-atac
2026-06-28 15:30:45 - INFO -   2. 2026-04-ben-mouse-atac
2026-06-28 15:30:45 - INFO -   3. 2025-09-hiy-human-atac
2026-06-28 15:30:45 - INFO -   4. 2026-04-pym-mouse-atac
2026-06-28 15:30:45 - INFO -   5. 2026-06-jjh-mouse-atac
2026-06-28 15:30:45 - INFO - [2025-12-hiy-mouse-atac] 시작...
2026-06-28 15:30:45 - INFO - [2026-04-ben-mouse-atac] 시작...
...
2026-06-28 15:45:30 - INFO - [2025-12-hiy-mouse-atac] ✅ 완료
2026-06-28 15:45:45 - INFO - [2026-04-ben-mouse-atac] ✅ 완료
...
2026-06-28 16:00:00 - INFO - 배치 실행 완료
2026-06-28 16:00:00 - INFO - 결과 요약:
2026-06-28 16:00:00 - INFO -   - 성공: 5/5
```

### 예시 2: 특정 프로젝트만 실행

```bash
$ python3 run_batch_analysis.py --project ljh --max-parallel 1

# ljh가 포함된 프로젝트만 순차 실행
# - 2025-12-hiy-mouse-atac
# - 2025-09-hiy-human-atac
```

## 📁 로그 파일

- **위치**: `/tmp/snakemake_batch_logs/`
- **파일명**: `batch_run_YYYYMMDD_HHMMSS.log` (전체 배치)
- **프로젝트별**: `snakemake_{project_name}_YYYYMMDD_HHMMSS.log`

로그 경로는 `projects_config.yaml`의 `execution.log_dir`에서 설정합니다.

## 🔧 고급 옵션

### Snakemake 추가 옵션 설정

```yaml
execution:
  extra_args: "--unlock"  # working directory 잠금 해제
```

여러 옵션:
```yaml
execution:
  extra_args: "--unlock --cores 16"
```

## ✨ 주요 기능

| 기능 | 설명 |
|------|------|
| **Config 기반 관리** | 프로젝트 추가/제거가 config 파일만 변경 |
| **병렬 실행** | `max_parallel`로 동시 실행 프로젝트 수 제어 |
| **선택적 실행** | `enabled: false`로 프로젝트 활성화/비활성화 |
| **필터링** | `--project` 옵션으로 특정 프로젝트만 실행 |
| **상세 로깅** | 프로젝트별 독립적인 로그 파일 |
| **종료 코드** | 성공 시 0, 실패 시 1 (CI/CD 통합용) |

## 🐛 문제 해결

### Config 파일을 찾을 수 없음

```bash
python3 run_batch_analysis.py --config /full/path/to/projects_config.yaml
```

### 특정 프로젝트만 디버깅

```bash
# dry-run으로 계획 확인
python3 run_batch_analysis.py --project ben --dry-run

# 실제 실행
python3 run_batch_analysis.py --project ben
```

### 프로젝트 목록 확인

```bash
python3 run_batch_analysis.py --list-projects
```

## 💡 활용 예시

### 1. 주간 정기 업데이트

```bash
# 매주 월요일 00:00에 실행 (cron)
0 0 * * 1 cd /home/ngs/ngs-pipeline/atac-seq-da-analysis && \
  python3 run_batch_analysis.py >> /var/log/atac_batch.log 2>&1
```

### 2. 파이프라인 업데이트 후 모든 프로젝트 재실행

```bash
# 코드 변경 후 모든 프로젝트 업데이트
python3 run_batch_analysis.py --max-parallel 3
```

### 3. 새로운 프로젝트 추가

```yaml
projects:
  # ... 기존 프로젝트들 ...
  
  - name: "2026-07-new-researcher-mouse"
    config_file: "config_2026_07_new.yaml"
    enabled: true
    description: "2026-07 New project"
```

그 후:
```bash
python3 run_batch_analysis.py --project new
```

## 📝 최종 체크리스트

- [ ] `projects_config.yaml` 설정 확인
- [ ] 모든 프로젝트의 config 파일 존재 확인
- [ ] `--list-projects`로 설정된 프로젝트 확인
- [ ] `--dry-run`으로 실행 계획 검증
- [ ] `max_parallel` 설정이 시스템 리소스에 적절한지 확인
- [ ] 실제 실행 후 로그 파일 확인
