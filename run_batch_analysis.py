#!/usr/bin/env python3
"""
ATAC-Seq DA Analysis Batch Execution Script
============================================================
여러 프로젝트를 병렬로 실행하는 스크립트
Config 파일(projects_config.yaml)에서 프로젝트 리스트를 읽어 실행

Usage:
    python3 run_batch_analysis.py                    # 기본 실행
    python3 run_batch_analysis.py --config custom_config.yaml
    python3 run_batch_analysis.py --project ben      # 특정 프로젝트만
    python3 run_batch_analysis.py --dry-run          # dry-run 모드
    python3 run_batch_analysis.py --max-parallel 3   # 동시 실행 개수 override
"""

import os
import sys
import yaml
import subprocess
import argparse
import logging
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from typing import Dict, List, Optional


def setup_logging(log_dir: str) -> logging.Logger:
    """로깅 설정"""
    Path(log_dir).mkdir(parents=True, exist_ok=True)

    log_file = os.path.join(log_dir, f"batch_run_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log")

    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler(log_file),
            logging.StreamHandler()
        ]
    )

    logger = logging.getLogger(__name__)
    return logger


def load_config(config_path: str) -> Dict:
    """프로젝트 설정 파일 읽기"""
    with open(config_path, 'r') as f:
        config = yaml.safe_load(f)
    return config


def run_snakemake(project: Dict, config_dir: str, cores: int, extra_args: str, logger) -> tuple:
    """
    개별 프로젝트 Snakemake 실행

    Returns:
        (project_name, success, log_file)
    """
    project_name = project['name']
    config_file = project['config_file']
    config_path = os.path.join(config_dir, config_file)

    if not os.path.exists(config_path):
        logger.error(f"Config file not found: {config_path}")
        return (project_name, False, None)

    # 프로젝트별 로그 파일
    log_file = os.path.join(
        Path(config_dir).parent,
        'logs',
        f"snakemake_{project_name}_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"
    )
    Path(log_file).parent.mkdir(parents=True, exist_ok=True)

    logger.info(f"[{project_name}] 시작...")

    # Snakemake 명령 구성
    cmd = [
        'snakemake',
        '--configfile', config_path,
        '--cores', str(cores)
    ]

    if extra_args:
        cmd.extend(extra_args.split())

    try:
        with open(log_file, 'w') as f:
            result = subprocess.run(
                cmd,
                cwd=Path(config_dir).parent,
                stdout=f,
                stderr=subprocess.STDOUT,
                timeout=3600  # 1시간 timeout
            )

        if result.returncode == 0:
            logger.info(f"[{project_name}] ✅ 완료")
            return (project_name, True, log_file)
        else:
            logger.error(f"[{project_name}] ❌ 실패 (exit code: {result.returncode})")
            return (project_name, False, log_file)

    except subprocess.TimeoutExpired:
        logger.error(f"[{project_name}] ❌ 타임아웃 (1시간 초과)")
        return (project_name, False, log_file)
    except Exception as e:
        logger.error(f"[{project_name}] ❌ 에러: {e}")
        return (project_name, False, log_file)


def main():
    parser = argparse.ArgumentParser(
        description='ATAC-Seq DA Analysis 배치 실행 스크립트',
        epilog='예시: python3 run_batch_analysis.py --project ben --max-parallel 2'
    )

    parser.add_argument(
        '--config',
        default='projects_config.yaml',
        help='프로젝트 설정 파일 (기본: projects_config.yaml)'
    )

    parser.add_argument(
        '--project',
        help='특정 프로젝트만 실행 (프로젝트 name으로 필터링)'
    )

    parser.add_argument(
        '--max-parallel',
        type=int,
        help='동시 실행 프로젝트 수 override (설정 파일 값 무시)'
    )

    parser.add_argument(
        '--dry-run',
        action='store_true',
        help='Snakemake dry-run 모드'
    )

    parser.add_argument(
        '--list-projects',
        action='store_true',
        help='설정된 프로젝트 목록 표시 후 종료'
    )

    args = parser.parse_args()

    # Config 파일 로드
    if not os.path.exists(args.config):
        print(f"❌ Config 파일을 찾을 수 없습니다: {args.config}")
        sys.exit(1)

    config = load_config(args.config)

    # 로깅 설정
    log_dir = config['execution'].get('log_dir', '/tmp/snakemake_batch_logs')
    logger = setup_logging(log_dir)

    logger.info("=" * 60)
    logger.info("ATAC-Seq DA Analysis 배치 실행 시작")
    logger.info("=" * 60)

    # 프로젝트 필터링
    projects = config['projects']
    enabled_projects = [p for p in projects if p.get('enabled', True)]

    if args.project:
        enabled_projects = [p for p in enabled_projects if args.project in p['name']]
        if not enabled_projects:
            logger.error(f"'{args.project}'와 일치하는 프로젝트가 없습니다.")
            sys.exit(1)

    # 프로젝트 목록 출력
    logger.info(f"\n실행할 프로젝트 ({len(enabled_projects)}개):")
    for i, p in enumerate(enabled_projects, 1):
        logger.info(f"  {i}. {p['name']} - {p.get('description', '')}")

    if args.list_projects:
        logger.info("\n프로젝트 목록 조회 완료.")
        sys.exit(0)

    # 실행 설정
    cores = config['execution']['cores']
    max_parallel = args.max_parallel or config['execution'].get('max_parallel', 2)
    extra_args = config['execution'].get('extra_args', '')

    if args.dry_run:
        extra_args = '--dry-run ' + extra_args

    logger.info(f"\n실행 설정:")
    logger.info(f"  - 코어: {cores}")
    logger.info(f"  - 최대 병렬: {max_parallel}")
    logger.info(f"  - 추가 옵션: {extra_args.strip() or '없음'}")
    logger.info("")

    # 배치 실행
    config_dir = os.path.dirname(args.config) or 'configs'
    results = {}

    with ThreadPoolExecutor(max_workers=max_parallel) as executor:
        futures = {
            executor.submit(
                run_snakemake,
                project,
                config_dir,
                cores,
                extra_args,
                logger
            ): project['name']
            for project in enabled_projects
        }

        for future in as_completed(futures):
            project_name, success, log_file = future.result()
            results[project_name] = (success, log_file)

    # 결과 요약
    logger.info("\n" + "=" * 60)
    logger.info("배치 실행 완료")
    logger.info("=" * 60)

    success_count = sum(1 for success, _ in results.values() if success)
    total_count = len(results)

    logger.info(f"\n결과 요약:")
    logger.info(f"  - 성공: {success_count}/{total_count}")
    logger.info(f"  - 실패: {total_count - success_count}/{total_count}")

    logger.info(f"\n상세 결과:")
    for project_name, (success, log_file) in results.items():
        status = "✅ 성공" if success else "❌ 실패"
        logger.info(f"  {project_name}: {status}")
        if log_file:
            logger.info(f"    로그: {log_file}")

    # 종료 코드
    exit_code = 0 if success_count == total_count else 1
    logger.info(f"\n로그 파일: {log_dir}")
    sys.exit(exit_code)


if __name__ == '__main__':
    main()
