#!/usr/bin/env bash
# 맥/리눅스용 실행 스크립트
set -e
python3 -m venv .venv 2>/dev/null || true
source .venv/bin/activate
pip install -q -r requirements.txt
echo "→ http://127.0.0.1:8000 을 브라우저에서 여세요"
uvicorn app.main:app --reload --port 8000
