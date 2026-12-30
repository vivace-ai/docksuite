@echo off
REM 윈도우용 실행 스크립트
python -m venv .venv
call .venv\Scripts\activate
pip install -q -r requirements.txt
echo → http://127.0.0.1:8000 을 브라우저에서 여세요
uvicorn app.main:app --reload --port 8000
