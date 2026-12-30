# DockSuite 컨테이너 이미지
#
# Cloudflare Containers는 linux/amd64 이미지만 받는다.
# 맥(애플 실리콘)에서 빌드해도 이 지시가 있으면 amd64로 만들어진다.
FROM --platform=linux/amd64 python:3.12-slim

# 파이썬 3.12를 쓰는 이유: rdkit 휠이 가장 안정적으로 제공되는 버전대다.

ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PIP_NO_CACHE_DIR=1

WORKDIR /app

# 의존성을 먼저 복사해서 설치한다.
# 코드만 고쳤을 때 이 레이어를 다시 받지 않도록(캐시) 순서를 이렇게 둔다.
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

# 애플리케이션 코드
COPY app/ ./app/
COPY static/ ./static/
COPY data/ligands.csv ./data/ligands.csv
COPY data/sample_structure.pdb ./data/sample_structure.pdb

# 구조 캐시를 쓸 디렉터리. 컨테이너가 잠들면 사라지므로 영구 저장은 아니다.
RUN mkdir -p data/cache

# Durable Object가 이 포트로 요청을 넘긴다. src/index.ts의 PORT와 같아야 한다.
EXPOSE 8080

# --reload는 개발용이므로 뺀다. 0.0.0.0으로 바인딩해야 컨테이너 밖에서 닿는다.
# 워커 1개: 작업 상태를 메모리(dict)에 들고 있어서 여러 워커로 나누면
# 진행률 폴링이 엉뚱한 워커로 가 깨진다.
CMD ["uvicorn", "app.main:app", "--host", "0.0.0.0", "--port", "8080", "--workers", "1"]
