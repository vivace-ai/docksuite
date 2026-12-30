"""DockSuite — 구조 기반 가상 스크리닝 워크벤치 (목업)

FastAPI 백엔드 + 정적 프런트엔드로 구성된 단일 서버 애플리케이션.

실행:
    pip install -r requirements.txt
    uvicorn app.main:app --reload --port 8000
    브라우저에서 http://127.0.0.1:8000 열기

API 문서는 http://127.0.0.1:8000/docs 에서 바로 확인할 수 있다.
"""

import csv
import os
from pathlib import Path

from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse, PlainTextResponse
from fastapi.staticfiles import StaticFiles

from app.models.schemas import (JobStatus, Ligand, PoseRequest,
                                ScreeningRequest)
from app.services import docking, interactions, rcsb

BASE_DIR = Path(__file__).resolve().parents[1]
STATIC_DIR = BASE_DIR / "static"
DATA_DIR = BASE_DIR / "data"

app = FastAPI(
    title="DockSuite API",
    description="RCSB PDB 구조를 받아 가상 스크리닝을 수행하는 목업 서버",
    version="0.1.0",
)


# ---------------------------------------------------------------------------
# 1단계 — 타깃 단백질 준비
# ---------------------------------------------------------------------------

@app.get("/api/structure/{pdb_id}", tags=["타깃"])
def get_structure(pdb_id: str):
    """RCSB에서 PDB 구조와 메타데이터를 받아 온다.

    좌표 텍스트가 꽤 길기 때문에 프런트엔드는 이 응답을 그대로
    3Dmol.js 뷰어에 넘겨 화면에 그린다.
    """
    if len(pdb_id) != 4:
        raise HTTPException(400, "PDB ID는 네 글자여야 합니다. 예: 1IEP")
    try:
        info = rcsb.fetch_structure(pdb_id)
    except RuntimeError as exc:
        raise HTTPException(502, str(exc))

    pocket = rcsb.guess_pocket_center(info["pdb_text"])
    info["suggested_center"] = pocket
    return info


@app.get("/api/structure/{pdb_id}/raw", response_class=PlainTextResponse, tags=["타깃"])
def get_structure_raw(pdb_id: str):
    """좌표만 평문으로 내려 준다 (뷰어가 따로 받아갈 때 사용)."""
    info = rcsb.fetch_structure(pdb_id)
    return info["pdb_text"]


@app.get("/api/structure/{pdb_id}/ligands", tags=["상호작용"])
def list_cocrystal_ligands(pdb_id: str):
    """구조 안에 들어 있는 공결정 리간드 목록을 돌려준다.

    물과 흔한 결정화 첨가물은 빼고, 원자 5개 이상인 그룹만 남긴다.
    당사슬(NAG 등)은 목록 뒤쪽으로 보낸다.
    """
    info = rcsb.fetch_structure(pdb_id)
    _, _, summary = interactions.parse_pdb(info["pdb_text"])
    for item in summary:
        comp = rcsb.fetch_chemcomp(item["resname"])
        item["chem_name"] = comp.get("name", "")
        item["formula"] = comp.get("formula", "")
    return summary


@app.get("/api/interactions/{pdb_id}", tags=["상호작용"])
def analyze_interactions(pdb_id: str, ligand: str = ""):
    """공결정 리간드와 단백질 사이의 상호작용·결합 에너지를 계산한다.

    실측 좌표를 쓰므로 거리와 각도는 실제 값이고, 에너지는 AutoDock Vina
    채점 함수로 직접 계산한 값이다. (도킹이 아니라 '채점만' 하는 것이라
    Vina의 score_only 모드와 같은 계산이다.)
    """
    info = rcsb.fetch_structure(pdb_id)
    _, ligands, summary = interactions.parse_pdb(info["pdb_text"])
    if not summary:
        raise HTTPException(404, "이 구조에는 분석할 공결정 리간드가 없습니다.")

    key = ligand or summary[0]["key"]
    if key not in ligands:
        raise HTTPException(404, f"{key} 리간드를 찾을 수 없습니다.")

    result = interactions.analyze_cocrystal(info["pdb_text"], key)
    result["pdb_id"] = info["pdb_id"]
    return result


# ---------------------------------------------------------------------------
# 2단계 — 리간드 라이브러리
# ---------------------------------------------------------------------------

@app.get("/api/library", tags=["리간드"])
def get_library():
    """동봉된 샘플 화합물 라이브러리를 읽어 돌려준다.

    실제로는 ZINC, ChEMBL, Enamine REAL 같은 데이터베이스에서
    SMILES 목록을 내려받아 같은 형식으로 쓰면 된다.
    """
    path = DATA_DIR / "ligands.csv"
    if not path.exists():
        return []
    rows = []
    with path.open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            rows.append({
                "ligand_id": row["ligand_id"],
                "name": row["name"],
                "smiles": row["smiles"],
                "note": row.get("note", ""),
            })
    return rows


# ---------------------------------------------------------------------------
# 3~4단계 — 스크리닝 실행과 결과 조회
# ---------------------------------------------------------------------------

@app.post("/api/jobs", tags=["스크리닝"])
def start_screening(req: ScreeningRequest):
    """스크리닝 작업을 등록하고 작업 ID를 돌려준다. 즉시 반환된다."""
    if not req.ligands:
        raise HTTPException(400, "리간드를 한 개 이상 선택해야 합니다.")

    info = rcsb.fetch_structure(req.pdb_id)
    job_id = docking.create_job(
        pdb_text=info["pdb_text"],
        pdb_id=req.pdb_id,
        grid=req.grid,
        ligands=req.ligands,
        exhaustiveness=req.exhaustiveness,
        num_modes=req.num_modes,
        engine="mock",
    )
    return {"job_id": job_id, "total": len(req.ligands)}


@app.get("/api/jobs/{job_id}", response_model=JobStatus, tags=["스크리닝"])
def get_job(job_id: str):
    """진행률 폴링용 엔드포인트. 프런트엔드가 1초마다 호출한다."""
    job = docking.get_job(job_id)
    if not job:
        raise HTTPException(404, "그런 작업 ID가 없습니다.")
    return job


@app.post("/api/pose", tags=["상호작용"])
def start_pose(req: PoseRequest):
    """화합물 하나를 실제로 도킹해 포즈와 상호작용을 구한다.

    SMILES에는 좌표가 없으므로 RDKit으로 3D 구조를 만들고, 그리드 박스
    안에서 위치·방향·토션을 바꿔 가며 Vina 점수가 가장 낮은 배치를 찾는다.
    수십 초가 걸리므로 작업 ID를 바로 돌려주고 진행률을 따로 조회한다.
    """
    # 공개 배포 시 CPU 비용 상한. 도킹은 탐색량에 비례해 CPU를 먹으므로,
    # 주소를 아는 누구나 호출할 수 있는 환경에서는 천장을 둔다.
    # 환경변수를 안 두면(로컬 실행) 제한하지 않는다.
    cap = os.environ.get("DOCKSUITE_MAX_EXHAUSTIVENESS", "").strip()
    exhaustiveness = req.exhaustiveness
    if cap.isdigit() and int(cap) > 0:
        exhaustiveness = min(exhaustiveness, int(cap))

    info = rcsb.fetch_structure(req.pdb_id)
    job_id = docking.create_pose_job(
        pdb_text=info["pdb_text"], pdb_id=req.pdb_id, grid=req.grid,
        ligand=req.ligand, exhaustiveness=exhaustiveness,
    )
    return {"job_id": job_id}


@app.get("/api/pose/{job_id}", tags=["상호작용"])
def get_pose(job_id: str):
    """도킹 작업의 진행률과 결과를 돌려준다."""
    job = docking.get_pose_job(job_id)
    if not job:
        raise HTTPException(404, "그런 작업 ID가 없습니다.")
    return job


@app.get("/api/jobs/{job_id}/csv", tags=["스크리닝"])
def export_csv(job_id: str):
    """결과를 CSV로 내려받는다."""
    job = docking.get_job(job_id)
    if not job or not job.get("results"):
        raise HTTPException(404, "아직 내려받을 결과가 없습니다.")

    out = DATA_DIR / f"results_{job_id}.csv"
    cols = ["rank", "ligand_id", "name", "affinity", "ligand_efficiency",
            "heavy_atoms", "mol_weight", "logp", "rmsd_ub", "smiles"]
    with out.open("w", newline="", encoding="utf-8-sig") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(job["results"])
    return FileResponse(out, filename=f"docksuite_{job_id}.csv", media_type="text/csv")


# ---------------------------------------------------------------------------
# 상태 확인 — 배포 환경(컨테이너)이 서버 기동 완료를 판단하는 데 쓴다
# ---------------------------------------------------------------------------

@app.get("/health", tags=["운영"])
def health():
    """서버가 요청을 받을 준비가 됐는지 알려 준다.

    Cloudflare Containers의 Durable Object가 컨테이너를 띄운 뒤 이 경로를
    반복 호출해서, 200이 올 때까지 기다렸다가 실제 요청을 넘긴다.
    정적 파일 마운트보다 앞에 있어야 가로채이지 않는다.
    """
    return {"status": "ok"}


# ---------------------------------------------------------------------------
# 정적 파일 서빙 — 반드시 API 경로 등록 뒤에 와야 한다
# ---------------------------------------------------------------------------

app.mount("/", StaticFiles(directory=STATIC_DIR, html=True), name="static")
