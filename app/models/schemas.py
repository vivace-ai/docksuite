"""API 요청·응답 데이터 모델 정의

Pydantic 모델을 쓰면 FastAPI가 자동으로 입력값을 검증하고
/docs 경로에 API 문서를 만들어 준다.
"""

from typing import List, Optional
from pydantic import BaseModel, Field


class GridBox(BaseModel):
    """도킹 탐색 공간(그리드 박스) 정의

    center_*  : 박스 중심 좌표 (옹스트롬, Å)
    size_*    : 박스 한 변의 길이 (Å) — 보통 20~25 Å 사이를 쓴다
    """

    center_x: float = 0.0
    center_y: float = 0.0
    center_z: float = 0.0
    size_x: float = Field(default=22.0, gt=0)
    size_y: float = Field(default=22.0, gt=0)
    size_z: float = Field(default=22.0, gt=0)


class Ligand(BaseModel):
    """스크리닝 대상 화합물 하나"""

    ligand_id: str
    name: str
    smiles: str


class ScreeningRequest(BaseModel):
    """가상 스크리닝 작업 요청 본문"""

    pdb_id: str = Field(..., min_length=4, max_length=4)
    grid: GridBox
    ligands: List[Ligand]
    exhaustiveness: int = Field(default=8, ge=1, le=32)  # 탐색 강도 (Vina 옵션)
    num_modes: int = Field(default=9, ge=1, le=20)       # 포즈 개수


class PoseRequest(BaseModel):
    """화합물 하나를 도킹해 상호작용을 구하는 요청"""

    pdb_id: str = Field(..., min_length=4, max_length=4)
    grid: GridBox
    ligand: Ligand
    exhaustiveness: int = Field(default=8, ge=1, le=32)


class PoseResult(BaseModel):
    """리간드 하나의 도킹 결과 한 줄"""

    rank: int
    ligand_id: str
    name: str
    smiles: str
    affinity: float          # 결합 친화도 추정치 (kcal/mol, 낮을수록 좋음)
    rmsd_lb: float           # 최상위 포즈 대비 RMSD 하한
    rmsd_ub: float           # 최상위 포즈 대비 RMSD 상한
    ligand_efficiency: float # LE = -affinity / 무거운 원자 수
    heavy_atoms: int
    mol_weight: float
    logp: float


class JobStatus(BaseModel):
    """작업 진행 상황 조회 응답"""

    job_id: str
    state: str               # queued | running | done | failed
    progress: float          # 0.0 ~ 1.0
    message: str
    total: int
    finished: int
    results: Optional[List[PoseResult]] = None
