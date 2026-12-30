"""도킹 엔진 어댑터

목업 단계에서는 실제 도킹을 돌리지 않고 '그럴듯한' 점수를 만들어 낸다.
대신 실제 엔진으로 갈아 끼울 수 있도록 인터페이스를 동일하게 맞춰 두었다.

    MockEngine  -> 지금 쓰는 가짜 엔진 (설치 없이 화면 확인용)
    VinaEngine  -> AutoDock Vina 연동 자리 (아래 run_vina 주석 참고)

실전으로 바꿀 때 손댈 곳은 DockingEngine.dock_one() 하나뿐이다.
"""

from __future__ import annotations

import hashlib
import math
import random
import re
import threading
import time
import uuid
from typing import Dict, List

from app.models.schemas import GridBox, Ligand, PoseResult

# ---------------------------------------------------------------------------
# 분자 기술자 계산
#
# RDKit이 설치돼 있으면 RDKit의 정확한 값을 쓰고, 없으면 글자 수를 세는
# 아주 거친 근사로 대신한다. 목업을 추가 설치 없이 띄울 수 있게 하기 위한
# 장치이지, 근사값이 쓸 만해서가 아니다.
#   pip install rdkit
# ---------------------------------------------------------------------------

try:
    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")  # SMILES 경고가 콘솔을 덮지 않도록
    HAS_RDKIT = True
except ImportError:
    HAS_RDKIT = False

# SMILES 문자열에서 원자 기호를 대략적으로 세기 위한 원자량 표
ATOMIC_WEIGHT = {
    "C": 12.011, "N": 14.007, "O": 15.999, "S": 32.06,
    "F": 18.998, "Cl": 35.45, "Br": 79.904, "I": 126.90, "P": 30.974,
}


def descriptors(smiles: str) -> dict:
    """무거운 원자 수, 분자량, logP를 돌려준다.

    RDKit이 있으면 정확한 값, 없으면 근사값을 쓴다.
    반환 키에 'approx'를 담아 어느 쪽인지 알 수 있게 했다.
    """
    if HAS_RDKIT:
        mol = Chem.MolFromSmiles(smiles)
        if mol is not None:
            return {
                "heavy_atoms": max(mol.GetNumHeavyAtoms(), 1),
                "mol_weight": round(Descriptors.MolWt(mol), 2),
                "logp": round(Crippen.MolLogP(mol), 2),
                "approx": False,
            }
    return _rough_descriptors(smiles)


def _rough_descriptors(smiles: str) -> dict:
    """RDKit 없이 SMILES 글자를 세어 기술자를 어림한다 (정확하지 않음)."""
    tokens = re.findall(r"Cl|Br|[CNOSFIPcnops]", smiles)
    heavy = len(tokens)
    mw, carbons, polar = 0.0, 0, 0
    for t in tokens:
        key = t if t in ATOMIC_WEIGHT else t.upper()
        if key == "C":
            carbons += 1
        if key in ("N", "O", "S"):
            polar += 1
        mw += ATOMIC_WEIGHT.get(key, 12.0)
    # 수소는 무거운 원자당 평균 1개 정도로 잡아 더해 준다
    mw += heavy * 1.008

    # 탄소 비율로 소수성을 가늠하는 거친 식. 분자가 커져도 값이
    # 터무니없이 커지지 않도록 비율 기반으로 두고 범위를 제한한다.
    frac_c = carbons / max(heavy, 1)
    logp = 6.0 * frac_c - 2.2 * (polar / max(heavy, 1)) * 3 - 1.0
    logp = max(-3.0, min(7.0, logp))

    return {
        "heavy_atoms": max(heavy, 1),
        "mol_weight": round(mw, 2),
        "logp": round(logp, 2),
        "approx": True,
    }


class DockingEngine:
    """도킹 엔진 공통 인터페이스"""

    name = "base"

    def dock_one(self, pdb_text: str, grid: GridBox, ligand: Ligand,
                 exhaustiveness: int, num_modes: int) -> dict:
        raise NotImplementedError


class MockEngine(DockingEngine):
    """설치 없이 돌아가는 모의 엔진

    같은 입력에는 항상 같은 결과가 나오도록 SMILES 해시를 난수 씨앗으로 쓴다.
    (수업 중 화면을 다시 띄워도 결과가 바뀌지 않아야 설명하기 편하다.)
    """

    name = "mock"

    def dock_one(self, pdb_text, grid, ligand, exhaustiveness, num_modes):
        desc = descriptors(ligand.smiles)
        seed = int(hashlib.md5(ligand.smiles.encode()).hexdigest()[:8], 16)
        rng = random.Random(seed)

        # 실제 Vina 점수는 대략 -4 ~ -12 kcal/mol 범위에 들어온다.
        # 무거운 원자가 많을수록, 소수성이 적당할수록 점수가 좋아지는 경향을 흉내 낸다.
        size_term = -1.9 * math.log(desc["heavy_atoms"] + 1)
        logp_term = -0.45 * max(0.0, 4.0 - abs(desc["logp"] - 3.0))
        noise = rng.uniform(-0.9, 0.9)
        affinity = round(max(-13.5, min(-3.2, size_term + logp_term + noise)), 2)

        # 탐색 강도를 올리면 결과가 조금 더 좋아지는 효과도 흉내 낸다
        affinity = round(affinity - 0.03 * (exhaustiveness - 8), 2)

        time.sleep(0.12)  # 계산하는 듯한 지연 — 진행바를 보여 주기 위한 장치

        return {
            "affinity": affinity,
            "rmsd_lb": 0.0,
            "rmsd_ub": round(rng.uniform(0.8, 3.4), 2),
            "heavy_atoms": desc["heavy_atoms"],
            "mol_weight": desc["mol_weight"],
            "logp": desc["logp"],
        }


class VinaEngine(DockingEngine):
    """AutoDock Vina 연동 자리 (현재는 비활성)

    실제로 돌리려면 아래 순서가 필요하다.
      1. 단백질 준비 : PDBFixer로 결측 원자·수소 보충 → Meeko로 PDBQT 변환
      2. 리간드 준비 : RDKit으로 SMILES → 3D 좌표 생성 → Meeko로 PDBQT 변환
      3. 도킹 실행   : vina --receptor rec.pdbqt --ligand lig.pdbqt \
                            --center_x .. --size_x .. --exhaustiveness 8
      4. 결과 파싱   : 출력 테이블의 affinity, rmsd 열을 읽는다

    파이썬 바인딩(`pip install vina`)을 쓰면 subprocess 없이 바로 호출할 수도 있다.
    """

    name = "vina"

    def dock_one(self, pdb_text, grid, ligand, exhaustiveness, num_modes):
        raise NotImplementedError(
            "Vina 엔진은 아직 연결되지 않았습니다. app/services/docking.py 주석을 보세요."
        )


# ---------------------------------------------------------------------------
# 작업 큐 — 메모리에만 저장하는 아주 단순한 형태
# 실제 서비스라면 Celery + Redis, 또는 RQ 같은 큐를 쓴다.
# ---------------------------------------------------------------------------

_JOBS: Dict[str, dict] = {}
_LOCK = threading.Lock()

ENGINES = {"mock": MockEngine(), "vina": VinaEngine()}


def create_job(pdb_text: str, pdb_id: str, grid: GridBox, ligands: List[Ligand],
               exhaustiveness: int, num_modes: int, engine: str = "mock") -> str:
    """작업을 등록하고 백그라운드 스레드에서 실행한다. 작업 ID를 돌려준다."""
    job_id = uuid.uuid4().hex[:12]
    with _LOCK:
        _JOBS[job_id] = {
            "job_id": job_id,
            "state": "queued",
            "progress": 0.0,
            "message": "대기 중",
            "total": len(ligands),
            "finished": 0,
            "results": None,
            "pdb_id": pdb_id,
        }

    worker = threading.Thread(
        target=_run_job,
        args=(job_id, pdb_text, grid, ligands, exhaustiveness, num_modes, engine),
        daemon=True,
    )
    worker.start()
    return job_id


def _run_job(job_id, pdb_text, grid, ligands, exhaustiveness, num_modes, engine_name):
    """실제 스크리닝 루프 — 리간드를 하나씩 도킹하고 진행률을 갱신한다."""
    engine = ENGINES.get(engine_name, ENGINES["mock"])
    rows = []
    try:
        _update(job_id, state="running", message=f"{engine.name} 엔진으로 도킹 시작")

        for idx, lig in enumerate(ligands, start=1):
            out = engine.dock_one(pdb_text, grid, lig, exhaustiveness, num_modes)
            le = round(-out["affinity"] / out["heavy_atoms"], 3)  # 리간드 효율
            rows.append({
                "ligand_id": lig.ligand_id,
                "name": lig.name,
                "smiles": lig.smiles,
                "ligand_efficiency": le,
                **out,
            })
            _update(
                job_id,
                finished=idx,
                progress=idx / max(len(ligands), 1),
                message=f"{idx}/{len(ligands)} — {lig.name}",
            )

        # 친화도가 낮을수록(음수가 클수록) 좋으므로 오름차순 정렬
        rows.sort(key=lambda r: r["affinity"])
        results = [PoseResult(rank=i, **r).model_dump() for i, r in enumerate(rows, start=1)]
        _update(job_id, state="done", progress=1.0,
                message="완료", results=results)

    except Exception as exc:  # 어떤 실패든 상태로 남겨 화면에 보여 준다
        _update(job_id, state="failed", message=f"실패: {exc}")


def _update(job_id: str, **fields):
    with _LOCK:
        if job_id in _JOBS:
            _JOBS[job_id].update(fields)


def get_job(job_id: str):
    with _LOCK:
        job = _JOBS.get(job_id)
        return dict(job) if job else None


# ---------------------------------------------------------------------------
# 포즈 생성 작업 — 화합물 하나를 실제로 도킹해 상호작용까지 구한다
#
# 스크리닝과 달리 수십 초가 걸리므로, 사용자가 고른 화합물 하나에 대해
# 필요할 때만 돌린다.
# ---------------------------------------------------------------------------

_POSE_JOBS: Dict[str, dict] = {}
_POCKET_CACHE: Dict[str, object] = {}


def create_pose_job(pdb_text: str, pdb_id: str, grid: GridBox, ligand: Ligand,
                    exhaustiveness: int = 8) -> str:
    """화합물 하나를 도킹하는 작업을 등록한다. 작업 ID를 돌려준다."""
    job_id = uuid.uuid4().hex[:12]
    with _LOCK:
        _POSE_JOBS[job_id] = {
            "job_id": job_id, "state": "queued", "progress": 0.0,
            "message": "대기 중", "ligand": ligand.name, "result": None,
        }
    threading.Thread(
        target=_run_pose_job,
        args=(job_id, pdb_text, pdb_id, grid, ligand, exhaustiveness),
        daemon=True,
    ).start()
    return job_id


def _pose_update(job_id: str, **fields):
    with _LOCK:
        if job_id in _POSE_JOBS:
            _POSE_JOBS[job_id].update(fields)


def _run_pose_job(job_id, pdb_text, pdb_id, grid, ligand, exhaustiveness):
    from app.services import interactions as ix
    from app.services import posing

    try:
        if not posing.HAS_RDKIT:
            raise RuntimeError("RDKit이 없어 3D 구조를 만들 수 없습니다. "
                               "pip install rdkit 로 설치하세요.")

        _pose_update(job_id, state="running", progress=0.05,
                     message="포켓을 준비하는 중")

        # 같은 구조·같은 박스라면 포켓 계산을 다시 하지 않는다
        key = (f"{pdb_id}|{grid.center_x:.2f},{grid.center_y:.2f},"
               f"{grid.center_z:.2f}|{grid.size_x}x{grid.size_y}x{grid.size_z}")
        pocket = _POCKET_CACHE.get(key)
        if pocket is None:
            protein, _, _ = ix.parse_pdb(pdb_text)
            pocket = posing.Pocket(
                protein,
                (grid.center_x, grid.center_y, grid.center_z),
                (grid.size_x, grid.size_y, grid.size_z),
            )
            _POCKET_CACHE[key] = pocket

        _pose_update(job_id, progress=0.12, message="3D 구조를 만드는 중")
        lig = posing.prepare(ligand.smiles)
        if lig is None:
            raise RuntimeError(f"{ligand.name}의 3D 구조를 만들지 못했습니다.")

        def on_progress(done, total):
            _pose_update(job_id, progress=0.15 + 0.75 * done / max(total, 1),
                         message=f"도킹 탐색 {done}/{total}")

        _pose_update(job_id, progress=0.15, message="도킹 탐색 시작")
        # 슬라이더 값(1~32)을 실제 탐색 횟수로 늘려 쓴다. 탐색량이
        # 포즈 정확도를 거의 결정하므로 기본값(8)에서도 충분히 넓게 잡는다.
        out = posing.dock_parallel(lig, pocket,
                                   exhaustiveness=exhaustiveness * 20,
                                   seed=abs(hash(ligand.smiles)) % 10000,
                                   progress=on_progress)
        if not out.get("ok"):
            raise RuntimeError("포즈를 찾지 못했습니다.")

        _pose_update(job_id, progress=0.93, message="상호작용을 분석하는 중")
        result = posing.analyze_pose(lig, out["xyz"], pocket,
                                     resname=(ligand.ligand_id or "LIG")[-3:])
        result.update({
            "ligand_id": ligand.ligand_id, "name": ligand.name,
            "smiles": ligand.smiles,
            "intra_energy": out.get("intra_energy"),
            "exhaustiveness": out.get("exhaustiveness"),
        })
        _pose_update(job_id, state="done", progress=1.0, message="완료",
                     result=result)
    except Exception as exc:
        _pose_update(job_id, state="failed", progress=1.0,
                     message=f"실패: {exc}")


def get_pose_job(job_id: str):
    with _LOCK:
        job = _POSE_JOBS.get(job_id)
        return dict(job) if job else None
