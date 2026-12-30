"""단백질–리간드 상호작용 분석과 결합 에너지 계산

두 가지를 한다.

  1. 에너지  : AutoDock Vina 채점 함수를 그대로 구현해 결합 자유에너지를
               추정하고, 잔기별로 기여도를 쪼개 보여 준다.
  2. 상호작용: 기하학적 기준(거리·각도)으로 수소결합, 소수성 접촉,
               π-스태킹, 염다리, 할로젠 결합, 금속 배위를 찾아낸다.

── Vina 채점 함수 ──────────────────────────────────────────────────
Trott & Olson (2010), J. Comput. Chem. 31:455. 모든 항은 두 원자의
'표면 거리' d = r − (R_i + R_j) 로 계산한다. R은 Vina의 X-S 반지름이다.

    gauss1       exp(−(d/0.5)²)                      가중치 −0.0356
    gauss2       exp(−((d−3)/2)²)                    가중치 −0.00516
    repulsion    d² (d < 0일 때만)                   가중치  0.840
    hydrophobic  d<0.5 → 1, d>1.5 → 0, 사이는 선형   가중치 −0.0351
    hbond        d<−0.7 → 1, d>0 → 0, 사이는 선형    가중치 −0.587

    ΔG = Σ(가중치 × 항) / (1 + 0.0585 × 회전가능결합수)

이 값은 '실제로 계산한' 에너지지만, Vina 자체가 경험적 채점 함수라
실험 결합상수와는 평균 2~3 kcal/mol 정도 차이가 난다. 순위를 매기는
용도이지 절대값을 믿을 수치는 아니다.
"""

from __future__ import annotations

import math
from typing import List, Optional

import numpy as np

# ── Vina 채점 함수 상수 ──────────────────────────────────────────────
W_GAUSS1, W_GAUSS2, W_REPULSION = -0.035579, -0.005156, 0.840245
W_HYDROPHOBIC, W_HBOND = -0.035069, -0.587439
W_ROT = 0.0585          # 회전가능결합 보정
CUTOFF = 8.0            # 이 거리를 넘는 원자쌍은 무시 (Å)

# Vina X-S 반지름 (Å)
VDW_RADII = {
    "C": 1.9, "N": 1.8, "O": 1.7, "S": 2.0, "P": 2.1,
    "F": 1.5, "CL": 1.8, "BR": 2.0, "I": 2.2,
    "FE": 1.2, "ZN": 1.2, "MG": 1.2, "MN": 1.2, "CA": 1.2,
    "CU": 1.2, "NA": 1.2, "K": 1.2, "CO": 1.2, "NI": 1.2,
}
METALS = {"FE", "ZN", "MG", "MN", "CA", "CU", "NA", "K", "CO", "NI", "CD", "HG"}
HALOGENS = {"CL", "BR", "I"}

# 기하학적 판정 기준 (PLIP / ProLIF에서 널리 쓰는 값)
D_HBOND = 3.5           # 공여체–수용체 중원자 거리 상한 (Å)
D_HBOND_MIN = 2.2       # 이보다 가까우면 충돌로 본다
D_HYDROPHOBIC = 4.0     # 소수성 탄소끼리의 접촉 상한
D_SALT = 4.0            # 염다리 (전하 중심 간 거리)
D_PISTACK = 5.5         # 방향족 고리 중심 간 거리
D_PICATION = 6.0
D_HALOGEN = 4.0
D_METAL = 2.8

# 결정화 첨가물·용매 — 포켓 분석에서 제외한다
SOLVENTS = {"HOH", "DOD", "SO4", "PO4", "GOL", "EDO", "PEG", "MPD", "ACT",
            "DMS", "TRS", "MES", "EPE", "FMT", "CL", "NA", "MG", "ZN", "CA", "K"}
# 당사슬 — 단백질에 공유결합돼 있어 결합 포켓 분석 대상이 아니다
GLYCANS = {"NAG", "NDG", "MAN", "BMA", "FUC", "FUL", "GAL", "GLC", "BGC",
           "XYS", "SIA", "NGA"}

# 단백질 쪽 방향족 고리 (잔기명 → 고리를 이루는 원자 이름)
AROMATIC_RINGS = {
    "PHE": [["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]],
    "TYR": [["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]],
    "HIS": [["CG", "ND1", "CD2", "CE1", "NE2"]],
    "TRP": [["CG", "CD1", "CD2", "NE1", "CE2"],
            ["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"]],
}
# 하전 그룹 (잔기명 → (원자 이름들, 전하 부호))
CHARGED_GROUPS = {
    "ASP": (["OD1", "OD2"], -1),
    "GLU": (["OE1", "OE2"], -1),
    "LYS": (["NZ"], +1),
    "ARG": (["NE", "NH1", "NH2"], +1),
    "HIS": (["ND1", "NE2"], +1),      # 생리 pH에서 일부만 양전하
}
# 수소결합 공여체가 될 수 없는 (수소가 붙지 않는) 산소 — 수용체 전용
BACKBONE_ACCEPTOR_ONLY = {"O", "OXT"}


# ---------------------------------------------------------------------------
# PDB 파싱
# ---------------------------------------------------------------------------

class AtomSet:
    """원자 묶음 하나를 numpy 배열로 들고 있는 그릇.

    좌표 계산은 전부 벡터 연산으로 하므로 리스트가 아니라 배열로 둔다.
    """

    __slots__ = ("xyz", "element", "radius", "name", "resname", "chain",
                 "resseq", "label", "hydrophobic", "donor", "acceptor")

    def __init__(self, records: List[dict]):
        self.xyz = np.array([[r["x"], r["y"], r["z"]] for r in records],
                            dtype=np.float64).reshape(-1, 3)
        self.element = [r["element"] for r in records]
        self.name = [r["name"] for r in records]
        self.resname = [r["resname"] for r in records]
        self.chain = [r["chain"] for r in records]
        self.resseq = [r["resseq"] for r in records]
        self.radius = np.array([VDW_RADII.get(e, 1.9) for e in self.element])
        self.label = [f"{rn}{rs}{(':' + ch) if ch else ''}"
                      for rn, rs, ch in zip(self.resname, self.resseq, self.chain)]
        # 수소결합·소수성 판정 플래그는 연결 관계를 본 뒤 채운다
        n = len(records)
        self.hydrophobic = np.zeros(n, dtype=bool)
        self.donor = np.zeros(n, dtype=bool)
        self.acceptor = np.zeros(n, dtype=bool)
        self._classify()

    def __len__(self):
        return self.xyz.shape[0]

    def _classify(self):
        """원자 종류를 가린다.

        소수성 탄소 : N/O와 결합하지 않은 탄소, 그리고 할로젠
        수소결합    : N은 공여체이자 수용체, O는 수용체(주사슬 C=O는 수용체 전용)
        PDB 파일에는 보통 수소가 없으므로 중원자 거리만으로 판정한다.
        """
        if len(self) == 0:
            return
        polar_idx = [i for i, e in enumerate(self.element) if e in ("N", "O")]
        polar_xyz = self.xyz[polar_idx] if polar_idx else np.zeros((0, 3))

        for i, e in enumerate(self.element):
            if e == "C":
                # 1.8 Å 안에 N이나 O가 있으면 극성 탄소로 보고 소수성에서 뺀다
                if len(polar_xyz):
                    d = np.linalg.norm(polar_xyz - self.xyz[i], axis=1)
                    self.hydrophobic[i] = not np.any(d < 1.8)
                else:
                    self.hydrophobic[i] = True
            elif e in HALOGENS or e == "F":
                self.hydrophobic[i] = True
            elif e == "N":
                self.donor[i] = True
                self.acceptor[i] = True
            elif e == "O":
                self.acceptor[i] = True
                self.donor[i] = self.name[i] not in BACKBONE_ACCEPTOR_ONLY
            elif e == "S":
                self.acceptor[i] = True

    def subset(self, idx) -> "AtomSet":
        out = AtomSet.__new__(AtomSet)
        idx = np.asarray(idx)
        out.xyz = self.xyz[idx]
        out.radius = self.radius[idx]
        out.hydrophobic = self.hydrophobic[idx]
        out.donor = self.donor[idx]
        out.acceptor = self.acceptor[idx]
        for f in ("element", "name", "resname", "chain", "resseq", "label"):
            setattr(out, f, [getattr(self, f)[i] for i in idx])
        return out


def _element_of(line: str, name: str) -> str:
    """PDB 줄에서 원소 기호를 읽는다. 77~78칸이 비어 있으면 원자 이름으로 추정."""
    el = line[76:78].strip().upper()
    if el:
        return el
    # 원자 이름 앞 두 글자가 CL, BR 같은 두 글자 원소인지 먼저 본다
    nm = name.strip().upper()
    if nm[:2] in ("CL", "BR", "FE", "ZN", "MG", "MN", "NA", "CU", "NI", "CO"):
        return nm[:2]
    return nm[0] if nm else "C"


def parse_pdb(pdb_text: str):
    """PDB 텍스트를 단백질 원자와 헤테로 그룹으로 나눠 읽는다.

    반환: (단백질 AtomSet, {그룹키: AtomSet}, [그룹 요약])
    그룹키는 "1AG:A:601" 처럼 잔기명:체인:번호 형태다.
    """
    prot_records: List[dict] = []
    het_groups: dict = {}

    for line in pdb_text.splitlines():
        tag = line[:6]
        if tag not in ("ATOM  ", "HETATM"):
            continue
        # altLoc이 있으면 첫 번째 것만 쓴다 (A 또는 공백)
        if line[16:17].strip() not in ("", "A"):
            continue
        name = line[12:16].strip()
        element = _element_of(line, name)
        if element == "H" or element == "D":
            continue
        try:
            rec = {
                "name": name,
                "element": element,
                "resname": line[17:20].strip(),
                "chain": line[21:22].strip(),
                "resseq": line[22:26].strip(),
                "x": float(line[30:38]), "y": float(line[38:46]), "z": float(line[46:54]),
            }
        except ValueError:
            continue

        if tag == "ATOM  ":
            prot_records.append(rec)
        else:
            if rec["resname"] in ("HOH", "DOD"):
                continue
            key = f'{rec["resname"]}:{rec["chain"]}:{rec["resseq"]}'
            het_groups.setdefault(key, []).append(rec)

    # 헤테로 그룹을 '단독 금속 이온'과 '리간드 후보'로 나눈다.
    # 금속이 든 보조인자(헴 등)는 통째로 리간드로 둬야 한다. 금속 원자만
    # 떼어 단백질 쪽에 붙이면 보조인자가 자기 자신과 배위하는 것으로 잡힌다.
    for key, recs in list(het_groups.items()):
        resname = key.split(":")[0]
        lone_ion = len(recs) <= 2 and all(r["element"] in METALS for r in recs)
        if lone_ion:
            prot_records.extend(recs)       # 단백질의 일부로 본다
            del het_groups[key]
        elif resname in SOLVENTS:
            del het_groups[key]

    protein = AtomSet(prot_records)
    ligands = {k: AtomSet(v) for k, v in het_groups.items() if len(v) >= 5}

    summary = []
    for k, v in ligands.items():
        resname = k.split(":")[0]
        summary.append({
            "key": k,
            "resname": resname,
            "chain": k.split(":")[1],
            "resseq": k.split(":")[2],
            "num_atoms": len(v),
            "is_glycan": resname in GLYCANS,
            "center": [round(float(c), 3) for c in v.xyz.mean(axis=0)],
        })
    # 당사슬은 보통 분석 대상이 아니므로 뒤로 보내고, 큰 리간드를 앞에 둔다
    summary.sort(key=lambda d: (d["is_glycan"], -d["num_atoms"]))
    return protein, ligands, summary


# ---------------------------------------------------------------------------
# Vina 채점 함수
# ---------------------------------------------------------------------------

def vina_terms(lig: AtomSet, prot: AtomSet):
    """리간드–단백질 원자쌍마다 Vina 다섯 항을 계산한다.

    반환: (쌍별 에너지 행렬 (리간드수 × 단백질수), 항별 합계 dict)
    행렬을 그대로 돌려주므로 잔기별로 더하면 기여도 분해가 된다.
    """
    if len(lig) == 0 or len(prot) == 0:
        return np.zeros((0, 0)), {k: 0.0 for k in
                                  ("gauss1", "gauss2", "repulsion", "hydrophobic", "hbond")}

    # 모든 원자쌍의 거리 (리간드 i, 단백질 j)
    diff = lig.xyz[:, None, :] - prot.xyz[None, :, :]
    r = np.sqrt((diff ** 2).sum(axis=2))
    near = r < CUTOFF

    # 표면 거리 d = r − (Ri + Rj)
    d = r - (lig.radius[:, None] + prot.radius[None, :])

    gauss1 = np.exp(-((d / 0.5) ** 2)) * near
    gauss2 = np.exp(-(((d - 3.0) / 2.0) ** 2)) * near
    repulsion = np.where(d < 0, d ** 2, 0.0) * near

    # 소수성: 양쪽 모두 소수성 원자일 때만
    hyd_pair = lig.hydrophobic[:, None] & prot.hydrophobic[None, :]
    hydrophobic = np.clip(1.5 - d, 0.0, 1.0) * hyd_pair * near

    # 수소결합: 한쪽이 공여체, 다른 쪽이 수용체여야 한다
    hb_pair = ((lig.donor[:, None] & prot.acceptor[None, :]) |
               (lig.acceptor[:, None] & prot.donor[None, :]))
    hbond = np.clip(-d / 0.7, 0.0, 1.0) * hb_pair * near

    pair_energy = (W_GAUSS1 * gauss1 + W_GAUSS2 * gauss2 + W_REPULSION * repulsion
                   + W_HYDROPHOBIC * hydrophobic + W_HBOND * hbond)

    totals = {
        "gauss1": float(gauss1.sum()), "gauss2": float(gauss2.sum()),
        "repulsion": float(repulsion.sum()), "hydrophobic": float(hydrophobic.sum()),
        "hbond": float(hbond.sum()),
    }
    return pair_energy, totals


def score(lig: AtomSet, prot: AtomSet, num_rotatable: int = 0) -> dict:
    """Vina 점수와 항별 내역을 돌려준다."""
    pair_energy, totals = vina_terms(lig, prot)
    raw = float(pair_energy.sum())
    denom = 1.0 + W_ROT * num_rotatable
    return {
        "affinity": round(raw / denom, 2),
        "raw_energy": round(raw, 3),
        "num_rotatable": num_rotatable,
        "terms": {
            "gauss1": round(W_GAUSS1 * totals["gauss1"], 3),
            "gauss2": round(W_GAUSS2 * totals["gauss2"], 3),
            "repulsion": round(W_REPULSION * totals["repulsion"], 3),
            "hydrophobic": round(W_HYDROPHOBIC * totals["hydrophobic"], 3),
            "hbond": round(W_HBOND * totals["hbond"], 3),
        },
        "_pair_energy": pair_energy,
    }


# ---------------------------------------------------------------------------
# 기하학적 상호작용 탐지
# ---------------------------------------------------------------------------

def _ring_centroids_protein(prot: AtomSet):
    """단백질의 방향족 고리마다 (중심좌표, 법선벡터, 잔기라벨)을 모은다."""
    by_res: dict = {}
    for i in range(len(prot)):
        if prot.resname[i] in AROMATIC_RINGS:
            by_res.setdefault((prot.resname[i], prot.chain[i], prot.resseq[i]), {})[
                prot.name[i]] = prot.xyz[i]

    rings = []
    for (rn, ch, rs), atoms in by_res.items():
        for ring_names in AROMATIC_RINGS[rn]:
            pts = [atoms[n] for n in ring_names if n in atoms]
            if len(pts) < len(ring_names) - 1:
                continue
            pts = np.array(pts)
            rings.append((pts.mean(axis=0), _plane_normal(pts),
                          _res_info(rn, rs, ch)))
    return rings


def _res_info(resname: str, resseq: str, chain: str) -> dict:
    """잔기를 화면과 뷰어가 함께 쓸 수 있는 형태로 묶는다."""
    return {
        "residue": f"{resname}{resseq}{(':' + chain) if chain else ''}",
        "resname": resname, "resseq": resseq, "chain": chain,
    }


def _plane_normal(pts: np.ndarray) -> np.ndarray:
    """점들이 이루는 평면의 법선벡터 (최소제곱, SVD의 마지막 특이벡터)."""
    centered = pts - pts.mean(axis=0)
    _, _, vh = np.linalg.svd(centered)
    return vh[2] / (np.linalg.norm(vh[2]) + 1e-9)


def _angle_between(v1: np.ndarray, v2: np.ndarray) -> float:
    """두 벡터가 이루는 각 (0~90°). 법선끼리 비교하므로 방향은 무시한다."""
    c = abs(float(np.dot(v1, v2)) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-9))
    return math.degrees(math.acos(min(1.0, c)))


def detect(lig: AtomSet, prot: AtomSet,
           lig_rings: Optional[list] = None,
           lig_charges: Optional[list] = None) -> List[dict]:
    """리간드와 단백질 사이의 상호작용을 종류별로 찾아 목록으로 돌려준다.

    lig_rings   : [(중심좌표, 법선)] — RDKit으로 구한 리간드 방향족 고리
    lig_charges : [(좌표, 전하부호)] — 리간드의 하전 그룹
    """
    found: List[dict] = []
    if len(lig) == 0 or len(prot) == 0:
        return found

    diff = lig.xyz[:, None, :] - prot.xyz[None, :, :]
    r = np.sqrt((diff ** 2).sum(axis=2))

    # ── 수소결합 ──────────────────────────────────────────────
    hb_pair = ((lig.donor[:, None] & prot.acceptor[None, :]) |
               (lig.acceptor[:, None] & prot.donor[None, :]))
    mask = hb_pair & (r <= D_HBOND) & (r >= D_HBOND_MIN)
    for i, j in zip(*np.where(mask)):
        found.append(_mk("hbond", "수소결합", lig, prot, i, j, r[i, j]))

    # ── 소수성 접촉 ───────────────────────────────────────────
    hyd = lig.hydrophobic[:, None] & prot.hydrophobic[None, :]
    mask = hyd & (r <= D_HYDROPHOBIC) & (r >= 3.0)
    # 같은 잔기에서는 가장 가까운 접촉 하나만 남긴다 (목록이 수십 줄이 되므로)
    best: dict = {}
    for i, j in zip(*np.where(mask)):
        key = prot.label[j]
        if key not in best or r[i, j] < best[key][2]:
            best[key] = (i, j, r[i, j])
    for i, j, dist in best.values():
        found.append(_mk("hydrophobic", "소수성 접촉", lig, prot, i, j, dist))

    # ── 할로젠 결합 ───────────────────────────────────────────
    lig_hal = np.array([e in HALOGENS for e in lig.element])
    if lig_hal.any():
        acc = prot.acceptor
        mask = lig_hal[:, None] & acc[None, :] & (r <= D_HALOGEN)
        for i, j in zip(*np.where(mask)):
            found.append(_mk("halogen", "할로젠 결합", lig, prot, i, j, r[i, j]))

    # ── 금속 배위 ─────────────────────────────────────────────
    # 금속은 단백질 쪽(아연 이온 등)에도, 리간드 쪽(헴의 철 등)에도 있을 수 있다
    prot_metal = np.array([e in METALS for e in prot.element])
    lig_metal = np.array([e in METALS for e in lig.element])
    lig_coord = lig.acceptor | lig.donor
    prot_coord = prot.acceptor | prot.donor
    mask = (((lig_coord[:, None] & prot_metal[None, :]) |
             (lig_metal[:, None] & prot_coord[None, :])) & (r <= D_METAL))
    for i, j in zip(*np.where(mask)):
        found.append(_mk("metal", "금속 배위", lig, prot, i, j, r[i, j]))

    # ── 염다리 ────────────────────────────────────────────────
    if lig_charges:
        prot_charges = _protein_charges(prot)
        for lx, lsign in lig_charges:
            for px, psign, pres in prot_charges:
                if lsign * psign >= 0:      # 같은 부호면 끌어당기지 않는다
                    continue
                dist = float(np.linalg.norm(np.asarray(lx) - px))
                if dist <= D_SALT:
                    found.append({
                        "type": "saltbridge", "type_ko": "염다리",
                        **pres, "ligand_atom": "전하 중심",
                        "protein_atom": "전하 중심", "distance": round(dist, 2),
                        "angle": None,
                        "lig_xyz": [round(float(v), 3) for v in np.asarray(lx)],
                        "prot_xyz": [round(float(v), 3) for v in px],
                    })

    # ── π-스태킹 / π-양이온 ───────────────────────────────────
    if lig_rings:
        prot_rings = _ring_centroids_protein(prot)
        for lc, ln in lig_rings:
            lc = np.asarray(lc)
            for pc, pn, pres in prot_rings:
                dist = float(np.linalg.norm(lc - pc))
                if dist > D_PISTACK:
                    continue
                ang = _angle_between(ln, pn)
                kind = "평행" if ang < 30 else ("T자형" if ang > 50 else None)
                if kind is None:
                    continue
                found.append({
                    "type": "pistack", "type_ko": f"π-스태킹({kind})",
                    **pres, "ligand_atom": "고리 중심",
                    "protein_atom": "고리 중심", "distance": round(dist, 2),
                    "angle": round(ang, 1),
                    "lig_xyz": [round(float(v), 3) for v in lc],
                    "prot_xyz": [round(float(v), 3) for v in pc],
                })
            # 리간드 고리 ↔ 단백질 양전하
            for px, psign, pres in _protein_charges(prot):
                if psign <= 0:
                    continue
                dist = float(np.linalg.norm(lc - px))
                if dist <= D_PICATION:
                    found.append({
                        "type": "pication", "type_ko": "π-양이온",
                        **pres, "ligand_atom": "고리 중심",
                        "protein_atom": "전하 중심", "distance": round(dist, 2),
                        "angle": None,
                        "lig_xyz": [round(float(v), 3) for v in lc],
                        "prot_xyz": [round(float(v), 3) for v in px],
                    })

    return found


def _mk(kind, kind_ko, lig, prot, i, j, dist) -> dict:
    return {
        "type": kind,
        "type_ko": kind_ko,
        "residue": prot.label[j],
        "resname": prot.resname[j],
        "resseq": prot.resseq[j],
        "chain": prot.chain[j],
        "ligand_atom": lig.name[i],
        "protein_atom": prot.name[j],
        "distance": round(float(dist), 2),
        "angle": None,
        "lig_xyz": [round(float(v), 3) for v in lig.xyz[i]],
        "prot_xyz": [round(float(v), 3) for v in prot.xyz[j]],
    }


def _protein_charges(prot: AtomSet):
    """단백질의 하전 그룹 중심을 (좌표, 부호, 라벨)로 모은다."""
    groups: dict = {}
    for i in range(len(prot)):
        rn = prot.resname[i]
        if rn not in CHARGED_GROUPS:
            continue
        names, sign = CHARGED_GROUPS[rn]
        if prot.name[i] not in names:
            continue
        key = (rn, prot.chain[i], prot.resseq[i])
        groups.setdefault(key, []).append(prot.xyz[i])
    out = []
    for (rn, ch, rs), pts in groups.items():
        sign = CHARGED_GROUPS[rn][1]
        out.append((np.array(pts).mean(axis=0), sign, _res_info(rn, rs, ch)))
    return out


# ---------------------------------------------------------------------------
# 잔기별 에너지 분해
# ---------------------------------------------------------------------------

def per_residue(pair_energy: np.ndarray, prot: AtomSet, denom: float,
                top: int = 12) -> List[dict]:
    """원자쌍 에너지 행렬을 잔기 단위로 합쳐 기여가 큰 순서로 돌려준다."""
    if pair_energy.size == 0:
        return []
    per_atom = pair_energy.sum(axis=0)        # 단백질 원자별 기여
    acc: dict = {}
    for j, e in enumerate(per_atom):
        if abs(e) < 1e-6:
            continue
        key = (prot.resname[j], prot.resseq[j], prot.chain[j])
        acc[key] = acc.get(key, 0.0) + float(e)
    rows = [{**_res_info(*k), "energy": round(v / denom, 3)}
            for k, v in acc.items()]
    rows.sort(key=lambda d: d["energy"])      # 음수가 큰(유리한) 순서
    return rows[:top]


def pocket_atoms(prot: AtomSet, center, size, pad: float = CUTOFF) -> AtomSet:
    """그리드 박스 주변 원자만 골라낸다 — 매번 전체를 계산하지 않기 위해."""
    c = np.asarray(center, dtype=float)
    half = np.asarray(size, dtype=float) / 2.0 + pad
    inside = np.all(np.abs(prot.xyz - c) <= half, axis=1)
    return prot.subset(np.where(inside)[0])


# ---------------------------------------------------------------------------
# 공결정 리간드 분석 (전체를 한 번에)
# ---------------------------------------------------------------------------

def analyze_cocrystal(pdb_text: str, ligand_key: str) -> dict:
    """PDB 안에 들어 있는 공결정 리간드 하나를 분석한다.

    좌표가 실측값이므로 거리·각도·에너지 모두 실제 계산 결과다.
    """
    protein, ligands, summary = parse_pdb(pdb_text)
    if ligand_key not in ligands:
        raise KeyError(f"{ligand_key} 리간드를 찾을 수 없습니다.")

    lig = ligands[ligand_key]
    resname = ligand_key.split(":")[0]
    # 같은 PDB의 다른 헤테로 그룹은 상대 단백질에서 빼지 않는다 —
    # 단백질 원자(+금속)만 상대로 본다.
    near = pocket_atoms(protein, lig.xyz.mean(axis=0),
                        lig.xyz.max(axis=0) - lig.xyz.min(axis=0))

    # 화학성분 사전에서 이름과 SMILES를 받아 온다 (없으면 빈 값)
    from app.services import rcsb as _rcsb
    comp = _rcsb.fetch_chemcomp(resname)

    rings, charges, n_rot = _ligand_topology(lig, comp.get("smiles", ""))
    sc = score(lig, near, n_rot)
    inters = detect(lig, near, rings, charges)

    # 당사슬처럼 단백질에 공유결합된 그룹은 Vina 점수가 의미를 잃는다.
    # (결합 거리 ~1.4 Å가 통째로 반발항으로 들어가 양수가 나온다)
    min_dist = float(np.min(np.linalg.norm(
        lig.xyz[:, None, :] - near.xyz[None, :, :], axis=2))) if len(near) else 99.0
    covalent = min_dist < 1.9

    denom = 1.0 + W_ROT * n_rot
    return {
        "source": "cocrystal",
        "ligand_key": ligand_key,
        "resname": resname,
        "chem_name": comp.get("name", ""),
        "formula": comp.get("formula", ""),
        "smiles": comp.get("smiles", ""),
        "num_atoms": len(lig),
        "center": [round(float(c), 3) for c in lig.xyz.mean(axis=0)],
        "affinity": sc["affinity"],
        "terms": sc["terms"],
        "num_rotatable": n_rot,
        "min_distance": round(min_dist, 2),
        "covalent": covalent,
        "interactions": inters,
        "per_residue": per_residue(sc["_pair_energy"], near, denom),
        "counts": _count_types(inters),
        "available_ligands": summary,
    }


def _count_types(inters: List[dict]) -> dict:
    out: dict = {}
    for it in inters:
        out[it["type"]] = out.get(it["type"], 0) + 1
    return out


def _ligand_topology(lig: AtomSet, smiles: str = ""):
    """리간드의 방향족 고리·하전 그룹·회전가능결합을 구한다.

    고리와 전하는 실제 좌표가 필요하므로 PDB 블록에서 구하고,
    회전가능결합 수는 결합 차수를 알아야 정확하므로 가능하면
    화학성분 사전의 SMILES에서 구한다. (PDB 좌표 파일에는 결합
    차수가 없어 모든 결합이 단일결합처럼 보여 과대평가된다.)
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import rdMolDescriptors
    except ImportError:
        return [], [], max(0, len(lig) // 4)

    # 회전가능결합 수 — SMILES가 있으면 그쪽이 정확하다
    ref = Chem.MolFromSmiles(smiles) if smiles else None
    n_rot_smiles = (rdMolDescriptors.CalcNumRotatableBonds(ref)
                    if ref is not None else None)
    fallback = n_rot_smiles if n_rot_smiles is not None else len(lig) // 4

    block = _to_pdb_block(lig)
    mol = Chem.MolFromPDBBlock(block, sanitize=False, removeHs=True)
    if mol is None or mol.GetNumAtoms() == 0:
        return [], [], fallback
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        try:
            mol.UpdatePropertyCache(strict=False)
        except Exception:
            return [], [], fallback

    # PDB 좌표에는 결합 차수가 없어 모든 결합이 단일결합으로 읽힌다.
    # 방향족 고리와 전하를 알아내려면 SMILES를 주형으로 차수를 입혀야 한다.
    if ref is not None:
        try:
            from rdkit.Chem import AllChem
            mol = AllChem.AssignBondOrdersFromTemplate(ref, mol)
        except Exception:
            # 원자 수가 다르거나(결측 원자) 연결이 어긋나면 그냥 넘어간다
            pass

    conf = mol.GetConformer() if mol.GetNumConformers() else None
    rings = []
    if conf is not None:
        for ring in mol.GetRingInfo().AtomRings():
            if not all(mol.GetAtomWithIdx(a).GetIsAromatic() for a in ring):
                continue
            pts = np.array([list(conf.GetAtomPosition(a)) for a in ring])
            rings.append((pts.mean(axis=0), _plane_normal(pts)))

    charges = []
    if conf is not None:
        for pat, sign in (("[O-,OX1]=[CX3][O-,OX1H0]", -1), ("[NX4+]", +1),
                          ("[$([NX3](=N)N)]", +1), ("[OX1-]P", -1)):
            q = Chem.MolFromSmarts(pat)
            if q is None:
                continue
            for match in mol.GetSubstructMatches(q):
                pts = np.array([list(conf.GetAtomPosition(a)) for a in match])
                charges.append((pts.mean(axis=0), sign))

    if n_rot_smiles is not None:
        n_rot = n_rot_smiles
    else:
        try:
            # 좌표에서만 구하면 이중결합을 단일결합으로 보아 과대평가된다
            n_rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
        except Exception:
            n_rot = max(0, len(lig) // 4)
    return rings, charges, n_rot


def _to_pdb_block(lig: AtomSet) -> str:
    """AtomSet을 다시 PDB 텍스트로 — RDKit에 넘기기 위해.

    PDB는 열 위치가 고정된 형식이라 한 칸만 밀려도 파서가 원자를 못 읽는다.
      7-11 일련번호 / 13-16 원자이름 / 18-20 잔기명 / 22 체인 / 23-26 잔기번호
      31-38 x / 39-46 y / 47-54 z / 55-60 점유율 / 61-66 B인자 / 77-78 원소
    """
    lines = []
    for i in range(len(lig)):
        x, y, z = lig.xyz[i]
        name = lig.name[i]
        # 한 글자 원소의 원자 이름은 14번째 칸부터 적는 것이 PDB 관례다
        name_field = f" {name:<3.3s}" if len(lig.element[i]) == 1 and len(name) < 4 \
            else f"{name:<4.4s}"
        lines.append(
            f"HETATM{i + 1:5d} {name_field}"                    # 7-16
            f" {lig.resname[i]:>3.3s}"                          # 17-20
            f" {(lig.chain[i] or 'A'):1.1s}{lig.resseq[i]:>4.4s} "  # 21-27
            f"   {x:8.3f}{y:8.3f}{z:8.3f}"                      # 28-54
            f"  1.00  0.00          "                           # 55-76
            f"{lig.element[i]:>2.2s}"                           # 77-78
        )
    lines.append("END")
    return "\n".join(lines)
