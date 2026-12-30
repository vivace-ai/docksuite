"""SMILES → 3D 포즈 생성과 유연 도킹

스크리닝 대상 화합물은 SMILES 문자열뿐이라 좌표가 없다. 상호작용을
계산하려면 포켓 안에 놓인 3D 좌표가 있어야 하므로 직접 도킹한다.

  1. RDKit ETKDG로 3D 출발 구조를 만든다.
  2. 회전가능결합을 축으로 하는 '토션 트리'를 세운다. 축 하나를 돌리면
     그 바깥쪽 원자들만 함께 돌아간다 — AutoDock이 쓰는 방식과 같다.
  3. 위치(3) + 방향(3) + 토션각(n)을 변수로 두고, 담금질 몬테카를로로
     interactions.py의 Vina 점수가 가장 낮아지는 배치를 찾는다.
  4. 가장 좋은 포즈를 돌려준다.

── 진짜 Vina와 다른 점 ────────────────────────────────────────────
탐색 방법이 다르다. Vina는 각 단계마다 BFGS 준뉴턴법으로 국소 최적화를
하지만 여기서는 기울기를 쓰지 않고 몬테카를로만 돌린다. 점수 함수 자체는
같으므로 값의 척도는 비교할 만하지만, 탐색이 얕아 같은 입력에서도 Vina보다
나쁜 포즈에 머무를 수 있다. 결과는 '참고용 추정'으로 보아야 한다.

공결정 리간드(interactions.analyze_cocrystal)는 실측 좌표를 쓰므로
이런 탐색 오차가 없다. 둘을 같은 신뢰도로 취급하면 안 된다.
"""

from __future__ import annotations

import math
from collections import deque
from typing import List, Optional, Tuple

import numpy as np

from app.services import interactions as ix

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolDescriptors
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    HAS_RDKIT = True
except ImportError:
    HAS_RDKIT = False

# 회전가능결합: 삼중결합이 아니고, 고리에 속하지 않으며, 양끝이 말단이 아닌 단일결합
ROTATABLE_SMARTS = "[!$(*#*)&!D1]-&!@[!$(*#*)&!D1]"


# ---------------------------------------------------------------------------
# 토션 트리
# ---------------------------------------------------------------------------

def _build_torsion_tree(mol) -> List[Tuple[int, int, np.ndarray]]:
    """회전축 목록을 뿌리에서 바깥 순서로 만든다.

    반환: [(축 시작 원자, 축 끝 원자, 함께 움직이는 원자 번호 배열), ...]

    회전가능결합을 모두 끊으면 분자는 여러 개의 단단한 조각으로 나뉜다.
    가장 큰 조각을 뿌리로 삼고, 거기서 바깥쪽으로 나아가며 축을 늘어놓는다.
    이 순서대로 회전을 적용하면 안쪽 축을 돌릴 때 바깥 축도 함께 따라간다.
    """
    n = mol.GetNumAtoms()
    patt = Chem.MolFromSmarts(ROTATABLE_SMARTS)
    rot_pairs = {frozenset(m) for m in mol.GetSubstructMatches(patt)}
    if not rot_pairs:
        return []

    # 회전가능결합을 뺀 연결관계로 단단한 조각을 찾는다
    frag_of = [-1] * n
    adj_rigid = [[] for _ in range(n)]
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if frozenset((i, j)) not in rot_pairs:
            adj_rigid[i].append(j)
            adj_rigid[j].append(i)

    frags: List[List[int]] = []
    for start in range(n):
        if frag_of[start] != -1:
            continue
        fid = len(frags)
        comp, q = [], deque([start])
        frag_of[start] = fid
        while q:
            u = q.popleft()
            comp.append(u)
            for v in adj_rigid[u]:
                if frag_of[v] == -1:
                    frag_of[v] = fid
                    q.append(v)
        frags.append(comp)

    # 조각끼리의 연결 — 회전가능결합이 간선이 된다
    frag_adj = [[] for _ in range(len(frags))]
    for pair in rot_pairs:
        i, j = tuple(pair)
        fi, fj = frag_of[i], frag_of[j]
        if fi == fj:          # 고리 안의 결합 등 — 실제로는 돌릴 수 없다
            continue
        frag_adj[fi].append((fj, i, j))
        frag_adj[fj].append((fi, j, i))

    root = max(range(len(frags)), key=lambda f: len(frags[f]))

    # 뿌리에서 너비우선으로 돌며 축과 '바깥쪽 원자들'을 모은다
    axes: List[Tuple[int, int, np.ndarray]] = []
    seen = {root}
    queue = deque([root])
    order: List[Tuple[int, int, int, int]] = []   # (부모조각, 자식조각, a, b)
    while queue:
        f = queue.popleft()
        for (g, a, b) in frag_adj[f]:
            if g in seen:
                continue
            seen.add(g)
            queue.append(g)
            order.append((f, g, a, b))

    for (_, child, a, b) in order:
        # child 조각에서 시작해 부모 쪽으로 돌아가지 않고 닿는 모든 원자
        moving: List[int] = []
        visited = {child}
        q2 = deque([child])
        while q2:
            f = q2.popleft()
            moving.extend(frags[f])
            for (g, _a, _b) in frag_adj[f]:
                if g not in visited and g != frag_of[a]:
                    # 부모 방향으로는 가지 않는다
                    visited.add(g)
                    q2.append(g)
        axes.append((a, b, np.array(sorted(set(moving)), dtype=np.intp)))
    return axes


def _rotate_about_axis(xyz: np.ndarray, idx: np.ndarray, p0: np.ndarray,
                       p1: np.ndarray, angle: float) -> None:
    """p0→p1 축을 중심으로 idx 원자들을 angle(라디안)만큼 돌린다 (제자리 수정)."""
    axis = p1 - p0
    norm = np.linalg.norm(axis)
    if norm < 1e-8:
        return
    axis = axis / norm
    c, s = math.cos(angle), math.sin(angle)
    v = xyz[idx] - p1
    # 로드리게스 회전 공식
    xyz[idx] = (v * c + np.cross(axis, v) * s
                + np.outer(v @ axis, axis) * (1.0 - c) + p1)


# ---------------------------------------------------------------------------
# 리간드 준비
# ---------------------------------------------------------------------------

class PreparedLigand:
    """도킹에 필요한 리간드 정보를 미리 배열로 만들어 둔 것."""

    __slots__ = ("base_xyz", "element", "name", "radius", "hydrophobic",
                 "donor", "acceptor", "num_rotatable", "mol", "ring_idx",
                 "axes", "intra_pairs", "hb_class")

    def __init__(self, mol):
        self.mol = mol
        n = mol.GetNumAtoms()
        self.element = [a.GetSymbol().upper() for a in mol.GetAtoms()]
        self.name = [f"{a.GetSymbol()}{a.GetIdx() + 1}" for a in mol.GetAtoms()]
        self.radius = np.array([ix.VDW_RADII.get(e, 1.9) for e in self.element])

        self.hydrophobic = np.zeros(n, dtype=bool)
        self.donor = np.zeros(n, dtype=bool)
        self.acceptor = np.zeros(n, dtype=bool)
        for a in mol.GetAtoms():
            i, sym = a.GetIdx(), a.GetSymbol().upper()
            if sym == "C":
                nbr = {b.GetSymbol().upper() for b in a.GetNeighbors()}
                self.hydrophobic[i] = not (nbr & {"N", "O"})
            elif sym in ix.HALOGENS or sym == "F":
                self.hydrophobic[i] = True
            elif sym == "N":
                self.acceptor[i] = a.GetFormalCharge() <= 0
                self.donor[i] = True
            elif sym == "O":
                self.acceptor[i] = True
                self.donor[i] = a.GetTotalNumHs() > 0
            elif sym == "S":
                self.acceptor[i] = True

        self.ring_idx = [list(r) for r in mol.GetRingInfo().AtomRings()
                         if all(mol.GetAtomWithIdx(x).GetIsAromatic() for x in r)]
        self.num_rotatable = rdMolDescriptors.CalcNumRotatableBonds(mol)
        self.axes = _build_torsion_tree(mol)

        conf = mol.GetConformer()
        xyz = np.array(conf.GetPositions(), dtype=np.float64)
        self.base_xyz = xyz - xyz.mean(axis=0)

        # 분자 안에서 서로 멀리 떨어진(결합 4개 이상) 원자쌍 —
        # 토션을 돌릴 때 자기들끼리 겹치지 않게 벌점을 주기 위해 쓴다
        dm = Chem.GetDistanceMatrix(mol)
        iu = np.triu_indices(n, k=1)
        far = dm[iu] > 3
        self.intra_pairs = (iu[0][far], iu[1][far])

    def __len__(self):
        return len(self.element)


def prepare(smiles: str, seed: int = 0xD0C5) -> Optional[PreparedLigand]:
    """SMILES에서 3D 출발 구조를 만든다. 실패하면 None."""
    if not HAS_RDKIT:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)

    params = AllChem.ETKDGv3()
    params.randomSeed = seed          # 같은 화합물은 항상 같은 결과가 나오도록
    if AllChem.EmbedMolecule(mol, params) != 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            return None
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        pass                          # 힘장을 못 쓰면 ETKDG 구조를 그대로 쓴다

    mol = Chem.RemoveHs(mol)          # 점수 계산은 중원자만 쓴다
    return PreparedLigand(mol)


# ---------------------------------------------------------------------------
# 포켓
# ---------------------------------------------------------------------------

class Pocket:
    """그리드 박스 주변 단백질 원자를 담아 둔 것 (구조마다 한 번만 만든다)."""

    __slots__ = ("atoms", "xyz", "radius", "hydrophobic", "donor", "acceptor",
                 "center", "size", "seeds")

    def __init__(self, protein: ix.AtomSet, center, size):
        self.center = np.asarray(center, dtype=float)
        self.size = np.asarray(size, dtype=float)
        self.atoms = ix.pocket_atoms(protein, self.center, self.size)
        self.xyz = np.ascontiguousarray(self.atoms.xyz)
        self.radius = self.atoms.radius
        self.hydrophobic = self.atoms.hydrophobic
        self.donor = self.atoms.donor
        self.acceptor = self.atoms.acceptor
        self.seeds = self._cavity_seeds()

    def _cavity_seeds(self) -> np.ndarray:
        """도킹 출발점으로 쓸 '공동(cavity)' 좌표를 미리 골라 둔다.

        박스를 2 Å 격자로 훑어, 단백질 원자와 겹치지 않으면서도(3.3 Å 이상
        떨어져 있으면서) 주위가 단백질로 둘러싸인(8 Å 안에 원자가 많은)
        점을 고른다. 아무 데나 무작위로 시작하면 대부분 단백질 속이거나
        용매 쪽이라 탐색이 헛돈다.
        """
        if self.xyz.shape[0] == 0:
            return self.center.reshape(1, 3)
        lo = self.center - self.size / 2.0
        hi = self.center + self.size / 2.0
        axes = [np.arange(lo[k] + 1.0, hi[k], 2.0) for k in range(3)]
        grid = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1)
        pts = grid.reshape(-1, 3)
        if pts.shape[0] == 0:
            return self.center.reshape(1, 3)

        # 메모리를 아끼려고 점을 나눠서 처리한다
        keep, score = [], []
        for chunk in np.array_split(pts, max(1, pts.shape[0] // 2000 + 1)):
            diff = chunk[:, None, :] - self.xyz[None, :, :]
            d2 = np.einsum("ijk,ijk->ij", diff, diff)
            nearest = d2.min(axis=1)
            buried = (d2 < 64.0).sum(axis=1)       # 8 Å 안의 단백질 원자 수
            ok = (nearest > 3.3 ** 2) & (buried >= 25)
            keep.append(chunk[ok])
            score.append(buried[ok])
        pts = np.concatenate(keep) if keep else np.zeros((0, 3))
        if pts.shape[0] == 0:
            return self.center.reshape(1, 3)
        order = np.argsort(-np.concatenate(score))
        return pts[order[:400]]                     # 가장 깊이 파인 곳부터


# ---------------------------------------------------------------------------
# 점수 계산 (탐색 루프 안에서 수만 번 불린다)
# ---------------------------------------------------------------------------

_CUT2 = ix.CUTOFF ** 2


def inter_score(xyz: np.ndarray, lig: PreparedLigand, pocket: Pocket) -> float:
    """리간드–단백질 Vina 에너지 (보정 전).

    8 Å 안에 든 원자쌍만 골라낸 뒤 계산한다. 전체 쌍의 10% 정도만
    남으므로 지수함수 계산이 그만큼 줄어든다.
    """
    if pocket.xyz.shape[0] == 0:
        return 0.0
    diff = xyz[:, None, :] - pocket.xyz[None, :, :]
    d2 = np.einsum("ijk,ijk->ij", diff, diff)
    ii, jj = np.nonzero(d2 < _CUT2)
    if ii.size == 0:
        return 0.0

    d = np.sqrt(d2[ii, jj]) - (lig.radius[ii] + pocket.radius[jj])

    e = (ix.W_GAUSS1 * np.exp(-((d * 2.0) ** 2))
         + ix.W_GAUSS2 * np.exp(-(((d - 3.0) * 0.5) ** 2))
         + ix.W_REPULSION * np.where(d < 0, d * d, 0.0))

    hyd = lig.hydrophobic[ii] & pocket.hydrophobic[jj]
    if hyd.any():
        e += ix.W_HYDROPHOBIC * np.clip(1.5 - d, 0.0, 1.0) * hyd

    hb = ((lig.donor[ii] & pocket.acceptor[jj])
          | (lig.acceptor[ii] & pocket.donor[jj]))
    if hb.any():
        e += ix.W_HBOND * np.clip(-d / 0.7, 0.0, 1.0) * hb

    return float(e.sum())


def intra_score(xyz: np.ndarray, lig: PreparedLigand) -> float:
    """리간드 자기 자신의 충돌 벌점 — 토션을 돌릴 때 접히지 않게 한다."""
    i, j = lig.intra_pairs
    if i.size == 0:
        return 0.0
    diff = xyz[i] - xyz[j]
    r = np.sqrt(np.einsum("ij,ij->i", diff, diff))
    d = r - (lig.radius[i] + lig.radius[j])
    return float((ix.W_REPULSION * np.where(d < 0, d * d, 0.0)
                  + ix.W_GAUSS1 * np.exp(-((d * 2.0) ** 2))).sum())


# ---------------------------------------------------------------------------
# 에너지와 기울기
#
# 몬테카를로만으로는 '위치3 + 방향3 + 토션n' 차원을 훑을 수 없다. Vina가
# 빠른 이유는 매 단계마다 기울기를 써서 국소 최솟값까지 미끄러져 내려가기
# 때문이다. 아래는 그 기울기를 해석적으로 구하는 부분이다.
#
#   항별 미분 (d는 표면 거리)
#     gauss1      exp(−4d²)            → −8·d·exp(−4d²)
#     gauss2      exp(−(d−3)²/4)       → −(d−3)/2 · exp(−(d−3)²/4)
#     repulsion   d² (d<0)             → 2d
#     hydrophobic 1.5−d (0.5<d<1.5)    → −1
#     hbond       −d/0.7 (−0.7<d<0)    → −1/0.7
# ---------------------------------------------------------------------------

def energy_and_gradient(xyz: np.ndarray, lig: PreparedLigand,
                        pocket: Pocket) -> Tuple[float, np.ndarray]:
    """에너지와, 리간드 원자마다의 dE/dx 를 함께 돌려준다."""
    grad = np.zeros_like(xyz)
    total = 0.0

    # ── 리간드–단백질 ────────────────────────────────────────
    if pocket.xyz.shape[0]:
        diff = xyz[:, None, :] - pocket.xyz[None, :, :]
        d2 = np.einsum("ijk,ijk->ij", diff, diff)
        ii, jj = np.nonzero(d2 < _CUT2)
        if ii.size:
            r = np.sqrt(d2[ii, jj])
            d = r - (lig.radius[ii] + pocket.radius[jj])

            g1 = np.exp(-4.0 * d * d)
            g2 = np.exp(-0.25 * (d - 3.0) ** 2)
            neg = d < 0

            e = (ix.W_GAUSS1 * g1 + ix.W_GAUSS2 * g2
                 + ix.W_REPULSION * np.where(neg, d * d, 0.0))
            dedd = (ix.W_GAUSS1 * (-8.0 * d * g1)
                    + ix.W_GAUSS2 * (-0.5 * (d - 3.0) * g2)
                    + ix.W_REPULSION * np.where(neg, 2.0 * d, 0.0))

            hyd = lig.hydrophobic[ii] & pocket.hydrophobic[jj]
            if hyd.any():
                slope = (d > 0.5) & (d < 1.5) & hyd
                e += ix.W_HYDROPHOBIC * np.clip(1.5 - d, 0.0, 1.0) * hyd
                dedd += ix.W_HYDROPHOBIC * (-1.0) * slope

            hb = ((lig.donor[ii] & pocket.acceptor[jj])
                  | (lig.acceptor[ii] & pocket.donor[jj]))
            if hb.any():
                slope = (d > -0.7) & (d < 0.0) & hb
                e += ix.W_HBOND * np.clip(-d / 0.7, 0.0, 1.0) * hb
                dedd += ix.W_HBOND * (-1.0 / 0.7) * slope

            total += float(e.sum())
            # dE/dx_i = dE/dd · 단위벡터(i→j 반대 방향)
            unit = diff[ii, jj] / r[:, None]
            np.add.at(grad, ii, dedd[:, None] * unit)

    # ── 리간드 내부 충돌 ─────────────────────────────────────
    i0, j0 = lig.intra_pairs
    if i0.size:
        dv = xyz[i0] - xyz[j0]
        r = np.sqrt(np.einsum("ij,ij->i", dv, dv))
        r = np.maximum(r, 1e-6)
        d = r - (lig.radius[i0] + lig.radius[j0])
        g1 = np.exp(-4.0 * d * d)
        neg = d < 0
        total += float((ix.W_REPULSION * np.where(neg, d * d, 0.0)
                        + ix.W_GAUSS1 * g1).sum())
        dedd = (ix.W_REPULSION * np.where(neg, 2.0 * d, 0.0)
                + ix.W_GAUSS1 * (-8.0 * d * g1))
        unit = dv / r[:, None]
        np.add.at(grad, i0, dedd[:, None] * unit)
        np.add.at(grad, j0, -dedd[:, None] * unit)

    # ── 박스 벗어남 벌점 ─────────────────────────────────────
    delta = xyz - pocket.center
    over = np.abs(delta) - pocket.size / 2.0
    outside = over > 0
    if outside.any():
        o = np.where(outside, over, 0.0)
        total += float((o * o).sum()) * 2.0
        grad += 4.0 * o * np.sign(delta) * outside

    return total, grad


def _param_gradient(xyz: np.ndarray, grad: np.ndarray,
                    lig: PreparedLigand) -> np.ndarray:
    """원자별 기울기를 '평행이동3 + 회전3 + 토션n' 변수의 기울기로 바꾼다."""
    n_t = len(lig.axes)
    out = np.zeros(6 + n_t)
    out[0:3] = grad.sum(axis=0)                      # 평행이동
    center = xyz.mean(axis=0)
    out[3:6] = np.cross(xyz - center, grad).sum(axis=0)   # 전체 회전(토크)
    for k, (a, b, moving) in enumerate(lig.axes):
        axis = xyz[b] - xyz[a]
        norm = np.linalg.norm(axis)
        if norm < 1e-8:
            continue
        axis = axis / norm
        tau = np.cross(xyz[moving] - xyz[b], grad[moving]).sum(axis=0)
        out[6 + k] = float(np.dot(axis, tau))
    return out


def _apply_step(xyz: np.ndarray, lig: PreparedLigand,
                step: np.ndarray) -> np.ndarray:
    """토션 → 전체 회전 → 평행이동 순으로 미소 변위를 적용한다."""
    new = xyz.copy()
    for k, (a, b, moving) in enumerate(lig.axes):
        ang = step[6 + k]
        if ang:
            _rotate_about_axis(new, moving, new[a], new[b], ang)
    omega = step[3:6]
    theta = float(np.linalg.norm(omega))
    if theta > 1e-9:
        center = new.mean(axis=0)
        axis = omega / theta
        c, s = math.cos(theta), math.sin(theta)
        v = new - center
        new = (v * c + np.cross(axis, v) * s
               + np.outer(v @ axis, axis) * (1.0 - c) + center)
    return new + step[0:3]


def local_opt(xyz: np.ndarray, lig: PreparedLigand, pocket: Pocket,
              max_iter: int = 60) -> Tuple[np.ndarray, float]:
    """기울기를 따라 가장 가까운 국소 최솟값까지 내려간다.

    되돌아가며 보폭을 줄이는 선탐색(backtracking line search)을 쓴다.
    한 걸음의 크기를 평행이동 0.4 Å, 각도 0.25 rad 아래로 묶어 두어
    기울기 근사가 깨지지 않게 했다.
    """
    cur = xyz
    e, grad = energy_and_gradient(cur, lig, pocket)
    for _ in range(max_iter):
        g = _param_gradient(cur, grad, lig)
        gnorm = np.linalg.norm(g)
        if gnorm < 1e-6:
            break
        direction = -g
        # 한 걸음의 최대 크기를 제한한다
        max_t = np.abs(direction[0:3]).max()
        max_a = np.abs(direction[3:]).max() if direction.size > 3 else 0.0
        scale = 1.0
        if max_t > 0:
            scale = min(scale, 0.4 / max_t)
        if max_a > 0:
            scale = min(scale, 0.25 / max_a)

        improved = False
        for _try in range(6):
            cand = _apply_step(cur, lig, direction * scale)
            ce, cgrad = energy_and_gradient(cand, lig, pocket)
            if ce < e:
                cur, e, grad = cand, ce, cgrad
                improved = True
                break
            scale *= 0.35
        if not improved:
            break
    return cur, e


# ---------------------------------------------------------------------------
# 포즈 생성
# ---------------------------------------------------------------------------

def _quat_to_matrix(q: np.ndarray) -> np.ndarray:
    w, x, y, z = q
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
    ])


def _random_rotation(rng) -> np.ndarray:
    q = rng.normal(size=4)
    return _quat_to_matrix(q / np.linalg.norm(q))


def _build_pose(lig: PreparedLigand, torsions: np.ndarray,
                rot: np.ndarray, trans: np.ndarray) -> np.ndarray:
    """토션각 → 전체 회전 → 평행이동 순으로 좌표를 만든다."""
    xyz = lig.base_xyz.copy()
    for k, (a, b, moving) in enumerate(lig.axes):
        if torsions[k]:
            _rotate_about_axis(xyz, moving, xyz[a], xyz[b], torsions[k])
    xyz -= xyz.mean(axis=0)
    return xyz @ rot.T + trans


def dock(lig: PreparedLigand, pocket: Pocket, exhaustiveness: int = 8,
         seed: int = 0, steps: int = 12) -> dict:
    """포켓 안에서 위치·방향·토션을 바꿔 가며 가장 좋은 배치를 찾는다.

    exhaustiveness는 서로 다른 출발점에서 몇 번 다시 탐색할지를 뜻한다.
    Vina의 같은 이름 옵션과 의미가 같고, 값이 클수록 느리지만 정확해진다.
    """
    rng = np.random.default_rng(seed)
    n_tors = len(lig.axes)
    restarts = max(1, int(exhaustiveness))

    best_e, best_xyz = float("inf"), None

    for _ in range(restarts):
        # 출발점 — 박스 중앙 근처에 임의 방향, 토션은 임의 각도
        tors = (rng.uniform(-math.pi, math.pi, size=n_tors) if n_tors
                else np.zeros(0))
        rot = _random_rotation(rng)
        # 미리 골라 둔 공동 좌표 중 하나에서 출발한다
        seed_pt = pocket.seeds[rng.integers(pocket.seeds.shape[0])]
        trans = seed_pt + rng.normal(scale=1.0, size=3)
        cur = _build_pose(lig, tors, rot, trans)
        cur, cur_e = local_opt(cur, lig, pocket)

        if cur_e < best_e:
            best_e, best_xyz = cur_e, cur.copy()

        # 국소 최솟값 사이를 건너뛰는 몬테카를로 (Vina와 같은 구성)
        temp = 1.2
        for _step in range(steps):
            kick = np.zeros(6 + n_tors)
            kick[0:3] = rng.normal(scale=1.4, size=3)
            kick[3:6] = rng.normal(scale=0.6, size=3)
            if n_tors:
                # 토션은 한두 개만 크게 흔든다
                for _k in range(1 if rng.random() < 0.6 else 2):
                    kick[6 + rng.integers(n_tors)] = rng.normal(scale=1.5)

            cand = _apply_step(cur, lig, kick)
            cand, cand_e = local_opt(cand, lig, pocket)

            if cand_e < best_e:
                best_e, best_xyz = cand_e, cand.copy()
            delta = cand_e - cur_e
            if delta < 0 or rng.random() < math.exp(-min(delta / temp, 50.0)):
                cur, cur_e = cand, cand_e

    if best_xyz is None:
        return {"ok": False}

    inter = inter_score(best_xyz, lig, pocket)
    denom = 1.0 + ix.W_ROT * lig.num_rotatable
    return {
        "ok": True,
        "xyz": best_xyz,
        "affinity": round(inter / denom, 2),
        "inter_energy": round(inter, 3),
        "intra_energy": round(intra_score(best_xyz, lig), 3),
        "num_rotatable": lig.num_rotatable,
    }


# ---------------------------------------------------------------------------
# 병렬 실행
#
# 출발점마다의 탐색은 서로 완전히 독립이라 그대로 나눠 돌릴 수 있다.
# 코어 수만큼 프로세스를 띄우면 같은 시간에 훨씬 넓게 훑을 수 있고,
# 탐색을 넓히는 것이 포즈 정확도에 가장 크게 기여한다.
# ---------------------------------------------------------------------------

_WORKER: dict = {}


def _init_worker(lig, pocket):
    _WORKER["lig"], _WORKER["pocket"] = lig, pocket


def _run_chunk(args):
    exh, seed, steps = args
    r = dock(_WORKER["lig"], _WORKER["pocket"], exh, seed, steps)
    return (r.get("inter_energy", 1e9) if r.get("ok") else 1e9,
            r.get("xyz"), r)


def dock_parallel(lig: PreparedLigand, pocket: Pocket, exhaustiveness: int = 64,
                  seed: int = 0, steps: int = 12, workers: Optional[int] = None,
                  progress=None) -> dict:
    """여러 프로세스에 출발점을 나눠 돌리고 가장 좋은 포즈를 고른다.

    progress(완료수, 전체수)를 넘기면 진행률을 알려 준다.
    프로세스를 띄울 수 없는 환경이면 조용히 한 프로세스로 돌린다.
    """
    import os
    from concurrent.futures import ProcessPoolExecutor

    # 컨테이너 안에서는 os.cpu_count()가 호스트 코어 수를 돌려주는 경우가 많다.
    # 1 vCPU 컨테이너에서 15개 프로세스를 띄우면 메모리가 터지므로,
    # 배포 환경에서는 DOCKSUITE_WORKERS로 직접 못박는다.
    if workers is None:
        env_workers = os.environ.get("DOCKSUITE_WORKERS", "").strip()
        if env_workers.isdigit() and int(env_workers) > 0:
            workers = int(env_workers)
    n_cpu = workers or max(1, (os.cpu_count() or 2) - 1)
    n_cpu = min(n_cpu, max(1, exhaustiveness))
    # 출발점을 프로세스 수만큼 묶음으로 나눈다
    per = max(1, exhaustiveness // n_cpu)
    chunks = [(per, seed * 1000 + i, steps) for i in range(n_cpu)]

    best = (float("inf"), None, None)
    try:
        with ProcessPoolExecutor(max_workers=n_cpu,
                                 initializer=_init_worker,
                                 initargs=(lig, pocket)) as pool:
            done = 0
            for out in pool.map(_run_chunk, chunks):
                done += 1
                if progress:
                    progress(done, len(chunks))
                if out[0] < best[0]:
                    best = out
    except Exception:
        # 프로세스를 못 띄우면 (샌드박스 등) 순차로 대체한다
        for i, ch in enumerate(chunks):
            _init_worker(lig, pocket)
            out = _run_chunk(ch)
            if progress:
                progress(i + 1, len(chunks))
            if out[0] < best[0]:
                best = out

    if best[2] is None:
        return {"ok": False}
    result = dict(best[2])
    result["exhaustiveness"] = per * len(chunks)
    return result


# ---------------------------------------------------------------------------
# 포즈 → 상호작용 분석
# ---------------------------------------------------------------------------

def analyze_pose(lig: PreparedLigand, xyz: np.ndarray, pocket: Pocket,
                 resname: str = "LIG") -> dict:
    """배치된 포즈에 대해 Vina 항별 내역과 상호작용 목록을 구한다."""
    records = [
        {"name": lig.name[i], "element": lig.element[i], "resname": resname,
         "chain": "L", "resseq": "1",
         "x": float(xyz[i, 0]), "y": float(xyz[i, 1]), "z": float(xyz[i, 2])}
        for i in range(len(lig))
    ]
    aset = ix.AtomSet(records)
    # 원자 분류는 RDKit으로 구한 쪽이 정확하므로 덮어쓴다
    aset.hydrophobic = lig.hydrophobic.copy()
    aset.donor = lig.donor.copy()
    aset.acceptor = lig.acceptor.copy()

    rings = [(xyz[r].mean(axis=0), ix._plane_normal(xyz[r]))
             for r in lig.ring_idx]
    charges = [(xyz[a.GetIdx()], 1 if a.GetFormalCharge() > 0 else -1)
               for a in lig.mol.GetAtoms() if a.GetFormalCharge()]

    sc = ix.score(aset, pocket.atoms, lig.num_rotatable)
    inters = ix.detect(aset, pocket.atoms, rings, charges)
    denom = 1.0 + ix.W_ROT * lig.num_rotatable

    return {
        "source": "docked",
        "affinity": sc["affinity"],
        "terms": sc["terms"],
        "num_rotatable": lig.num_rotatable,
        "interactions": inters,
        "per_residue": ix.per_residue(sc["_pair_energy"], pocket.atoms, denom),
        "counts": ix._count_types(inters),
        "pose_pdb": to_pdb_block(lig, xyz, resname),
    }


def to_pdb_block(lig: PreparedLigand, xyz: np.ndarray,
                 resname: str = "LIG") -> str:
    """포즈를 PDB 텍스트로 — 3Dmol 뷰어에 그대로 넘기기 위해."""
    lines = []
    for i in range(len(lig)):
        x, y, z = xyz[i]
        el = lig.element[i]
        name = lig.name[i][:4]
        field = f" {name:<3.3s}" if len(el) == 1 and len(name) < 4 \
            else f"{name:<4.4s}"
        lines.append(
            f"HETATM{i + 1:5d} {field} {resname:>3.3s} L   1    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2.2s}"
        )
    # 결합 정보를 함께 보내면 뷰어가 결합을 정확히 그린다
    for b in lig.mol.GetBonds():
        lines.append(f"CONECT{b.GetBeginAtomIdx() + 1:5d}"
                     f"{b.GetEndAtomIdx() + 1:5d}")
    lines.append("END")
    return "\n".join(lines)
