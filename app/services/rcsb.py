"""RCSB PDB 데이터 가져오기

RCSB는 두 가지 공개 엔드포인트를 쓴다.
  1) 메타데이터  : https://data.rcsb.org/rest/v1/core/entry/{PDB_ID}
  2) 좌표 파일   : https://files.rcsb.org/download/{PDB_ID}.pdb

둘 다 API 키가 없어도 되고, 구조 데이터 자체는 CC0로 공개돼 있다.
네트워크가 막힌 환경(사내망·오프라인 강의실)에서도 화면이 돌아가야 하므로
요청이 실패하면 data/ 폴더의 샘플 파일로 대체한다.
"""

from pathlib import Path
import urllib.request
import urllib.error
import json

DATA_DIR = Path(__file__).resolve().parents[2] / "data"
CACHE_DIR = DATA_DIR / "cache"
TIMEOUT = 15  # 초

META_URL = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
FILE_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"
CHEMCOMP_URL = "https://data.rcsb.org/rest/v1/core/chemcomp/{comp_id}"

# 화학성분 사전 응답을 프로세스가 살아 있는 동안 기억해 둔다
_CHEMCOMP_CACHE: dict = {}


def _http_get(url: str) -> bytes:
    """단순 GET 요청. 실패하면 예외를 그대로 올려보낸다."""
    req = urllib.request.Request(url, headers={"User-Agent": "DockSuite-Mockup/0.1"})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
        return resp.read()


def fetch_structure(pdb_id: str) -> dict:
    """PDB ID 하나에 대한 좌표 + 요약 정보를 돌려준다.

    반환 형태:
        {
          "pdb_id": "1IEP",
          "title": "...",
          "method": "X-RAY DIFFRACTION",
          "resolution": 2.1,
          "pdb_text": "ATOM ... (원본 PDB 텍스트)",
          "source": "rcsb" 또는 "sample",
          "chains": ["A", "B"],
          "hetatms": ["STI", "HOH"],
        }
    """
    pdb_id = pdb_id.strip().upper()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cached = CACHE_DIR / f"{pdb_id}.pdb"

    pdb_text = None
    source = "rcsb"

    # 1) 캐시 먼저 확인 — 같은 구조를 반복해서 받지 않도록
    if cached.exists():
        pdb_text = cached.read_text(encoding="utf-8", errors="ignore")
        source = "cache"
    else:
        try:
            raw = _http_get(FILE_URL.format(pdb_id=pdb_id))
            pdb_text = raw.decode("utf-8", errors="ignore")
            cached.write_text(pdb_text, encoding="utf-8")
        except (urllib.error.URLError, urllib.error.HTTPError, OSError):
            # 2) 네트워크 실패 → 동봉한 샘플 구조로 대체
            sample = DATA_DIR / "sample_structure.pdb"
            if sample.exists():
                pdb_text = sample.read_text(encoding="utf-8", errors="ignore")
                source = "sample"
            else:
                raise RuntimeError(f"{pdb_id} 구조를 받을 수 없고 샘플 파일도 없습니다.")

    meta = {"title": "", "method": "", "resolution": None}
    try:
        raw_meta = _http_get(META_URL.format(pdb_id=pdb_id))
        payload = json.loads(raw_meta.decode("utf-8"))
        meta["title"] = payload.get("struct", {}).get("title", "")
        methods = payload.get("exptl") or []
        meta["method"] = methods[0].get("method", "") if methods else ""
        res = payload.get("rcsb_entry_info", {}).get("resolution_combined") or []
        meta["resolution"] = res[0] if res else None
    except Exception:
        # 메타데이터는 없어도 화면이 돌아가야 하므로 조용히 넘어간다
        pass

    chains, hetatms = _scan_pdb(pdb_text)

    return {
        "pdb_id": pdb_id,
        "title": meta["title"] or f"{pdb_id} (제목 정보 없음)",
        "method": meta["method"] or "정보 없음",
        "resolution": meta["resolution"],
        "pdb_text": pdb_text,
        "source": source,
        "chains": chains,
        "hetatms": hetatms,
    }


def fetch_chemcomp(comp_id: str) -> dict:
    """리간드 코드(NAG, 1AG 같은 세 글자 코드)의 화학 정보를 받아 온다.

    PDB 좌표 파일에는 결합 차수가 들어 있지 않아 이중결합·방향족을
    알 수 없다. RCSB 화학성분 사전에서 표준 SMILES를 받아오면
    회전가능결합 수와 고리 정보를 정확히 구할 수 있다.

    네트워크가 없으면 빈 dict를 돌려주고, 호출한 쪽에서 기하학적
    어림값으로 대신하게 한다.
    """
    comp_id = comp_id.strip().upper()
    if comp_id in _CHEMCOMP_CACHE:
        return _CHEMCOMP_CACHE[comp_id]

    info: dict = {}
    cached = CACHE_DIR / f"chemcomp_{comp_id}.json"
    try:
        if cached.exists():
            info = json.loads(cached.read_text(encoding="utf-8"))
        else:
            raw = _http_get(CHEMCOMP_URL.format(comp_id=comp_id))
            payload = json.loads(raw.decode("utf-8"))
            comp = payload.get("chem_comp", {})
            # descriptors 목록에서 OpenEye/CACTVS가 만든 표준 SMILES를 고른다
            smiles = ""
            for d in payload.get("pdbx_chem_comp_descriptor", []) or []:
                if d.get("type", "").upper() == "SMILES_CANONICAL":
                    smiles = d.get("descriptor", "") or smiles
                    if "OpenEye" in (d.get("program") or ""):
                        break
            if not smiles:
                for d in payload.get("pdbx_chem_comp_descriptor", []) or []:
                    if d.get("type", "").upper() == "SMILES":
                        smiles = d.get("descriptor", "")
                        break
            info = {
                "comp_id": comp_id,
                "name": comp.get("name", ""),
                "formula": comp.get("formula", ""),
                "smiles": smiles,
                "type": comp.get("type", ""),
            }
            CACHE_DIR.mkdir(parents=True, exist_ok=True)
            cached.write_text(json.dumps(info, ensure_ascii=False),
                              encoding="utf-8")
    except Exception:
        info = {}

    _CHEMCOMP_CACHE[comp_id] = info
    return info


def _scan_pdb(pdb_text: str):
    """PDB 텍스트를 한 줄씩 훑어 체인 목록과 HETATM 잔기 목록을 뽑는다.

    PDB 형식은 열 위치가 고정돼 있다.
      - 잔기 이름 : 18~20번째 칸 (0-based 17:20)
      - 체인 ID   : 22번째 칸      (0-based 21)
    """
    chains, hetatms = [], []
    for line in pdb_text.splitlines():
        if line.startswith("ATOM"):
            ch = line[21:22].strip()
            if ch and ch not in chains:
                chains.append(ch)
        elif line.startswith("HETATM"):
            res = line[17:20].strip()
            if res and res not in hetatms:
                hetatms.append(res)
    return chains, hetatms


def guess_pocket_center(pdb_text: str, het_filter: str = "") -> dict:
    """결합 포켓 중심 좌표를 추정한다.

    실무에서는 공결정 리간드(co-crystallized ligand)의 무게중심을 쓰는 것이
    가장 간단하면서도 정확한 방법이다. 여기서도 같은 방식을 쓴다.
    물(HOH)과 흔한 결정화 첨가물은 후보에서 뺀다.
    """
    skip = {"HOH", "SO4", "PO4", "GOL", "EDO", "CL", "NA", "MG", "ZN", "CA", "ACT", "DMS"}
    xs, ys, zs, picked = [], [], [], None

    for line in pdb_text.splitlines():
        if not line.startswith("HETATM"):
            continue
        res = line[17:20].strip()
        if res in skip:
            continue
        if het_filter and res != het_filter:
            continue
        if picked is None:
            picked = res
        if res != picked:
            continue
        try:
            xs.append(float(line[30:38]))
            ys.append(float(line[38:46]))
            zs.append(float(line[46:54]))
        except ValueError:
            continue

    if not xs:
        # 리간드가 없으면 단백질 전체 무게중심으로 대신한다
        for line in pdb_text.splitlines():
            if line.startswith("ATOM"):
                try:
                    xs.append(float(line[30:38]))
                    ys.append(float(line[38:46]))
                    zs.append(float(line[46:54]))
                except ValueError:
                    continue
        picked = None

    if not xs:
        return {"center_x": 0.0, "center_y": 0.0, "center_z": 0.0, "based_on": None}

    return {
        "center_x": round(sum(xs) / len(xs), 3),
        "center_y": round(sum(ys) / len(ys), 3),
        "center_z": round(sum(zs) / len(zs), 3),
        "based_on": picked,
    }
