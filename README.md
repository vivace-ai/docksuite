# DockSuite — 구조 기반 가상 스크리닝 워크벤치 (목업)

RCSB PDB에서 단백질 구조를 받아 결합 포켓을 잡고, 화합물 라이브러리를 도킹해
순위를 매기는 과정을 한 화면에서 보여 주는 파이썬 웹 애플리케이션입니다.
Schrödinger Maestro/Glide, 또는 AlphaFold + 도킹 파이프라인의 작업 흐름을
오픈소스 구성 요소만으로 재현하기 위한 **화면 목업**입니다.

---

## 📖 문서 — 여기부터 읽으세요

| 문서 | 내용 | 이런 분께 |
|---|---|---|
| **[01. 사용설명서](docs/01-사용설명서.md)** | 용어 설명부터 화면 조작까지 단계별 안내 | **처음 쓰는 분** |
| **[02. 구현 정리](docs/02-구현정리.md)** | 무엇이 어떻게 계산되는지 + 요구사항 변경 이력 | 내부가 궁금한 분 |
| **[03. 점검표](docs/03-점검표.md)** | 직접 눌러 보며 체크하는 목록 | 검수하는 분 |
| **[04. 후속 작업 · AI 연동](docs/04-후속작업-AI연동.md)** | API 키 연결, 정확도 개선 계획 | **다음 단계를 준비하는 분** |
| **[05. 배포](docs/05-배포.md)** | Fly.io 배포 방법과 운영·요금 | **배포하는 분** |

---

## ⚠️ 무엇이 진짜이고 무엇이 가짜인가

이 표가 이 프로젝트에서 **가장 중요한 내용**입니다.

| 기능 | 신뢰도 |
|---|---|
| 구조 내려받기 · 3D 뷰어 · 포켓 탐지 | ✅ 정상 |
| 분자량 · logP | ✅ 진짜 (RDKit 정확 계산) |
| **스크리닝 ΔG 점수** | ❌ **가짜 — 모의값** (SMILES 해시 기반 난수) |
| **상호작용 분석 — 공결정 리간드** | ✅ **진짜, 문헌 검증 완료** |
| **상호작용 분석 — 화합물 도킹** | ⚠️ **진짜 계산이나 정확도 낮음** (4회 중 1~2회만 성공) |

스크리닝 점수는 화면과 작업 흐름을 확인하기 위한 모의값입니다.
같은 화합물은 늘 같은 점수가 나오지만 과학적 의미는 없습니다.
실제 엔진 연결 지점은 `app/services/docking.py`의 `VinaEngine` 클래스입니다.

진짜 계산은 **상호작용 분석 탭**에 있습니다 → [2-1절](#2-1-상호작용-분석--여기만-실제-계산입니다)

---

## 1. 실행 방법

### 맥 / 리눅스
```bash
cd docksuite
./run.sh
```

### 윈도우
```bat
cd docksuite
run.bat
```

### 직접 실행
```bash
pip install -r requirements.txt
uvicorn app.main:app --reload --port 8000
```

브라우저에서 <http://127.0.0.1:8000> 을 엽니다.
API 문서는 <http://127.0.0.1:8000/docs> 에서 바로 시험해 볼 수 있습니다.

### 배포된 주소

설치 없이 바로 써 보려면 **<https://docksuite.fly.dev>** 를 여세요.

> 3분 넘게 아무도 안 쓰면 서버가 잠듭니다. 잠든 뒤 첫 접속은
> 깨어나느라 **10~30초** 걸립니다. 기다렸다 새로고침하세요.
>
> 도킹은 **로컬 실행이 훨씬 빠릅니다.** 배포 서버는 CPU 1개라
> 탐색량이 8로 묶여 있습니다. 구조 보기와 상호작용 분석은 빠릅니다.

### 직접 서버에 올리려면

[`Dockerfile`](Dockerfile) 하나로 Fly.io나 Cloudflare Containers에 올릴 수 있습니다.
절차와 요금은 [05-배포.md](docs/05-배포.md) 를 보세요.

> Cloudflare Workers & Pages에는 **올릴 수 없습니다** — rdkit이 Workers의
> 파이썬 환경(Pyodide)에 없고, 의존성 182 MB가 번들 상한 64 MiB를 넘습니다.

---

## 2. 화면 사용 순서

| 단계 | 하는 일 | 비고 |
|---|---|---|
| 1 | PDB ID 입력 → **불러오기** | `1IEP`(BCR-ABL + 이매티닙), `3PBL`, `6LU7` 등 |
| 2 | **샘플 라이브러리** 클릭 | `data/ligands.csv`의 화합물 20종 |
| 3 | **포켓 자동 탐지** | 공결정 리간드 무게중심을 박스 중심으로 설정 |
| 4 | **스크리닝 실행** | 진행률 폴링 → 결과 표 → CSV 내려받기 |
| 5 | 오른쪽 **상호작용 분석** 탭 | 수소결합·소수성·π-스태킹과 결합 에너지 |

표 머리글을 누르면 정렬되고, 행을 누르면 뷰어에 라벨이 붙습니다.
리간드 목록에서 **선택한 것만 보기**를 켜면 체크한 화합물만 남습니다.

---

## 2-1. 상호작용 분석 — 여기만 실제 계산입니다

스크리닝 점수(ΔG, LE)는 **모의값**이지만, 상호작용 분석 탭의 값은
실제로 계산한 것입니다. 두 가지 모드가 있고 **신뢰도가 전혀 다릅니다.**

### 공결정 리간드 (믿을 수 있음)

PDB 파일에 좌표가 들어 있는 리간드(1IEP의 `STI`, 3OLU의 `1AG` 등)를
그대로 쓰므로 거리·각도가 전부 실측값입니다. 에너지는 AutoDock Vina
채점 함수(Trott & Olson 2010)를 `app/services/interactions.py`에
그대로 구현해 계산합니다. 도킹이 아니라 채점만 하므로 Vina의
`--score_only`와 같은 계산입니다.

검증 — 1IEP(BCR-ABL + 이매티닙)에서 ΔG **−12.99 kcal/mol**,
THR315(게이트키퍼)·MET318(힌지) 수소결합, TYR253·PHE317 π-스태킹이
검출됩니다. 문헌에 알려진 결합 양상과 일치합니다.

검출하는 상호작용: 수소결합, 소수성 접촉, π-스태킹(평행/T자형),
π-양이온, 염다리, 할로젠 결합, 금속 배위.

> 당사슬(NAG 등)처럼 단백질에 **공유결합**된 그룹은 결합 거리 1.4 Å가
> 통째로 충돌 반발로 들어가 ΔG가 양수로 나옵니다. 화면에서 경고를
> 띄우며, 이때는 상호작용 목록만 참고하면 됩니다.

### 스크리닝 화합물 도킹 (참고용)

SMILES에는 좌표가 없어 포즈를 직접 찾아야 합니다.
`app/services/posing.py`가 RDKit ETKDG로 3D 구조를 만들고,
회전가능결합을 축으로 하는 토션 트리를 세운 뒤, 위치·방향·토션을
변수로 두고 담금질 몬테카를로 + 해석적 기울기 국소 최적화로
Vina 점수가 가장 낮은 배치를 찾습니다. 출발점은 프로세스별로
나눠 병렬 실행합니다.

**한계가 분명합니다.** 1IEP 이매티닙 재도킹으로 측정한 결과:

| 탐색량(exhaustiveness) | 소요 시간 | 결정 구조와의 RMSD (4회) |
|---|---|---|
| 224 | 약 45초 (15코어) | 12.1 / 5.2 / 3.3 / **1.3** Å |

즉 4회 중 1~2회만 올바른 자리를 찾습니다. 점수 함수 자체는 정상이라
(결정 좌표에서 국소 최적화하면 RMSD 0.23 Å로 수렴) **전역 탐색량이
부족한 것**이며, 실제 Vina 수준이 되려면 그리드 맵 선계산이 필요합니다.
정확한 결과가 필요하면 AutoDock Vina를 설치해
`docking.py`의 `VinaEngine`을 연결하세요.

> 사내망이나 오프라인 강의실처럼 `files.rcsb.org` 접속이 막힌 환경에서는
> `data/sample_structure.pdb`(합성 모델)로 자동 대체되어 화면은 그대로 돌아갑니다.
> 이 파일은 실제 PDB 엔트리가 아니며, 뷰어 동작 확인용입니다.

---

## 3. 폴더 구조

```
docksuite/
├─ app/
│  ├─ main.py                 FastAPI 엔트리포인트, 라우팅
│  ├─ models/schemas.py       요청·응답 데이터 모델 (Pydantic)
│  └─ services/
│     ├─ rcsb.py              RCSB 내려받기, 캐시, 포켓 중심 추정
│     ├─ interactions.py      Vina 채점 함수, 상호작용 기하 판정
│     ├─ posing.py            SMILES → 3D, 토션 트리, 유연 도킹
│     └─ docking.py           도킹 엔진 어댑터 + 작업 큐
├─ static/
│  ├─ index.html              3단 데스크톱 레이아웃
│  ├─ css/style.css           다크 테마
│  └─ js/
│     ├─ viewer.js            3Dmol.js 래퍼
│     └─ app.js               화면 상태 관리, 폴링
├─ data/
│  ├─ ligands.csv             샘플 화합물 라이브러리
│  └─ sample_structure.pdb    오프라인 대체 구조(합성)
├─ docs/                     문서 (사용설명서·구현정리·점검표·후속작업·배포)
├─ Dockerfile                컨테이너 이미지 설계도 (Fly.io·Cloudflare 공통)
├─ fly.toml                  Fly.io 배포 설정 ← 현재 쓰는 것
├─ wrangler.jsonc            Cloudflare Containers 설정 (보류)
├─ src/index.ts              Cloudflare Worker 진입점 (보류)
└─ requirements.txt
```

---

## 4. 실전 전환 — 모의값을 실제 계산으로 바꾸기

### 4-1. 단백질 준비
```python
from pdbfixer import PDBFixer
from openmm.app import PDBFile

fixer = PDBFixer(filename="1IEP.pdb")
fixer.removeHeterogens(keepWater=False)   # 물·첨가물 제거
fixer.findMissingResidues()
fixer.findMissingAtoms()
fixer.addMissingAtoms()                   # 결측 원자 보충
fixer.addMissingHydrogens(7.4)            # pH 7.4 기준 수소 추가
PDBFile.writeFile(fixer.topology, fixer.positions, open("rec_prep.pdb", "w"))
```
이어서 Meeko로 PDBQT 변환: `mk_prepare_receptor.py -i rec_prep.pdb -o rec.pdbqt`

### 4-2. 리간드 준비
```python
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
AllChem.EmbedMolecule(mol, randomSeed=42)   # 3D 좌표 생성
AllChem.MMFFOptimizeMolecule(mol)           # 힘장 최소화
prep = MoleculePreparation(); prep.prepare(mol)
pdbqt = PDBQTWriterLegacy.write_string(prep.setup)[0]
```

### 4-3. 도킹 실행
```python
from vina import Vina

v = Vina(sf_name="vina")
v.set_receptor("rec.pdbqt")
v.set_ligand_from_string(pdbqt)
v.compute_vina_maps(center=[c.x, c.y, c.z], box_size=[22, 22, 22])
v.dock(exhaustiveness=16, n_poses=9)
energies = v.energies()        # [[affinity, rmsd_lb, rmsd_ub], ...]
```

`app/services/docking.py`의 `VinaEngine.dock_one()`에 위 내용을 넣고,
`create_job(..., engine="vina")`로 바꾸면 화면은 그대로 두고 엔진만 교체됩니다.

---

## 5. 오픈소스 대응표

| Schrödinger 구성 요소 | 오픈소스 대안 |
|---|---|
| Maestro (GUI) | 이 프로젝트 · PyMOL(open-source) · Mol* · NGL Viewer |
| Protein Preparation Wizard | PDBFixer + OpenMM, `reduce`, PROPKA |
| LigPrep | RDKit + Open Babel, Meeko, Dimorphite-DL |
| Glide (도킹) | AutoDock Vina, smina, QuickVina2, gnina(CNN 스코어) |
| Glide SP/XP 스코어 | Vina/Vinardo 스코어 함수, gnina CNN, RF-Score |
| Induced Fit Docking | gnina 유연 도킹, DiffDock(확산모델 기반) |
| Desmond (MD) | OpenMM, GROMACS |
| MM-GBSA | gmx_MMPBSA, OpenMM + 사용자 스크립트 |
| 상호작용 다이어그램 | ProLIF, PLIP |
| Jaguar (양자계산) | Psi4, xtb |
| 구조 예측 (AlphaFold 상당) | ColabFold, OpenFold, Boltz, Chai-1, ESMFold |

성능은 Glide보다 떨어지는 항목이 분명히 있습니다. 특히 스코어 함수의
히트 재현율(enrichment)과 포즈 정확도에서 차이가 납니다. 다만 작업 흐름을
배우고 파이프라인을 세우는 목적이라면 전 과정을 오픈소스로 덮을 수 있습니다.

---

## 6. 라이선스 유의사항

구성 요소마다 라이선스가 크게 다릅니다. **배포·상업적 사용 전에 각 프로젝트의
현재 라이선스 문서를 직접 확인하세요.** 특히 다음을 주의합니다.

- Open Babel은 GPL 계열이라 정적 링크 시 파생물 전체에 영향을 줄 수 있습니다.
- 구조 예측 모델은 코드와 **가중치의 라이선스가 따로**입니다. 일부 모델의
  가중치는 비상업적 용도로 제한됩니다.
- PDB의 구조 데이터 자체는 자유롭게 쓸 수 있지만, 인용 조건을 확인하세요.

이 목업 코드 자체에는 별도 제한을 두지 않았습니다.
