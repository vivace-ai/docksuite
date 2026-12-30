/* 3D 분자 뷰어 래퍼
 *
 * 3Dmol.js를 직접 쓰면 호출이 길어지므로 필요한 기능만 묶어 두었다.
 * 교체하고 싶다면 NGL Viewer나 Mol* 로 바꿔도 아래 메서드 이름만 맞추면 된다.
 */

/** 상호작용 종류별 색 — 표와 뷰어가 같은 색을 쓰도록 한곳에 모아 둔다 */
const INTERACTION_COLORS = {
  hbond:      "#4ea8de",   // 수소결합 — 파랑
  hydrophobic:"#9aa7b4",   // 소수성 접촉 — 회색
  pistack:    "#b48ef0",   // π-스태킹 — 보라
  pication:   "#e8914b",   // π-양이온 — 주황
  saltbridge: "#e8d44b",   // 염다리 — 노랑
  halogen:    "#5fd0a0",   // 할로젠 결합 — 청록
  metal:      "#e06c75",   // 금속 배위 — 빨강
};

const Viewer = (() => {
  let view = null;          // 3Dmol GLViewer 인스턴스
  let boxShape = null;      // 그리드 박스 도형 핸들
  let currentStyle = "cartoon";
  let spinning = false;
  let interactionShapes = [];   // 상호작용 점선 핸들
  let poseModel = null;         // 도킹한 포즈를 따로 올릴 때 쓰는 모델

  /** 뷰어를 처음 한 번 만든다 */
  function init(elementId) {
    view = $3Dmol.createViewer(document.getElementById(elementId), {
      backgroundColor: "#0b0f14",
      antialias: true,
    });
    return view;
  }

  /** PDB 텍스트를 받아 화면에 그린다 */
  function loadPDB(pdbText) {
    view.clear();
    boxShape = null;
    interactionShapes = [];
    poseModel = null;
    view.addModel(pdbText, "pdb");
    applyStyle(currentStyle);
    view.zoomTo();
    view.render();
  }

  /** 표현 방식 전환 (카툰 / 스틱 / 스페이스필 / 표면) */
  function applyStyle(style) {
    currentStyle = style;
    view.setStyle({}, {});          // 기존 표현 초기화
    view.removeAllSurfaces();

    if (style === "cartoon") {
      // 2차 구조를 무지개색으로 — 단백질 접힘을 한눈에 보기 좋다
      view.setStyle({ hetflag: false }, { cartoon: { color: "spectrum" } });
    } else if (style === "stick") {
      view.setStyle({ hetflag: false }, { stick: { radius: 0.14 } });
    } else if (style === "sphere") {
      view.setStyle({ hetflag: false }, { sphere: { scale: 0.75 } });
    } else if (style === "surface") {
      view.setStyle({ hetflag: false }, { cartoon: { color: "#3a4a5c" } });
      view.addSurface($3Dmol.SurfaceType.VDW, {
        opacity: 0.72, color: "#4e7a9e",
      }, { hetflag: false });
    }

    // 리간드(HETATM)는 어떤 모드에서도 굵은 스틱 + 원소색으로 강조한다
    view.setStyle({ hetflag: true }, {
      stick: { radius: 0.24, colorscheme: "greenCarbon" },
      sphere: { scale: 0.26 },
    });
    // 물 분자는 가려 둔다 (화면이 지저분해지므로)
    view.setStyle({ resn: "HOH" }, { sphere: { scale: 0.12, color: "#2f4a5c" } });

    view.render();
  }

  /** 도킹 그리드 박스를 반투명 상자로 표시 */
  function showBox(c, s) {
    if (boxShape) { view.removeShape(boxShape); boxShape = null; }
    boxShape = view.addBox({
      center: { x: c.x, y: c.y, z: c.z },
      dimensions: { w: s.x, h: s.y, d: s.z },
      color: "#4ea8de",
      opacity: 0.18,
      wireframe: false,
    });
    view.render();
  }

  function hideBox() {
    if (boxShape) { view.removeShape(boxShape); boxShape = null; view.render(); }
  }

  /** 그리드 박스(중심 c, 크기 s) 안의 원자들이 화면에 차도록 카메라 이동
   *  zoomTo()는 좌표가 아니라 원자 선택 조건을 받으므로, 박스 안 원자를 골라 넘긴다. */
  function focusOn(c, s) {
    const pad = 1.8;   // 박스보다 조금 넓게 잡아 주변 잔기도 함께 보이게 한다
    const inBox = (a) =>
      Math.abs(a.x - c.x) <= (s.x * pad) / 2 &&
      Math.abs(a.y - c.y) <= (s.y * pad) / 2 &&
      Math.abs(a.z - c.z) <= (s.z * pad) / 2;
    const hasAtoms = view.selectedAtoms({ predicate: inBox }).length > 0;
    view.zoomTo(hasAtoms ? { predicate: inBox } : {});   // 빈 선택이면 구조 전체
    view.zoom(0.85);
    view.render();
  }

  function toggleSpin() {
    spinning = !spinning;
    view.spin(spinning ? "y" : false);
    return spinning;
  }

  function resetView() {
    view.zoomTo();
    view.render();
  }

  /** 상위 결과를 강조하기 위한 라벨 */
  function labelLigand(text, c) {
    view.removeAllLabels();
    if (!text) { view.render(); return; }
    view.addLabel(text, {
      position: { x: c.x, y: c.y, z: c.z },
      backgroundColor: "#1d2630",
      backgroundOpacity: 0.85,
      fontColor: "#d6dde6",
      fontSize: 11,
      borderColor: "#4ea8de",
      borderThickness: 1,
    });
    view.render();
  }

  // ── 상호작용 표시 ───────────────────────────────────────────

  /** 상호작용을 점선으로 그리고, 닿는 잔기를 스틱으로 드러낸다
   *
   *  inters : 서버가 보내 준 상호작용 목록
   *  focus  : 그려 놓고 그 자리로 카메라를 옮길지 여부
   */
  function showInteractions(inters, focus = true) {
    clearInteractions();
    if (!inters || !inters.length) { view.render(); return; }

    // 1) 상호작용마다 점선 하나
    inters.forEach((it) => {
      if (!it.lig_xyz || !it.prot_xyz) return;
      const shape = view.addCylinder({
        start: { x: it.lig_xyz[0], y: it.lig_xyz[1], z: it.lig_xyz[2] },
        end: { x: it.prot_xyz[0], y: it.prot_xyz[1], z: it.prot_xyz[2] },
        radius: 0.055,
        dashed: true,
        dashLength: 0.3,
        gapLength: 0.22,
        fromCap: 1, toCap: 1,
        color: INTERACTION_COLORS[it.type] || "#ffffff",
      });
      interactionShapes.push(shape);
    });

    // 2) 상호작용에 참여한 잔기를 얇은 스틱으로 보이게 한다
    const sel = residueSelection(inters);
    if (sel) {
      view.addStyle(sel, { stick: { radius: 0.12, colorscheme: "cyanCarbon" } });
      // 잔기 이름표 — 겹치지 않도록 잔기마다 하나만
      const seen = new Set();
      inters.forEach((it) => {
        if (!it.residue || seen.has(it.residue) || !it.prot_xyz) return;
        seen.add(it.residue);
        view.addLabel(it.residue, {
          position: { x: it.prot_xyz[0], y: it.prot_xyz[1], z: it.prot_xyz[2] },
          backgroundColor: "#0b0f14", backgroundOpacity: 0.65,
          fontColor: "#cfe3f5", fontSize: 10, borderThickness: 0,
          inFront: true,
        });
      });
    }

    if (focus) {
      const pts = inters.filter((i) => i.lig_xyz).map((i) => i.lig_xyz);
      if (pts.length) {
        const c = pts.reduce((a, p) => [a[0] + p[0], a[1] + p[1], a[2] + p[2]],
                             [0, 0, 0]).map((v) => v / pts.length);
        focusOn({ x: c[0], y: c[1], z: c[2] }, { x: 16, y: 16, z: 16 });
      }
    }
    view.render();
  }

  /** 상호작용 목록에 나오는 잔기들을 3Dmol 선택 조건으로 바꾼다 */
  function residueSelection(inters) {
    const byChain = {};
    inters.forEach((it) => {
      if (!it.resseq) return;
      const ch = it.chain || "";
      (byChain[ch] = byChain[ch] || new Set()).add(parseInt(it.resseq, 10));
    });
    const parts = Object.entries(byChain).map(([ch, set]) => {
      const s = { resi: [...set] };
      if (ch) s.chain = ch;
      return s;
    });
    if (!parts.length) return null;
    return parts.length === 1 ? parts[0] : { or: parts };
  }

  function clearInteractions() {
    interactionShapes.forEach((s) => view.removeShape(s));
    interactionShapes = [];
    view.removeAllLabels();
    applyStyle(currentStyle);     // 잔기 강조도 함께 지운다
  }

  /** 도킹으로 만든 포즈를 구조 위에 겹쳐 올린다 */
  function showPose(posePdb) {
    if (poseModel) { view.removeModel(poseModel); poseModel = null; }
    if (!posePdb) { view.render(); return; }
    poseModel = view.addModel(posePdb, "pdb");
    poseModel.setStyle({}, {
      stick: { radius: 0.2, colorscheme: "magentaCarbon" },
    });
    view.render();
  }

  function removePose() { showPose(null); }

  /** 특정 잔기 하나로 카메라를 옮기고 강조한다 (표에서 눌렀을 때) */
  function highlightResidue(resseq, chain) {
    const sel = { resi: parseInt(resseq, 10) };
    if (chain) sel.chain = chain;
    view.addStyle(sel, { stick: { radius: 0.22, colorscheme: "yellowCarbon" } });
    view.zoomTo(sel);
    view.zoom(0.7);
    view.render();
  }

  return { init, loadPDB, applyStyle, showBox, hideBox, focusOn,
           toggleSpin, resetView, labelLigand,
           showInteractions, clearInteractions, showPose, removePose,
           highlightResidue };
})();
