/* 화면 동작 전체를 담당하는 스크립트
 *
 * 흐름:
 *   PDB 불러오기 → 포켓 자동 탐지 → 리간드 선택 → 스크리닝 실행
 *   → 1초 간격 폴링으로 진행률 갱신 → 결과 표 렌더링
 */

// ── 자주 쓰는 DOM 접근을 짧게 ─────────────────────────────
const $ = (id) => document.getElementById(id);

// ── 애플리케이션 상태 ─────────────────────────────────────
const state = {
  structure: null,   // 서버에서 받은 구조 정보
  library: [],       // 리간드 전체 목록
  selected: new Set(),
  jobId: null,
  results: [],
  sortKey: "rank",
  sortAsc: true,
  pollTimer: null,
  cocrystals: [],    // 구조에 들어 있는 공결정 리간드 목록
  analysis: null,    // 지금 보고 있는 상호작용 분석 결과
  source: "cocrystal",   // cocrystal(실측 좌표) 또는 docked(직접 도킹)
  poseCandidates: [],    // 도킹 대상 후보 목록
};

/** 상호작용 종류별 한글 이름 — 범례에 쓴다 */
const TYPE_LABELS = {
  hbond: "수소결합", hydrophobic: "소수성 접촉", pistack: "π-스태킹",
  pication: "π-양이온", saltbridge: "염다리", halogen: "할로젠 결합",
  metal: "금속 배위",
};

// ── 초기화 ────────────────────────────────────────────────
window.addEventListener("DOMContentLoaded", () => {
  Viewer.init("viewer");
  bindEvents();
  setStatus("준비됨 — PDB ID를 입력하고 불러오기를 누르세요.");
});

function bindEvents() {
  $("btnFetch").onclick = fetchStructure;
  $("pdbId").addEventListener("keydown", (e) => { if (e.key === "Enter") fetchStructure(); });

  $("btnLoadLib").onclick = loadLibrary;
  $("btnSelectAll").onclick = toggleSelectAll;
  $("onlySelected").onchange = renderLibrary;

  $("btnAutoBox").onclick = autoDetectPocket;
  $("showBox").onchange = refreshBox;
  ["cx", "cy", "cz", "sx", "sy", "sz"].forEach((id) =>
    $(id).addEventListener("input", refreshBox)
  );

  $("exh").oninput = (e) => ($("exhVal").textContent = e.target.value);
  $("modes").oninput = (e) => ($("modeVal").textContent = e.target.value);

  $("btnRun").onclick = runScreening;
  $("btnCsv").onclick = () => window.open(`/api/jobs/${state.jobId}/csv`, "_blank");
  $("filter").oninput = renderResults;

  document.querySelectorAll(".styleBtn").forEach((btn) => {
    btn.onclick = () => {
      document.querySelectorAll(".styleBtn").forEach((b) => b.classList.remove("active"));
      btn.classList.add("active");
      Viewer.applyStyle(btn.dataset.style);
      refreshBox();
    };
  });
  $("btnSpin").onclick = (e) => {
    const on = Viewer.toggleSpin();
    e.target.classList.toggle("active", on);
  };
  $("btnReset").onclick = () => Viewer.resetView();

  // 오른쪽 패널 탭 전환
  document.querySelectorAll(".tab").forEach((btn) => {
    btn.onclick = () => {
      document.querySelectorAll(".tab").forEach((b) =>
        b.classList.toggle("active", b === btn));
      document.querySelectorAll(".tabpane").forEach((p) =>
        p.classList.toggle("hidden", p.id !== `pane-${btn.dataset.tab}`));
      // 상호작용 탭을 처음 열 때, 공결정 쪽이면 바로 분석한다
      if (btn.dataset.tab === "inter" && state.structure
          && !state.analysis && state.source === "cocrystal") {
        loadInteractions();
      }
    };
  });
  $("interLigand").onchange = () => loadInteractions($("interLigand").value);

  // 공결정 / 도킹 전환
  document.querySelectorAll(".srcBtn").forEach((btn) => {
    btn.onclick = () => {
      document.querySelectorAll(".srcBtn").forEach((b) =>
        b.classList.toggle("active", b === btn));
      const docked = btn.dataset.src === "docked";
      $("srcCocrystal").classList.toggle("hidden", docked);
      $("srcDocked").classList.toggle("hidden", !docked);
      state.source = btn.dataset.src;
      if (docked) { fillPoseLigands(); } else { Viewer.removePose(); }
      clearAnalysisView();
    };
  });
  $("btnDock").onclick = runDocking;

  document.querySelectorAll("#resultTable th").forEach((th) => {
    th.onclick = () => {
      const key = th.dataset.sort;
      if (state.sortKey === key) state.sortAsc = !state.sortAsc;
      else { state.sortKey = key; state.sortAsc = true; }
      renderResults();
    };
  });
}

// ── 1단계: 구조 불러오기 ──────────────────────────────────
async function fetchStructure() {
  const pdbId = $("pdbId").value.trim().toUpperCase();
  if (pdbId.length !== 4) { setStatus("PDB ID는 네 글자여야 합니다.", true); return; }

  setStatus(`${pdbId} 구조를 받는 중...`);
  $("btnFetch").disabled = true;

  try {
    const res = await fetch(`/api/structure/${pdbId}`);
    if (!res.ok) throw new Error((await res.json()).detail || res.statusText);
    const data = await res.json();
    state.structure = data;

    Viewer.loadPDB(data.pdb_text);
    renderTargetInfo(data);

    // 서버가 추정한 포켓 중심을 바로 입력란에 채운다
    const c = data.suggested_center;
    $("cx").value = c.center_x; $("cy").value = c.center_y; $("cz").value = c.center_z;
    refreshBox();
    Viewer.resetView();   // 처음에는 구조 전체를 보여 준다 (포켓 확대는 "포켓 자동 탐지")

    const atomCount = (data.pdb_text.match(/^ATOM/gm) || []).length;
    $("viewerStatus").textContent =
      `${data.pdb_id} · 원자 ${atomCount.toLocaleString()}개 · 체인 ${data.chains.join(", ") || "—"}`;
    updateRunButton();
    setStatus(`${pdbId} 불러오기 완료 (출처: ${sourceLabel(data.source)})`);
    loadCocrystalList(pdbId);
  } catch (err) {
    setStatus(`구조를 불러오지 못했습니다: ${err.message}`, true);
  } finally {
    $("btnFetch").disabled = false;
  }
}

function sourceLabel(s) {
  return { rcsb: "RCSB 직접 내려받음", cache: "로컬 캐시", sample: "오프라인 샘플" }[s] || s;
}

function renderTargetInfo(d) {
  const box = $("targetInfo");
  box.classList.remove("empty");
  const het = d.hetatms.filter((h) => h !== "HOH").slice(0, 6);
  box.innerHTML = `
    <dl>
      <dt>ID</dt><dd>${d.pdb_id}</dd>
      <dt>제목</dt><dd>${esc(d.title).slice(0, 90)}</dd>
      <dt>실험법</dt><dd>${esc(d.method)}</dd>
      <dt>해상도</dt><dd>${d.resolution ? d.resolution + " Å" : "—"}</dd>
      <dt>체인</dt><dd>${d.chains.join(", ") || "—"}</dd>
      <dt>리간드</dt><dd>${het.map((h) => `<span class="tag">${h}</span>`).join("") || "—"}</dd>
    </dl>
    ${d.source === "sample" ? '<div class="hint"><span class="tag warn">오프라인</span> 네트워크에 연결되지 않아 샘플 구조를 표시합니다.</div>' : ""}
  `;
}

// ── 2단계: 리간드 라이브러리 ──────────────────────────────
async function loadLibrary() {
  setStatus("라이브러리를 불러오는 중...");
  const res = await fetch("/api/library");
  state.library = await res.json();
  state.selected = new Set(state.library.map((l) => l.ligand_id));  // 기본 전체 선택
  renderLibrary();
  setStatus(`화합물 ${state.library.length}개를 불러왔습니다.`);
}

function renderLibrary() {
  const el = $("ligandList");
  if (!state.library.length) {
    el.className = "liglist empty";
    el.textContent = "라이브러리를 불러오세요.";
    return;
  }

  // '선택한 것만 보기'가 켜져 있으면 체크된 화합물만 목록에 남긴다
  const onlySel = $("onlySelected") && $("onlySelected").checked;
  const shown = onlySel
    ? state.library.filter((l) => state.selected.has(l.ligand_id))
    : state.library;

  if (!shown.length) {
    el.className = "liglist empty";
    el.textContent = "선택한 화합물이 없습니다.";
    updateRunButton();
    return;
  }

  el.className = "liglist";
  el.innerHTML = shown.map((l) => `
    <label class="ligrow">
      <input type="checkbox" data-id="${l.ligand_id}" ${state.selected.has(l.ligand_id) ? "checked" : ""}>
      <span class="nm">${esc(l.name)}<br><span class="sm">${esc(l.smiles).slice(0, 34)}</span></span>
    </label>
  `).join("");

  el.querySelectorAll("input").forEach((cb) => {
    cb.onchange = () => {
      cb.checked ? state.selected.add(cb.dataset.id) : state.selected.delete(cb.dataset.id);
      // 걸러 보는 중이라면 방금 해제한 줄을 목록에서 빼 준다
      if ($("onlySelected") && $("onlySelected").checked) renderLibrary();
      else updateRunButton();
    };
  });
  updateRunButton();
}

function toggleSelectAll() {
  const all = state.selected.size === state.library.length;
  state.selected = all ? new Set() : new Set(state.library.map((l) => l.ligand_id));
  renderLibrary();
}

function updateRunButton() {
  $("ligCount").textContent = state.library.length
    ? `${state.selected.size} / ${state.library.length}`
    : state.selected.size;
  $("btnRun").disabled = !(state.structure && state.selected.size > 0);
}

// ── 3단계: 그리드 박스 ────────────────────────────────────
function currentGrid() {
  return {
    center_x: +$("cx").value, center_y: +$("cy").value, center_z: +$("cz").value,
    size_x: +$("sx").value, size_y: +$("sy").value, size_z: +$("sz").value,
  };
}

function refreshBox() {
  const g = currentGrid();
  $("coordLabel").textContent =
    `center (${g.center_x.toFixed(1)}, ${g.center_y.toFixed(1)}, ${g.center_z.toFixed(1)}) · ` +
    `size ${g.size_x}×${g.size_y}×${g.size_z} Å`;
  if (!state.structure) return;
  if ($("showBox").checked) {
    Viewer.showBox(
      { x: g.center_x, y: g.center_y, z: g.center_z },
      { x: g.size_x, y: g.size_y, z: g.size_z }
    );
  } else {
    Viewer.hideBox();
  }
}

function autoDetectPocket() {
  if (!state.structure) { setStatus("먼저 구조를 불러오세요.", true); return; }
  const c = state.structure.suggested_center;
  $("cx").value = c.center_x; $("cy").value = c.center_y; $("cz").value = c.center_z;
  refreshBox();
  const g = currentGrid();
  Viewer.focusOn(
    { x: g.center_x, y: g.center_y, z: g.center_z },
    { x: g.size_x, y: g.size_y, z: g.size_z }
  );
  setStatus(c.based_on
    ? `공결정 리간드 ${c.based_on} 무게중심을 포켓 중심으로 설정했습니다.`
    : "리간드가 없어 단백질 전체 무게중심을 사용했습니다.");
}

// ── 4단계: 스크리닝 실행 ──────────────────────────────────
async function runScreening() {
  const ligands = state.library
    .filter((l) => state.selected.has(l.ligand_id))
    .map((l) => ({ ligand_id: l.ligand_id, name: l.name, smiles: l.smiles }));

  const body = {
    pdb_id: state.structure.pdb_id,
    grid: currentGrid(),
    ligands,
    exhaustiveness: +$("exh").value,
    num_modes: +$("modes").value,
  };

  $("btnRun").disabled = true;
  $("progressWrap").classList.remove("hidden");
  setStatus("스크리닝을 시작합니다...");

  const res = await fetch("/api/jobs", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body),
  });
  if (!res.ok) {
    setStatus("작업 등록에 실패했습니다.", true);
    $("btnRun").disabled = false;
    return;
  }
  const { job_id } = await res.json();
  state.jobId = job_id;
  pollJob();
}

function pollJob() {
  clearInterval(state.pollTimer);
  state.pollTimer = setInterval(async () => {
    const res = await fetch(`/api/jobs/${state.jobId}`);
    if (!res.ok) { clearInterval(state.pollTimer); return; }
    const job = await res.json();

    $("bar").style.width = `${(job.progress * 100).toFixed(1)}%`;
    $("progressText").textContent = `${job.message} (${job.finished}/${job.total})`;

    if (job.state === "done") {
      clearInterval(state.pollTimer);
      state.results = job.results || [];
      renderResults();
      renderSummary();
      $("btnCsv").disabled = false;
      $("btnRun").disabled = false;
      fillPoseLigands();   // 도킹 대상 목록을 결과 순위대로 다시 채운다
      setStatus(`스크리닝 완료 — 화합물 ${state.results.length}개 순위 산출`);
    } else if (job.state === "failed") {
      clearInterval(state.pollTimer);
      $("btnRun").disabled = false;
      setStatus(job.message, true);
    }
  }, 700);
}

// ── 결과 표 ───────────────────────────────────────────────
function renderResults() {
  const tbody = document.querySelector("#resultTable tbody");
  const q = $("filter").value.trim().toLowerCase();

  let rows = state.results.filter((r) =>
    !q || r.name.toLowerCase().includes(q) || r.smiles.toLowerCase().includes(q)
  );

  const k = state.sortKey;
  rows.sort((a, b) => {
    const va = a[k], vb = b[k];
    const cmp = typeof va === "string" ? va.localeCompare(vb) : va - vb;
    return state.sortAsc ? cmp : -cmp;
  });

  if (!rows.length) {
    tbody.innerHTML = '<tr class="placeholder"><td colspan="6">결과가 없습니다.</td></tr>';
    return;
  }

  tbody.innerHTML = rows.map((r) => `
    <tr data-id="${r.ligand_id}">
      <td class="num">${r.rank}</td>
      <td title="${esc(r.smiles)}">${esc(r.name)}</td>
      <td class="aff" style="color:${affColor(r.affinity)}">${r.affinity.toFixed(2)}</td>
      <td class="num">${r.ligand_efficiency.toFixed(3)}</td>
      <td class="num">${r.mol_weight.toFixed(0)}</td>
      <td class="num">${r.logp.toFixed(1)}</td>
    </tr>
  `).join("");

  tbody.querySelectorAll("tr").forEach((tr) => {
    tr.onclick = () => {
      tbody.querySelectorAll("tr").forEach((x) => x.classList.remove("sel"));
      tr.classList.add("sel");
      const row = state.results.find((r) => r.ligand_id === tr.dataset.id);
      const g = currentGrid();
      Viewer.labelLigand(
        `${row.name}  ${row.affinity.toFixed(2)} kcal/mol`,
        { x: g.center_x, y: g.center_y, z: g.center_z }
      );
      setStatus(`${row.name} · ΔG ${row.affinity} kcal/mol · LE ${row.ligand_efficiency}`);
    };
  });
}

/** 친화도에 따라 색을 달리해 눈에 띄게 한다 */
function affColor(a) {
  if (a <= -9) return "var(--good)";
  if (a <= -7) return "var(--accent)";
  if (a <= -5.5) return "var(--text)";
  return "var(--warn)";
}

function renderSummary() {
  const r = state.results;
  if (!r.length) return;
  const best = r[0];
  const mean = (r.reduce((s, x) => s + x.affinity, 0) / r.length).toFixed(2);
  const hits = r.filter((x) => x.affinity <= -8).length;

  $("summary").classList.remove("hidden");
  $("summary").innerHTML = `
    최고 점수 <b>${esc(best.name)}</b> · ΔG <b>${best.affinity.toFixed(2)}</b> kcal/mol<br>
    평균 ΔG <b>${mean}</b> kcal/mol · −8 이하 히트 <b>${hits}</b>건 / ${r.length}건<br>
    <span class="hint" style="margin:0">목업 점수이므로 실제 결합력과는 무관합니다.</span>
  `;
}

// ── 상호작용 분석 ─────────────────────────────────────────
//
// 공결정 리간드(PDB 안에 실제 좌표가 들어 있는 리간드)와 단백질 사이의
// 상호작용을 서버에서 계산해 받아 와 표와 3D 점선으로 보여 준다.

async function loadCocrystalList(pdbId) {
  state.cocrystals = [];
  state.analysis = null;
  const sel = $("interLigand");
  sel.innerHTML = "";
  try {
    const res = await fetch(`/api/structure/${pdbId}/ligands`);
    state.cocrystals = await res.json();
  } catch (err) {
    $("interMeta").textContent = "리간드 목록을 받지 못했습니다.";
    return;
  }
  if (!state.cocrystals.length) {
    $("interMeta").textContent =
      "이 구조에는 분석할 공결정 리간드가 없습니다 (물·첨가물 제외).";
    return;
  }
  sel.innerHTML = state.cocrystals.map((l) => `
    <option value="${esc(l.key)}">${esc(l.resname)} · 체인 ${esc(l.chain) || "—"}
      · 원자 ${l.num_atoms}개${l.is_glycan ? " (당사슬)" : ""}</option>
  `).join("");
  $("interMeta").textContent =
    `${state.cocrystals.length}개 후보 — 분석하려면 상호작용 탭을 여세요.`;
}

async function loadInteractions(key) {
  if (!state.structure) return;
  const pdbId = state.structure.pdb_id;
  const sel = $("interLigand");
  const target = key || sel.value || (state.cocrystals[0] || {}).key;
  if (!target) return;
  sel.value = target;

  $("interMeta").innerHTML = '<span class="spin"></span>상호작용을 계산하는 중...';
  try {
    const res = await fetch(
      `/api/interactions/${pdbId}?ligand=${encodeURIComponent(target)}`);
    if (!res.ok) throw new Error((await res.json()).detail || res.statusText);
    state.analysis = await res.json();
  } catch (err) {
    $("interMeta").textContent = `계산에 실패했습니다: ${err.message}`;
    return;
  }
  renderInteractions(state.analysis);
}

function renderInteractions(a) {
  // ── 리간드 정보 ─────────────────────────────────────────
  $("interMeta").innerHTML = `
    <b>${esc(a.resname)}</b> ${esc(a.chem_name).slice(0, 70)}<br>
    ${esc(a.formula)} · 중원자 ${a.num_atoms}개 · 회전가능결합 ${a.num_rotatable}개
  `;

  // ── 결합 에너지 ─────────────────────────────────────────
  const t = a.terms;
  const maxAbs = Math.max(0.1, ...Object.values(t).map((v) => Math.abs(v)));
  const termRow = (name, val) => {
    const w = (Math.abs(val) / maxAbs) * 50;
    const cls = val < 0 ? "neg" : "pos";
    return `<div class="termrow">
      <span class="tname">${name}</span>
      <span class="termbar"><i class="${cls}" style="width:${w}%"></i></span>
      <span class="tval">${val.toFixed(2)}</span></div>`;
  };
  $("interEnergy").classList.remove("hidden");
  $("interEnergy").innerHTML = `
    <div class="cap">결합 자유에너지 추정 (AutoDock Vina 채점 함수)</div>
    <div class="big-dg">${a.affinity.toFixed(2)}<span class="unit">kcal/mol</span></div>
    <div class="terms">
      ${termRow("입체 적합 1", t.gauss1)}
      ${termRow("입체 적합 2", t.gauss2)}
      ${termRow("충돌 반발", t.repulsion)}
      ${termRow("소수성", t.hydrophobic)}
      ${termRow("수소결합", t.hbond)}
    </div>
    <div class="hint" style="margin-top:7px">
      항의 합을 (1 + 0.0585 × 회전가능결합 ${a.num_rotatable})로 나눈 값입니다.
      음수일수록 결합이 유리합니다.
    </div>
    ${a.covalent ? `<div class="warnbox">
      이 리간드는 단백질과 공유결합돼 있습니다 (최단 ${a.min_distance} Å).
      결합 거리가 통째로 충돌 반발로 계산되므로 ΔG 값은 의미가 없습니다.
      상호작용 목록만 참고하세요.</div>` : ""}
  `;

  // ── 범례 ────────────────────────────────────────────────
  const kinds = Object.keys(a.counts || {});
  $("interLegend").classList.toggle("hidden", !kinds.length);
  $("interLegend").innerHTML = kinds.map((k) => `
    <span><i style="background:${INTERACTION_COLORS[k] || "#fff"}"></i>
    ${TYPE_LABELS[k] || k} ${a.counts[k]}</span>`).join("");

  // ── 상호작용 표 ─────────────────────────────────────────
  const tbody = document.querySelector("#interTable tbody");
  if (!a.interactions.length) {
    tbody.innerHTML =
      '<tr class="placeholder"><td colspan="4">검출된 상호작용이 없습니다.</td></tr>';
  } else {
    const rows = [...a.interactions].sort((x, y) => x.distance - y.distance);
    tbody.innerHTML = rows.map((it, i) => `
      <tr data-i="${i}" data-resseq="${esc(it.resseq || "")}"
          data-chain="${esc(it.chain || "")}">
        <td class="itype"><i style="background:${INTERACTION_COLORS[it.type]
          || "#fff"}"></i>${esc(it.type_ko)}</td>
        <td>${esc(it.residue)}</td>
        <td class="sm">${esc(it.ligand_atom)}–${esc(it.protein_atom)}</td>
        <td class="num">${it.distance.toFixed(2)}</td>
      </tr>`).join("");
    tbody.querySelectorAll("tr").forEach((tr) => {
      tr.onclick = () => {
        tbody.querySelectorAll("tr").forEach((x) => x.classList.remove("sel"));
        tr.classList.add("sel");
        if (tr.dataset.resseq) {
          Viewer.highlightResidue(tr.dataset.resseq, tr.dataset.chain);
        }
      };
    });
  }

  // ── 잔기별 에너지 ───────────────────────────────────────
  const rbody = document.querySelector("#resTable tbody");
  if (!a.per_residue.length) {
    rbody.innerHTML =
      '<tr class="placeholder"><td colspan="3">기여가 없습니다.</td></tr>';
  } else {
    const worst = Math.min(...a.per_residue.map((r) => r.energy), -0.01);
    rbody.innerHTML = a.per_residue.map((r) => `
      <tr data-resseq="${esc(r.resseq)}" data-chain="${esc(r.chain)}">
        <td>${esc(r.residue)}</td>
        <td class="ene" style="color:${r.energy < 0 ? "var(--good)"
          : "var(--bad)"}">${r.energy.toFixed(3)}</td>
        <td><span class="minibar"><i style="width:${
          Math.max(0, (r.energy / worst) * 100)}%"></i></span></td>
      </tr>`).join("");
    rbody.querySelectorAll("tr").forEach((tr) => {
      tr.onclick = () => {
        rbody.querySelectorAll("tr").forEach((x) => x.classList.remove("sel"));
        tr.classList.add("sel");
        Viewer.highlightResidue(tr.dataset.resseq, tr.dataset.chain);
      };
    });
  }

  $("interNote").textContent = a.source === "docked"
    ? "직접 탐색한 포즈를 기준으로 계산했습니다. 포즈가 맞다는 보장이 " +
      "없으므로 상호작용 목록도 함께 달라질 수 있습니다."
    : "실측 좌표로 계산한 값입니다. 거리와 각도는 결정 구조 그대로이고, " +
      "에너지는 Vina 채점 함수로 계산했습니다. 경험적 함수이므로 실험 " +
      "결합상수와는 차이가 납니다.";

  // ── 3D 뷰어에 점선으로 ──────────────────────────────────
  Viewer.showInteractions(a.interactions);
  const label = a.resname || a.name;
  setStatus(`${label} 상호작용 ${a.interactions.length}건 · ` +
            `ΔG ${a.affinity.toFixed(2)} kcal/mol`);
}

/** 분석 결과 영역을 비운다 (리간드 출처를 바꿀 때) */
function clearAnalysisView() {
  state.analysis = null;
  $("interEnergy").classList.add("hidden");
  $("interLegend").classList.add("hidden");
  $("interNote").textContent = "";
  document.querySelector("#interTable tbody").innerHTML =
    '<tr class="placeholder"><td colspan="4">아직 분석하지 않았습니다.</td></tr>';
  document.querySelector("#resTable tbody").innerHTML =
    '<tr class="placeholder"><td colspan="3">아직 분석하지 않았습니다.</td></tr>';
  Viewer.clearInteractions();
}

// ── 스크리닝 화합물 도킹 ──────────────────────────────────

/** 도킹 대상 목록을 채운다 — 스크리닝 결과가 있으면 그 순서대로 */
function fillPoseLigands() {
  const sel = $("poseLigand");
  const src = state.results.length
    ? state.results.map((r) => ({ id: r.ligand_id, name: r.name,
                                  smiles: r.smiles, rank: r.rank }))
    : state.library.filter((l) => state.selected.has(l.ligand_id))
        .map((l) => ({ id: l.ligand_id, name: l.name, smiles: l.smiles }));

  if (!src.length) {
    sel.innerHTML = '<option value="">라이브러리를 먼저 불러오세요</option>';
    $("btnDock").disabled = true;
    return;
  }
  $("btnDock").disabled = !state.structure;
  sel.innerHTML = src.map((l) => `
    <option value="${esc(l.id)}">${l.rank ? l.rank + "위 · " : ""}${esc(l.name)}</option>
  `).join("");
  state.poseCandidates = src;
}

async function runDocking() {
  if (!state.structure) { setStatus("먼저 구조를 불러오세요.", true); return; }
  const id = $("poseLigand").value;
  const lig = (state.poseCandidates || []).find((l) => l.id === id);
  if (!lig) return;

  $("btnDock").disabled = true;
  $("poseProgress").classList.remove("hidden");
  $("poseBar").style.width = "0%";
  $("poseText").textContent = "작업 등록 중";
  clearAnalysisView();
  Viewer.removePose();

  let jobId;
  try {
    const res = await fetch("/api/pose", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        pdb_id: state.structure.pdb_id,
        grid: currentGrid(),
        ligand: { ligand_id: lig.id, name: lig.name, smiles: lig.smiles },
        exhaustiveness: +$("exh").value,
      }),
    });
    if (!res.ok) throw new Error((await res.json()).detail || res.statusText);
    jobId = (await res.json()).job_id;
  } catch (err) {
    $("poseText").textContent = `등록 실패: ${err.message}`;
    $("btnDock").disabled = false;
    return;
  }

  setStatus(`${lig.name} 도킹 중... (탐색량에 따라 수십 초 걸립니다)`);
  const timer = setInterval(async () => {
    let job;
    try {
      job = await (await fetch(`/api/pose/${jobId}`)).json();
    } catch (err) { return; }

    $("poseBar").style.width = `${(job.progress * 100).toFixed(0)}%`;
    $("poseText").textContent = job.message;

    if (job.state === "done") {
      clearInterval(timer);
      $("btnDock").disabled = false;
      $("poseProgress").classList.add("hidden");
      const r = job.result;
      state.analysis = r;
      // 만들어 낸 포즈를 구조 위에 겹쳐 보여 준다
      Viewer.showPose(r.pose_pdb);
      r.resname = r.name;
      r.chem_name = "도킹으로 생성한 포즈";
      r.formula = r.smiles;
      r.num_atoms = (r.pose_pdb.match(/^HETATM/gm) || []).length;
      renderInteractions(r);
    } else if (job.state === "failed") {
      clearInterval(timer);
      $("btnDock").disabled = false;
      $("poseText").textContent = job.message;
      setStatus(job.message, true);
    }
  }, 1000);
}

// ── 유틸 ──────────────────────────────────────────────────
function setStatus(msg, isError = false) {
  const el = $("statusMsg");
  el.textContent = msg;
  el.style.color = isError ? "var(--bad)" : "";
}

/** 서버에서 온 문자열을 화면에 넣기 전에 HTML 특수문자를 막는다 */
function esc(s) {
  return String(s ?? "").replace(/[&<>"']/g, (c) =>
    ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c])
  );
}
