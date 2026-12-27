/* Histone Modification Explorer front end. No framework: plain JS + Plotly.
   Live data comes from the Rust API; every view degrades to a message when
   the API is unreachable. */

const API =
  new URLSearchParams(location.search).get("api") ||
  localStorage.getItem("explorer_api") ||
  "https://api.raghuramesh.com";
if (new URLSearchParams(location.search).get("api")) {
  localStorage.setItem("explorer_api", API);
}

const $ = (sel) => document.querySelector(sel);
const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const fmt = (x, d = 2) => (typeof x === "number" && isFinite(x) ? x.toFixed(d) : x);

async function jget(path) {
  const r = await fetch(API + path);
  if (!r.ok) throw new Error((await r.text()).slice(0, 200));
  return r.json();
}

function setOnline(ok, detail) {
  const el = $("#status");
  el.className = "status " + (ok ? "online" : "offline");
  el.textContent = ok
    ? `live API: ${API}`
    : `live API offline (${detail || "unreachable"}); views that need data are unavailable`;
}

// ---------------------------------------------------------------- tabs
const tabs = ["browser", "gene", "diff", "cons", "peaks", "qc"];
const loaded = {};
$("#tabs").addEventListener("click", (e) => {
  const btn = e.target.closest("button");
  if (!btn) return;
  tabs.forEach((t) => {
    $(`#tab-${t}`).hidden = t !== btn.dataset.tab;
    $(`#tabs button[data-tab="${t}"]`).classList.toggle("active", t === btn.dataset.tab);
  });
  if (!loaded[btn.dataset.tab]) {
    loaded[btn.dataset.tab] = true;
    initTab(btn.dataset.tab);
  }
});

function initTab(name) {
  if (name === "browser") initBrowser();
  if (name === "diff") initDiff();
  if (name === "cons") initCons();
  if (name === "peaks") initPeaks();
  if (name === "qc") initQC();
}

// ---------------------------------------------------------------- browser
const BROWSER = { catalog: [], data: null, signals: [] };
const MARK_COLORS = { H3K4me3: "#4363d8", H3K27ac: "#f58231", H3K27me3: "#911eb4" };

async function initBrowser() {
  try {
    const d = await jget("/api/browser/catalog");
    setOnline(true);
    BROWSER.catalog = d.signal_tracks || [];
    BROWSER.cellTypes = d.cell_types || {};
    fillCellTypes();
  } catch (e) {
    setOnline(false, e.message);
    return;
  }
  $("#browser-organism").addEventListener("change", fillCellTypes);
  $("#browser-go").addEventListener("click", loadBrowser);
  $("#browser-reset").addEventListener("click", resetView);
  $("#browser-celltype2").addEventListener("change", loadBrowser);
  $("#browser-compare").addEventListener("change", (e) => {
    $("#browser-celltype2").hidden = !e.target.checked;
    if (BROWSER.data || $("#browser-gene").value.trim()) loadBrowser();
  });
  $("#browser-gene").addEventListener("keydown", (e) => e.key === "Enter" && loadBrowser());
  $("#browser-canvas").addEventListener("click", browserClick);
  $("#browser-legend").addEventListener("click", (e) => {
    const chip = e.target.closest(".chip");
    if (!chip || !BROWSER.bands) return;
    const band = BROWSER.bands.find((b) => b.tag === chip.dataset.band);
    if (band) zoomToBand(band);
  });
}

async function fetchSignalsForWindow(start, end) {
  const datasets = [BROWSER.data, BROWSER.dataB].filter(Boolean);
  const out = [];
  for (const d of datasets) {
    const tracks = d.tracks || [];
    const part = await Promise.all(
      tracks.map(async (t) => {
        try {
          const s = await jget(
            `/api/browser/signal?track=${encodeURIComponent(t.id)}&chrom=${encodeURIComponent(d.gene.chrom)}` +
              `&start=${start}&end=${end}&bins=700`
          );
          return { meta: t, values: s.values, max: s.max || 0 };
        } catch (e) {
          return null;
        }
      })
    );
    out.push(...part.filter(Boolean));
  }
  return out;
}

async function zoomToBand(band) {
  const d = BROWSER.data;
  if (!d) return;
  const center = (band.start + band.end) / 2;
  const half = Math.max((band.end - band.start) * 3, 3000);
  const start = Math.max(Math.floor(center - half), 0);
  const end = Math.ceil(center + half);
  BROWSER.zoom = { start, end, band: band.kind === "promoter" ? "promoter" : band.tag };
  BROWSER.signals = await fetchSignalsForWindow(start, end);
  renderBrowser();
}

async function resetView() {
  const d = BROWSER.data;
  if (!d || !BROWSER.zoom) return;
  BROWSER.zoom = null;
  const dB = BROWSER.dataB;
  const start = dB ? Math.min(d.window.start, dB.window.start) : d.window.start;
  const end = dB ? Math.max(d.window.end, dB.window.end) : d.window.end;
  BROWSER.signals = await fetchSignalsForWindow(start, end);
  renderBrowser();
}

function fillCellTypes() {
  const org = $("#browser-organism").value;
  let cellTypes = (BROWSER.cellTypes && BROWSER.cellTypes[org]) || [];
  if (!cellTypes.length) {
    cellTypes = [...new Set(BROWSER.catalog.filter((t) => t.organism === org).map((t) => t.cell_type))];
  }
  if (!cellTypes.length) {
    $("#browser-celltype").innerHTML = '<option value="">(no cell types yet)</option>';
    $("#browser-celltype2").innerHTML = '<option value="">(no cell types yet)</option>';
    return;
  }
  $("#browser-celltype").innerHTML = cellTypes.map((c) => `<option value="${esc(c)}">${esc(c)}</option>`).join("");
  // compare select: same list, default to the second entry
  $("#browser-celltype2").innerHTML = cellTypes
    .map((c, i) => `<option value="${esc(c)}"${i === 1 ? " selected" : ""}>${esc(c)}</option>`)
    .join("");
}

async function loadBrowser() {
  const organism = $("#browser-organism").value;
  const gene = $("#browser-gene").value.trim();
  const cellType = $("#browser-celltype").value;
  const compareOn = $("#browser-compare").checked;
  const cellType2 = compareOn ? $("#browser-celltype2").value : null;
  $("#browser-error").textContent = "";
  $("#browser-detail").innerHTML = "";
  if (!gene) return;
  const fetchGene = (ct) =>
    jget(
      `/api/browser/gene?gene=${encodeURIComponent(gene)}&organism=${organism}` +
        `&cell_type=${encodeURIComponent(ct)}`
    );
  let d;
  try {
    d = await fetchGene(cellType);
    setOnline(true);
  } catch (e) {
    $("#browser-error").textContent = "Gene not found in " + organism + ": " + gene;
    return;
  }
  let d2 = null;
  if (compareOn && cellType2 && cellType2 !== cellType) {
    try {
      d2 = await fetchGene(cellType2);
    } catch (e) {
      $("#browser-error").textContent = "compare cell type failed: " + cellType2;
    }
  }
  BROWSER.dataB = d2;
  const fetchSignals = (d) =>
    Promise.all(
      (d.tracks || []).map(async (t) => {
        try {
          const s = await jget(
            `/api/browser/signal?track=${encodeURIComponent(t.id)}&chrom=${encodeURIComponent(d.gene.chrom)}` +
              `&start=${d.window.start}&end=${d.window.end}&bins=700`
          );
          return { meta: t, values: s.values, max: s.max || 0 };
        } catch (e) {
          return null;
        }
      })
    ).then((r) => r.filter(Boolean));
  const signals = await fetchSignals(d);
  const signals2 = d2 ? await fetchSignals(d2) : [];
  BROWSER.data = d;
  BROWSER.zoom = null;
  BROWSER.signals = signals.concat(signals2);
  renderBrowser();
}

function renderBrowser() {
  const d = BROWSER.data;
  const dB = BROWSER.dataB;
  const compareSet = !!dB;
  const baseWindow = compareSet
    ? {
        start: Math.min(d.window.start, dB.window.start),
        end: Math.max(d.window.end, dB.window.end),
      }
    : d.window;
  const view = BROWSER.zoom || baseWindow;
  const ws = view.start;
  const we = view.end;
  const canvas = $("#browser-canvas");
  const cssWidth = Math.max(canvas.parentElement.clientWidth - 2, 320);
  const dpr = window.devicePixelRatio || 1;
  const rowH = 96;
  const geneH = 52;
  const topPad = 6;
  const laneH = 16; // single-level label row above the gene track
  const laneBottom = topPad + laneH;
  const height = topPad + laneH + geneH + BROWSER.signals.length * rowH + 32;
  canvas.width = cssWidth * dpr;
  canvas.height = height * dpr;
  canvas.style.height = height + "px";
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  const style = getComputedStyle(document.documentElement);
  const accent = style.getPropertyValue("--accent").trim() || "#dc2626";
  const muted = style.getPropertyValue("--muted").trim() || "#52525b";
  const border = style.getPropertyValue("--border").trim() || "#e4e4e7";
  const text = style.getPropertyValue("--text").trim() || "#18181b";
  const W = cssWidth;
  const x = (g) => ((g - ws) / (we - ws)) * W;

  ctx.clearRect(0, 0, W, height);

  // annotation bands: promoters (merged when multiple tracks support one TSS) and enhancers
  const bands = [];
  const promoterByKey = new Map();
  (d.promoters || []).forEach((p) => {
    const k = `${p.start}:${p.end}`;
    if (!promoterByKey.has(k)) {
      const band = { ...p, kind: "promoter", tag: "promoter", set: "A", color: accent, support: [p.track] };
      promoterByKey.set(k, band);
      bands.push(band);
    } else {
      promoterByKey.get(k).support.push(p.track);
    }
  });
  (d.enhancers || []).forEach((e) => bands.push({ ...e, kind: "enhancer", tag: e.tag || "E", set: "A", color: muted }));
  // compare set B: prime-tagged, teal
  if (dB) {
    (dB.promoters || []).forEach((p) => {
      bands.push({ ...p, kind: "promoter", tag: "promoter\u2032", set: "B", color: "#0f766e", support: [p.track] });
    });
    (dB.enhancers || []).forEach((e) =>
      bands.push({ ...e, kind: "enhancer", tag: (e.tag || "E") + "\u2032", set: "B", color: "#0f766e" })
    );
  }
  bands.forEach((b) => {
    const bx0 = Math.max(x(b.start), 0);
    const bx1 = Math.min(x(b.end), W);
    if (bx1 <= bx0) return;
    const fill =
      b.kind === "promoter"
        ? b.set === "B" ? "rgba(15,118,110,0.10)" : "rgba(220,38,38,0.10)"
        : b.set === "B" ? "rgba(15,118,110,0.12)" : "rgba(120,120,130,0.12)";
    ctx.fillStyle = fill;
    ctx.fillRect(bx0, laneBottom, bx1 - bx0, height - laneBottom - 6);
    ctx.strokeStyle = b.color;
    ctx.globalAlpha = 0.55;
    ctx.strokeRect(bx0 + 0.5, laneBottom + 0.5, bx1 - bx0 - 1, height - laneBottom - 7);
    ctx.globalAlpha = 1;
  });

  // gene model
  const geneY = laneBottom + geneH / 2;
  const g = d.gene;

  ctx.strokeStyle = text;
  ctx.fillStyle = text;
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(Math.max(x(g.start), 0), geneY);
  ctx.lineTo(Math.min(x(g.end), W), geneY);
  ctx.stroke();
  (d.exons || []).forEach(([s, e]) => {
    const ex0 = Math.max(x(s), 0);
    const ex1 = Math.min(x(e), W);
    if (ex1 <= ex0) return;
    ctx.fillRect(ex0, geneY - 5, ex1 - ex0, 10);
  });

  // UCSC-style gene direction: chevrons along the introns
  const dir = g.strand === "-" ? -1 : 1;
  const gaps = [];
  let prevExon = g.start;
  (d.exons || []).forEach(([s, e]) => {
    if (s > prevExon) gaps.push([prevExon, s]);
    prevExon = Math.max(prevExon, e);
  });
  if (g.end > prevExon) gaps.push([prevExon, g.end]);
  ctx.strokeStyle = text;
  ctx.lineWidth = 1;
  gaps.forEach(([gs, ge]) => {
    const a = Math.max(x(gs), 0) + 13;
    const b = Math.min(x(ge), W) - 9;
    for (let cx = a; cx <= b; cx += 34) {
      ctx.beginPath();
      ctx.moveTo(cx - dir * 3.5, geneY - 3);
      ctx.lineTo(cx + dir * 3.5, geneY);
      ctx.lineTo(cx - dir * 3.5, geneY + 3);
      ctx.stroke();
    }
  });
  ctx.font = "600 11px system-ui, sans-serif";
  ctx.fillText(`${g.name}  ${g.chrom}:${g.start.toLocaleString()}-${g.end.toLocaleString()} (${g.strand})`, 4, geneY + 18);

  // signal tracks
  BROWSER.signals.forEach((sig, i) => {
    const yTop = laneBottom + geneH + i * rowH;
    const yBase = yTop + rowH - 18;
    const plotH = rowH - 34;
    const color = MARK_COLORS[sig.meta.mark] || "#4363d8";
    const label = `${sig.meta.mark} · ${sig.meta.condition || ""}` + (sig.meta.lifted_from ? `  (lifted from ${sig.meta.lifted_from})` : "");
    ctx.font = "600 11px system-ui, sans-serif";
    ctx.fillStyle = text;
    ctx.fillText(label, 4, yTop + 12);
    ctx.strokeStyle = border;
    ctx.beginPath();
    ctx.moveTo(0, yBase + 0.5);
    ctx.lineTo(W, yBase + 0.5);
    ctx.stroke();
    const max = Math.max(sig.max, 0.001);
    const n = sig.values.length;
    ctx.beginPath();
    ctx.moveTo(0, yBase);
    for (let b = 0; b < n; b++) {
      const bx = (b / n) * W;
      const v = sig.values[b] / max;
      ctx.lineTo(bx, yBase - v * plotH);
    }
    ctx.lineTo(W, yBase);
    ctx.closePath();
    ctx.globalAlpha = 0.35;
    ctx.fillStyle = color;
    ctx.fill();
    ctx.globalAlpha = 1;
    ctx.strokeStyle = color;
    ctx.stroke();
    ctx.fillStyle = muted;
    ctx.font = "10px system-ui, sans-serif";
    ctx.fillText("max " + sig.max.toFixed(2), W - 70, yTop + 12);
  });

  // kilobase scale along the bottom
  const scaleY = height - 14;
  const span = we - ws;
  const rawStep = span / 6;
  const pow = Math.pow(10, Math.floor(Math.log10(rawStep)));
  const nice = [1, 2, 5, 10].map((m) => m * pow).find((s) => s >= rawStep) || 10 * pow;
  ctx.strokeStyle = muted;
  ctx.fillStyle = muted;
  ctx.lineWidth = 1;
  ctx.font = "10px system-ui, sans-serif";
  ctx.beginPath();
  ctx.moveTo(0, scaleY + 0.5);
  ctx.lineTo(W, scaleY + 0.5);
  ctx.stroke();
  const firstTick = Math.ceil(ws / nice) * nice;
  ctx.textAlign = "center";
  for (let pos = firstTick; pos <= we; pos += nice) {
    const bx = x(pos);
    if (bx < 12 || bx > W - 12) continue;
    ctx.beginPath();
    ctx.moveTo(bx, scaleY);
    ctx.lineTo(bx, scaleY - 5);
    ctx.stroke();
    const kb = Math.round(pos / 1000);
    ctx.fillText(kb >= 1000 ? (kb / 1000) + "Mb" : kb + "kb", bx, scaleY + 11);
  }
  ctx.textAlign = "left";

  // labels: one level, each tag at its region's genomic center
  // (collisions are acceptable; positions track the regions)
  ctx.font = "600 10px system-ui, sans-serif";
  bands
    .filter((b) => b.end > ws && b.start < we)
    .forEach((b) => {
      const cx = (Math.max(x(b.start), 0) + Math.min(x(b.end), W)) / 2;
      ctx.fillStyle = b.color;
      ctx.textAlign = "center";
      ctx.fillText(b.tag, cx, topPad + 11);
      ctx.textAlign = "left";
    });

  // legend: aggregation disclosure and data-limitation notes first, then chips
  const aggOf = (dd) =>
    dd && dd.aggregation && dd.aggregation.aggregated
      ? `H3K27ac peak sets aggregated: ${(dd.aggregation.conditions || []).join(", ")}`
      : "";
  const limOf = (dd) => (dd && (dd.limitations || []).length ? dd.limitations.join(" · ") : "");
  const aggNote = [aggOf(d), aggOf(dB)].filter(Boolean).map((t) => `<span class="agg-note">${esc(t)}</span>`).join("");
  const limNote = [limOf(d), limOf(dB)]
    .filter(Boolean)
    .map((t) => `<span class="agg-note limit">${esc(t)}</span>`)
    .join("");
  const zoomNote = BROWSER.zoom
    ? `<span class="agg-note">zoomed to ${BROWSER.zoom.band} (${((we - ws) / 1000).toFixed(1)}kb); press Reset view to zoom out</span>`
    : "";
  const compareNote = compareSet
    ? `<span class="agg-note">compare: ${esc($("#browser-celltype").value)} (zinc, E/I) vs ${esc(
        $("#browser-celltype2").value
      )} (teal, E′/I′)</span>`
    : "";
  $("#browser-legend").innerHTML =
    zoomNote +
    compareNote +
    aggNote +
    limNote +
    bands
      .map((b) => {
        const label = b.kind === "promoter" ? b.label : `${b.tag}: ${b.label}`;
        return `<span class="chip${b.set === "B" ? " b" : ""}" data-band="${b.tag}">${esc(label)}</span>`;
      })
      .join("");
  BROWSER.bands = bands;
  $("#browser-reset").hidden = !BROWSER.zoom;
}

function browserClick(ev) {
  const d = BROWSER.data;
  if (!d || !BROWSER.bands) return;
  const dB = BROWSER.dataB;
  const baseWindow = dB
    ? {
        start: Math.min(d.window.start, dB.window.start),
        end: Math.max(d.window.end, dB.window.end),
      }
    : d.window;
  const view = BROWSER.zoom || baseWindow;
  const canvas = $("#browser-canvas");
  const rect = canvas.getBoundingClientRect();
  const gx = ((ev.clientX - rect.left) / rect.width) * (view.end - view.start) + view.start;
  const hit = BROWSER.bands.find((b) => gx >= b.start && gx <= b.end);
  const detail = $("#browser-detail");
  if (!hit) {
    detail.innerHTML = `<span class="sub">Position ${d.gene.chrom}:${Math.round(gx).toLocaleString()} — click a highlighted promoter or enhancer for details.</span>`;
    return;
  }
  const tag = hit.kind === "promoter" ? "promoter" : hit.tag;
  const conds = (hit.conditions || []).join(", ") || hit.condition || "";
  detail.innerHTML = `
    <div class="gene-head">
      <span class="sym">${esc(tag)}</span>
      <span class="coords">${esc(hit.chrom)}:${hit.start.toLocaleString()}-${hit.end.toLocaleString()}</span>
      <span class="sub">${esc(hit.label)} · track ${esc(hit.track)}${conds ? " · conditions: " + esc(conds) : ""}</span>
    </div>
    <div class="motif-section" id="motif-section"><span class="sub">analyzing TF motifs…</span></div>`;
  renderMotifSection(hit);
}

const BASE_COLORS = { A: "#7cb342", C: "#5c6bc0", G: "#ffca28", T: "#ef5350" };

// ---------------- TF binding network panel (motifs + CNN + eQTL) ----------------

const ORT_CDN = "https://cdn.jsdelivr.net/npm/onnxruntime-web@1.20.1/dist/";
let CNN_READY = null;

function loadCnn() {
  if (!CNN_READY) {
    CNN_READY = (async () => {
      if (!window.ort) {
        await new Promise((res, rej) => {
          const s = document.createElement("script");
          s.src = ORT_CDN + "ort.min.js";
          s.onload = res;
          s.onerror = () => rej(new Error("onnxruntime-web failed to load"));
          document.head.appendChild(s);
        });
      }
      window.ort.env.wasm.numThreads = 1;
      window.ort.env.wasm.wasmPaths = ORT_CDN;
      const [buf, meta] = await Promise.all([
        fetch("tf_cnn.onnx").then((r) => {
          if (!r.ok) throw new Error("model asset fetch failed");
          return r.arrayBuffer();
        }),
        fetch("tf_cnn_meta.json").then((r) => {
          if (!r.ok) throw new Error("model meta fetch failed");
          return r.json();
        }),
      ]);
      const session = await window.ort.InferenceSession.create(buf, { executionProviders: ["wasm"] });
      return { session, tasks: meta.tasks, disclosure: meta.disclosure };
    })().catch((e) => {
      CNN_READY = null;
      throw e;
    });
  }
  return CNN_READY;
}

async function cnnScores(seq) {
  const { session, tasks } = await loadCnn();
  const W = 500;
  const stride = 250;
  const max = new Float32Array(tasks.length);
  let nwin = 0;
  for (let off = 0; off + W <= seq.length; off += stride) {
    const data = new Float32Array(4 * W);
    for (let i = 0; i < W; i++) {
      const b = "ACGT".indexOf(seq[off + i]);
      if (b >= 0) data[b * W + i] = 1;
    }
    const out = await session.run({ sequence: new window.ort.Tensor("float32", data, [1, 4, W]) });
    const scores = out.tf_scores.data;
    for (let t = 0; t < tasks.length; t++) {
      if (scores[t] > max[t]) max[t] = scores[t];
    }
    nwin++;
  }
  if (nwin === 0 && seq.length > 0) {
    // region shorter than one window: pad
    const data = new Float32Array(4 * W);
    for (let i = 0; i < Math.min(seq.length, W); i++) {
      const b = "ACGT".indexOf(seq[i]);
      if (b >= 0) data[b * W + i] = 1;
    }
    const out = await session.run({ sequence: new window.ort.Tensor("float32", data, [1, 4, W]) });
    const scores = out.tf_scores.data;
    for (let t = 0; t < tasks.length; t++) max[t] = scores[t];
  }
  return tasks.map((tf, i) => ({ tf, p: max[i] })).sort((a, b) => b.p - a.p);
}

async function fetchEqtl(hit) {
  if (document.querySelector("#browser-organism").value !== "human") return null;
  const ct = document.querySelector("#browser-celltype").value;
  try {
    return await jget(
      `/api/browser/eqtl?chrom=${encodeURIComponent(hit.chrom)}&start=${hit.start}&end=${hit.end}` +
        `&cell_type=${encodeURIComponent(ct)}`
    );
  } catch (e) {
    return null;
  }
}

function networkSvg(tag, nodes) {
  const rowH = 30;
  const H = Math.max(140, nodes.length * rowH + 24);
  const W = 620;
  const cy = H / 2;
  let svg = `<svg class="tf-network" width="100%" viewBox="0 0 ${W} ${H}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="predicted TF binding network">`;
  svg += `<line x1="6" y1="${cy}" x2="150" y2="${cy}" stroke="currentColor" opacity="0.4"/>`;
  svg += `<rect x="150" y="${cy - 16}" rx="7" width="64" height="32" fill="var(--accent)" opacity="0.9"/>`;
  svg += `<text x="182" y="${cy + 5}" text-anchor="middle" font-size="13" font-weight="700" fill="white">${esc(tag)}</text>`;
  nodes.forEach((n, i) => {
    const y = 18 + i * rowH + rowH / 2;
    const dual = n.p != null && n.z != null;
    const strength = (n.p || 0) * 3 + (dual ? 1.6 : 0);
    svg += `<line x1="214" y1="${cy}" x2="330" y2="${y}" stroke="currentColor" stroke-width="${Math.max(0.8, Math.min(4, strength))}" opacity="${dual ? 0.85 : 0.35}" ${dual ? "" : 'stroke-dasharray="4 3"'}/>`;
    svg += `<text x="338" y="${y + 4}" font-size="12" font-weight="600" fill="currentColor">${esc(n.tf)}</text>`;
    const bw = 60;
    const bx = 338 + 150;
    if (n.p != null) {
      svg += `<rect x="${bx}" y="${y - 7}" width="${bw}" height="8" rx="3" fill="var(--border)"/>`;
      svg += `<rect x="${bx}" y="${y - 7}" width="${Math.max(2, n.p * bw)}" height="8" rx="3" fill="var(--accent)"/>`;
      svg += `<text x="${bx + bw + 6}" y="${y + 4}" font-size="10" fill="currentColor" opacity="0.7">${n.p.toFixed(2)}</text>`;
    } else {
      svg += `<text x="${bx + 6}" y="${y + 4}" font-size="10" fill="currentColor" opacity="0.7">motif only · z ${n.z.toFixed(1)}</text>`;
    }
  });
  return svg + "</svg>";
}

function motifLogoSvg(freqs, width) {
  const h = 26;
  const colW = 8;
  const w = Math.min(freqs.length, 14) * colW;
  let svg = `<svg class="motif-logo" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" xmlns="http://www.w3.org/2000/svg">`;
  freqs.slice(0, 14).forEach((col, i) => {
    const order = [3, 2, 1, 0]; // T, G, C, A top to bottom (ICR-style stacking)
    let y = h;
    order.forEach((b) => {
      const fh = col[b] * h;
      if (fh > 0.4) {
        svg += `<rect x="${i * colW + 0.5}" y="${(y - fh).toFixed(1)}" width="${colW - 1}" height="${fh.toFixed(1)}" fill="${BASE_COLORS["ACGT"[b]]}" opacity="0.85"/>`;
      }
      y -= fh;
    });
  });
  return svg + "</svg>";
}

async function renderMotifSection(hit) {
  const box = document.getElementById("motif-section");
  if (!box) return;
  const organism = document.querySelector("#browser-organism").value;
  const tag = hit.kind === "promoter" ? "promoter" : hit.tag;

  const motifs = await jget(
    `/api/browser/motifs?organism=${encodeURIComponent(organism)}` +
      `&chrom=${encodeURIComponent(hit.chrom)}&start=${hit.start}&end=${hit.end}`
  ).catch(() => null);
  const [cnn, eqtl] = await Promise.all([
    motifs && motifs.sequence
      ? cnnScores(motifs.sequence).catch(() => null)
      : Promise.resolve(null),
    fetchEqtl(hit),
  ]);

  if (!motifs) {
    box.innerHTML = `<span class="sub">TF analysis unavailable (motif scan failed for this region)</span>`;
    return;
  }

  const motifRows = (motifs.hits || []).slice(0, 8);
  const cnnTop = cnn ? cnn.slice(0, 10) : null;

  // union node list for the network diagram, ranked by combined evidence
  const byTf = new Map();
  const addNode = (tf, patch) => {
    const n = byTf.get(tf) || { tf, p: null, z: null };
    Object.assign(n, patch);
    byTf.set(tf, n);
  };
  if (cnnTop) cnnTop.forEach((c) => addNode(c.tf, { p: c.p }));
  motifRows.forEach((h) => addNode(h.tf, { z: h.z }));
  let nodes = Array.from(byTf.values()).sort((a, b) => {
    const sa = (a.p || 0) + (a.z ? Math.min(a.z, 10) / 20 : 0);
    const sb = (b.p || 0) + (b.z ? Math.min(b.z, 10) / 20 : 0);
    return sb - sa;
  });
  nodes = nodes.slice(0, 10);

  const eqtlIn = eqtl && eqtl.pairs ? eqtl.pairs.filter((p) => p.pos >= hit.start && p.pos <= hit.end) : [];

  box.innerHTML = `
    <div class="motif-title">Predicted TF binding network</div>
    ${cnnTop ? networkSvg(tag, nodes) : `<span class="sub">neural network unavailable in this session; showing motif hits only</span>`}
    <div class="motif-title sub-title">Neural network predictions (ENCODE-trained CNN, runs in your browser)</div>
    ${cnnTop ? cnnTop.slice(0, 8).map((c) => `
      <div class="motif-row"><span class="motif-tf">${esc(c.tf)}</span>
        <span class="motif-z">p ${c.p.toFixed(2)}</span></div>`).join("") : `<span class="sub">n/a</span>`}
    <div class="motif-title sub-title">JASPAR motif hits (z vs length- and GC-matched random background)</div>
    ${motifRows.map((h) => `
      <div class="motif-row">
        <span class="motif-tf">${esc(h.tf)}</span>
        <span class="motif-z">z ${h.z.toFixed(1)}</span>
        <span class="motif-pos">${h.strand}${h.pos}</span>
        ${motifLogoSvg(h.freqs, h.width)}
      </div>`).join("")}
    ${organism === "human" ? `
    <div class="motif-title sub-title">eQTL variants overlapping this element (GTEx ${esc(eqtl ? eqtl.tissue : "")})</div>
    ${eqtlIn.length ? eqtlIn.slice(0, 8).map((p) => `
      <div class="motif-row"><span class="motif-tf">${esc(p.snp_id || p.variant_id)}</span>
        <span class="motif-z">p ${Number(p.p).toExponential(1)}</span>
        <span class="motif-pos">→ ${esc(p.gene || p.gencode_id)}</span></div>`).join("")
      : `<span class="sub">none in this element${eqtl ? ` (${eqtl.n_pairs} pairs in the queried window)` : " (GTEx unavailable)"}</span>`}` : ""}
    <span class="sub">CNN: 90-task sequence model trained on ENCODE ChIP-seq peaks (hg38); predicts binding propensity, not cell-type-specific occupancy; rat regions are scored by the same model as a motif-level approximation. Motifs: JASPAR 2024 CORE, 879 PWMs, both strands. eQTL: GTEx v8, queried live. Combined evidence = CNN probability + motif z; dashed edges have one evidence stream only. Sequence length ${motifs.length}bp.</span>`;
}

// ---------------------------------------------------------------- gene
let geneTimer = null;
$("#gene-name").addEventListener("input", () => {
  clearTimeout(geneTimer);
  const q = $("#gene-name").value.trim();
  if (q.length < 2) return;
  geneTimer = setTimeout(async () => {
    try {
      const d = await jget(`/api/gene?gene=${encodeURIComponent(q)}&organism=${$("#gene-organism").value}`);
      if (d.matches) {
        $("#gene-suggestions").innerHTML = d.matches.map((m) => `<option value="${esc(m)}">`).join("");
      }
    } catch (e) { /* suggestion fetch is best effort */ }
  }, 250);
});

$("#gene-go").addEventListener("click", searchGene);
$("#gene-name").addEventListener("keydown", (e) => e.key === "Enter" && searchGene());

async function searchGene() {
  const gene = $("#gene-name").value.trim();
  const organism = $("#gene-organism").value;
  if (!gene) return;
  $("#gene-result").innerHTML = '<p class="hint">loading…</p>';
  $("#gene-chart").innerHTML = "";
  $("#gene-tables").innerHTML = "";
  let d;
  try {
    d = await jget(`/api/gene?gene=${encodeURIComponent(gene)}&organism=${organism}`);
    setOnline(true);
  } catch (e) {
    setOnline(false, e.message);
    $("#gene-result").innerHTML = '<p class="hint">API unreachable.</p>';
    return;
  }
  if (d.matches) {
    $("#gene-result").innerHTML =
      `<p class="hint">No exact match. Did you mean: ${d.matches.map((m) => `<a href="#" onclick="document.querySelector('#gene-name').value='${esc(m)}';searchGene();return false;">${esc(m)}</a>`).join(", ")}?</p>`;
    return;
  }
  renderGene(d, organism);
}

function renderGene(d, organism) {
  const g = d.gene;
  const db = organism === "rat" ? "rn6" : "hg38";
  const ucsc = `https://genome.ucsc.edu/cgi-bin/hgTracks?db=${db}&position=${g.chrom}%3A${g.start}-${g.end}`;
  let orth = "";
  if (d.ortholog) {
    orth = `ortholog <a href="#" onclick="document.querySelector('#gene-organism').value='human';document.querySelector('#gene-name').value='${esc(d.ortholog.human_symbol)}';searchGene();return false;">${esc(d.ortholog.human_symbol)}</a>`;
  }
  $("#gene-result").innerHTML = `
    <div class="gene-head">
      <span class="sym">${esc(g.name)}</span>
      <span class="coords">${esc(g.gene_id)} · ${esc(g.chrom)}:${g.start.toLocaleString()}-${g.end.toLocaleString()} (${esc(g.strand)})</span>
      ${d.conserved_overlaps ? `<span class="badge-cons">${d.conserved_overlaps} conserved regions at ${esc(d.ortholog ? d.ortholog.human_symbol : "")}</span>` : ""}
      ${orth ? `<span class="sub">${orth}</span>` : ""}
      <a href="${ucsc}" target="_blank" rel="noopener">UCSC</a>
    </div>`;

  // signal bar chart: one group per track, two bars (promoter, body)
  const tracks = d.signal_tracks || [];
  const shortLabel = (t) => t.replace(/^rat_sc__|^rat_ol__|^human_/, "").replace(/__signal$/, "");
  const byType = { promoter: {}, body: {} };
  (d.regions || []).forEach((r) => {
    (r.means || []).forEach((v, i) => {
      byType[r.type] = byType[r.type] || {};
      byType[r.type][tracks[i]] = v;
    });
  });
  if (tracks.length) {
    const plotDiv = $("#gene-chart");
    const data = ["promoter", "body"].map((type) => ({
      name: type === "promoter" ? "promoter (TSS ±2kb)" : "gene body",
      type: "bar",
      x: tracks.map(shortLabel),
      y: tracks.map((t) => (byType[type] && byType[type][t]) || 0),
    }));
    Plotly.newPlot(plotDiv, data, {
      barmode: "group",
      margin: { t: 10, b: 90, l: 50, r: 20 },
      xaxis: { tickangle: -35 },
      yaxis: { title: "mean signal (track units)" },
      plot_bgcolor: "rgba(0,0,0,0)",
      paper_bgcolor: "rgba(0,0,0,0)",
      font: { color: "#a8a29e", size: 11 },
    }, { responsive: true, displayModeBar: false });
  }

  // peaks + contrast tables
  let html = "";
  if ((d.peaks || []).length) {
    html += `<p class="sub">Peaks within the gene span ±5 kb:</p>
      <table class="data"><thead><tr><th>mark</th><th>condition</th><th>overlapping peaks</th></tr></thead><tbody>`;
    d.peaks.forEach((p) => {
      html += `<tr><td>${esc(p.mark)}</td><td>${esc(p.condition)}</td><td>${p.n_overlapping}</td></tr>`;
    });
    html += "</tbody></table>";
  }
  if ((d.contrast_calls || []).length) {
    html += `<p class="sub">Differential calls:</p>
      <table class="data"><thead><tr><th>contrast</th><th>region</th><th>log2 FC</th><th>q</th><th>call</th></tr></thead><tbody>`;
    d.contrast_calls.forEach((c) => {
      html += `<tr><td>${esc(c.contrast)}</td><td>${esc(c.type)}</td><td>${fmt(c.lfc, 1)}</td><td>${c.q.toExponential(1)}</td><td class="${esc(c.call)}">${esc(c.call)}</td></tr>`;
    });
    html += "</tbody></table>";
  }
  if (!html) html = '<p class="sub">No overlapping peaks or differential calls for this gene.</p>';
  $("#gene-tables").innerHTML = html;
}

// ---------------------------------------------------------------- differential
let diffOffset = 0;
async function initDiff() {
  try {
    const d = await jget("/api/contrast/names");
    $("#diff-contrast").innerHTML = d.contrasts.map((c) => `<option value="${esc(c)}">${esc(c)}</option>`).join("");
    setOnline(true);
    loadDiff(true);
  } catch (e) {
    setOnline(false, e.message);
  }
}
$("#diff-go").addEventListener("click", () => loadDiff(true));
$("#diff-more").addEventListener("click", () => loadDiff(false));
$("#diff-csv").addEventListener("click", exportDiff);

function diffParams() {
  const p = new URLSearchParams();
  p.set("contrast", $("#diff-contrast").value);
  if ($("#diff-call").value) p.set("call", $("#diff-call").value);
  if ($("#diff-search").value.trim()) p.set("search", $("#diff-search").value.trim());
  // the ortholog filter applies to rat gene-level contrasts; human
  // peak-level rows carry no gene symbol
  if ($("#diff-orth").checked && $("#diff-contrast").value.startsWith("rat_")) {
    p.set("orthologs_only", "true");
  }
  return p;
}

async function loadDiff(reset) {
  if (reset) diffOffset = 0;
  const p = diffParams();
  p.set("limit", "100");
  p.set("offset", String(diffOffset));
  let d;
  try {
    d = await jget(`/api/contrast?${p.toString()}`);
    setOnline(true);
  } catch (e) {
    setOnline(false, e.message);
    return;
  }
  $("#diff-stats").innerHTML = [
    `<span class="chip"><b>${d.total.toLocaleString()}</b> regions tested</span>`,
    `<span class="chip"><b>${(d.counts.gained || 0).toLocaleString()}</b> gained</span>`,
    `<span class="chip"><b>${(d.counts.lost || 0).toLocaleString()}</b> lost</span>`,
    `<span class="chip"><b>${(d.counts.ns || 0).toLocaleString()}</b> not significant</span>`,
  ].join("");

  // chart colors are DATA semantics (gained/lost/ns), deliberately independent of the UI theme
  const colors = { gained: "#0f766e", lost: "#b91c1c", ns: "#a8a29e" };
  Plotly.newPlot($("#volcano"), [
    {
      type: "scattergl", mode: "markers",
      x: d.volcano_points.map((pt) => pt[0]),
      y: d.volcano_points.map((pt) => pt[1]),
      marker: { size: 3.5, color: d.volcano_points.map((pt) => colors[pt[2]] || "#a8a29e"), opacity: 0.6 },
    },
  ], {
    margin: { t: 10, b: 45, l: 55, r: 20 },
    xaxis: { title: "log2 fold change" },
    yaxis: { title: "-log10 q" },
    plot_bgcolor: "rgba(0,0,0,0)",
    paper_bgcolor: "rgba(0,0,0,0)",
    font: { color: "#a8a29e", size: 11 },
  }, { responsive: true, displayModeBar: false });

  const body = $("#diff-table tbody");
  if (reset) body.innerHTML = "";
  d.rows.forEach((r) => {
    body.insertAdjacentHTML("beforeend",
      `<tr><td>${esc(r.gene || r.region_id)}</td><td>${esc(r.type)}</td><td>${fmt(r.lfc, 1)}</td>` +
      `<td>${r.q ? r.q.toExponential(1) : "-"}</td><td class="${esc(r.call)}">${esc(r.call)}</td>` +
      `<td>${fmt(r.mean_ref, 2)}</td><td>${fmt(r.mean_tgt, 2)}</td><td>${r.has_ortholog ? "✓" : ""}</td></tr>`);
  });
  diffOffset += d.rows.length;
  $("#diff-more").style.display = d.rows.length < 100 ? "none" : "inline-block";
  window._lastDiff = d;
}

function exportDiff() {
  const d = window._lastDiff;
  if (!d) return;
  const lines = ["gene,region,lfc,q,call,mean_ref,mean_tgt,ortholog"];
  d.rows.forEach((r) => lines.push([r.gene || r.region_id, r.type, r.lfc, r.q, r.call, r.mean_ref, r.mean_tgt, r.has_ortholog ? "yes" : ""].join(",")));
  const blob = new Blob([lines.join("\n")], { type: "text/csv" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = "contrast_export.csv";
  a.click();
}

// ---------------------------------------------------------------- conservation
async function initCons() {
  let stats;
  try {
    stats = await jget("/api/conservation");
    setOnline(true);
  } catch (e) {
    setOnline(false, e.message);
    return;
  }
  const body = $("#cons-table tbody");
  const pairOptions = [];
  const markOptions = {};
  Object.entries(stats.pairs || {}).forEach(([pair, marks]) => {
    Object.entries(marks).forEach(([mark, s]) => {
      if (!markOptions[pair]) markOptions[pair] = [];
      markOptions[pair].push(mark);
      if (s.status !== "ok") {
        body.insertAdjacentHTML("beforeend",
          `<tr><td>${esc(pair)}</td><td>${esc(mark)}</td><td colspan="7" class="ns">PENDING (${esc(s.status)})</td></tr>`);
        return;
      }
      body.insertAdjacentHTML("beforeend",
        `<tr><td>${esc(pair)}</td><td>${esc(mark)}</td><td>${s.rat_peaks.toLocaleString()}</td>` +
        `<td>${s.lifted_peaks.toLocaleString()} (${s.lift_rate}%)</td>` +
        `<td>${s.conserved.toLocaleString()}</td><td><b>${(s.conserved_frac_of_lifted * 100).toFixed(1)}%</b></td>` +
        `<td>${s.reverse_lift_rate}%</td><td>${(s.human_coverage * 100).toFixed(1)}%</td>` +
        `<td>${s.binom_p.toExponential(1)}</td></tr>`);
    });
    pairOptions.push(pair);
  });
  $("#cons-pair").innerHTML = pairOptions.map((p) => `<option>${esc(p)}</option>`).join("");
  const fillMarks = () => {
    const pair = $("#cons-pair").value;
    $("#cons-mark").innerHTML = (markOptions[pair] || []).map((m) => `<option>${esc(m)}</option>`).join("");
    updateConsBedLink();
  };
  fillMarks();
  $("#cons-pair").addEventListener("change", fillMarks);
  $("#cons-go").addEventListener("click", loadConsRegions);
  updateConsBedLink();
}

function updateConsBedLink() {
  $("#cons-bed").href = `${API}/api/conservation/bed?pair=${encodeURIComponent($("#cons-pair").value)}&mark=${encodeURIComponent($("#cons-mark").value)}`;
}

async function loadConsRegions() {
  const p = new URLSearchParams();
  p.set("pair", $("#cons-pair").value);
  p.set("mark", $("#cons-mark").value);
  p.set("chrom", $("#cons-chrom").value.trim());
  p.set("start", $("#cons-start").value || "0");
  p.set("end", $("#cons-end").value || String(250000000));
  p.set("limit", "300");
  let d;
  try {
    d = await jget(`/api/conservation/regions?${p.toString()}`);
    setOnline(true);
  } catch (e) {
    setOnline(false, e.message);
    return;
  }
  const body = $("#cons-regions tbody");
  body.innerHTML = "";
  (d.regions || []).forEach((r) => {
    const names = String(r.name).split("|");
    body.insertAdjacentHTML("beforeend",
      `<tr><td>${esc(r.chrom)}</td><td>${r.start.toLocaleString()}</td><td>${r.end.toLocaleString()}</td>` +
      `<td>${esc(names[0])}</td><td>${esc(names[names.length - 1])}</td><td>${r.score}</td></tr>`);
  });
}

// ---------------------------------------------------------------- peaks
async function initPeaks() {
  let d;
  try {
    d = await jget("/api/tracks");
    setOnline(true);
  } catch (e) {
    setOnline(false, e.message);
    return;
  }
  const peaks = (d.tracks || []).filter((t) => t.kind === "peaks");
  $("#peaks-track").innerHTML = peaks
    .map((t) => `<option value="${esc(t.id)}">${esc(t.id)}</option>`)
    .join("");
  updatePeaksBedLink();
  $("#peaks-go").addEventListener("click", loadPeaks);
  $("#peaks-track").addEventListener("change", updatePeaksBedLink);
}

function updatePeaksBedLink() {
  $("#peaks-bed").href = `${API}/api/peaks/bed?track=${encodeURIComponent($("#peaks-track").value)}`;
}

async function loadPeaks() {
  const p = new URLSearchParams();
  p.set("track", $("#peaks-track").value);
  p.set("chrom", $("#peaks-chrom").value.trim());
  p.set("start", $("#peaks-start").value || "0");
  p.set("end", $("#peaks-end").value || String(250000000));
  p.set("limit", "300");
  let d;
  try {
    d = await jget(`/api/peaks?${p.toString()}`);
    setOnline(true);
  } catch (e) {
    setOnline(false, e.message);
    return;
  }
  $("#peaks-meta").innerHTML = `<span class="chip"><b>${d.total.toLocaleString()}</b> peaks in track</span>`;
  const body = $("#peaks-table tbody");
  body.innerHTML = "";
  (d.peaks || []).forEach((r) => {
    body.insertAdjacentHTML("beforeend",
      `<tr><td>${esc(r.chrom)}</td><td>${r.start.toLocaleString()}</td><td>${r.end.toLocaleString()}</td><td>${esc(r.name)}</td><td>${fmt(r.score, 0)}</td></tr>`);
  });
}

// ---------------------------------------------------------------- qc
async function initQC() {
  let d;
  try {
    d = await jget("/api/qc");
    setOnline(true);
  } catch (e) {
    setOnline(false, e.message);
    return;
  }
  const body = $("#qc-tracks tbody");
  (d.tracks || []).forEach((t) => {
    body.insertAdjacentHTML("beforeend",
      `<tr><td>${esc(t.id)}</td><td>${esc(t.dataset)}</td><td>${esc(t.mark || "-")}</td>` +
      `<td>${esc(t.condition || "-")}</td><td>${(t.n_records || 0).toLocaleString()}</td><td>${esc(t.series || "-")}</td></tr>`);
  });
  $("#qc-notes").innerHTML = (d.notes || []).map((n) => `<li>${esc(n)}</li>`).join("");
}

// ---------------------------------------------------------------- boot
(async () => {
  try {
    await jget("/healthz");
    setOnline(true);
  } catch (e) {
    setOnline(false, e.message);
  }
  // initialize whichever tab is visible on load (the default tab gets no click)
  const first = tabs.find((t) => !$(`#tab-${t}`).hidden);
  if (first && !loaded[first]) {
    loaded[first] = true;
    initTab(first);
  }
})();
