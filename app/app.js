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
  $("#browser-gene").addEventListener("keydown", (e) => e.key === "Enter" && loadBrowser());
  $("#browser-canvas").addEventListener("click", browserClick);
  $("#browser-legend").addEventListener("click", (e) => {
    const chip = e.target.closest(".chip");
    if (!chip || !BROWSER.bands) return;
    const band = BROWSER.bands.find(
      (b) => (b.kind === "promoter" ? "promoter" : b.tag) === chip.dataset.band
    );
    if (band) zoomToBand(band);
  });
}

async function fetchSignalsForWindow(start, end) {
  const d = BROWSER.data;
  const tracks = d.tracks || [];
  return (await Promise.all(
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
  )).filter(Boolean);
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
  BROWSER.signals = await fetchSignalsForWindow(d.window.start, d.window.end);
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
    return;
  }
  $("#browser-celltype").innerHTML = cellTypes.map((c) => `<option value="${esc(c)}">${esc(c)}</option>`).join("");
}

async function loadBrowser() {
  const organism = $("#browser-organism").value;
  const gene = $("#browser-gene").value.trim();
  const cellType = $("#browser-celltype").value;
  $("#browser-error").textContent = "";
  $("#browser-detail").innerHTML = "";
  if (!gene) return;
  let d;
  try {
    d = await jget(
      `/api/browser/gene?gene=${encodeURIComponent(gene)}&organism=${organism}` +
        `&cell_type=${encodeURIComponent(cellType)}`
    );
    setOnline(true);
  } catch (e) {
    $("#browser-error").textContent = "Gene not found in " + organism + ": " + gene;
    return;
  }
  const tracks = d.tracks || [];
  const signals = (await Promise.all(
    tracks.map(async (t) => {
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
  )).filter(Boolean);
  BROWSER.data = d;
  BROWSER.zoom = null;
  BROWSER.signals = signals;
  renderBrowser();
}

function renderBrowser() {
  const d = BROWSER.data;
  const view = BROWSER.zoom || d.window;
  const ws = view.start;
  const we = view.end;
  const canvas = $("#browser-canvas");
  const cssWidth = Math.max(canvas.parentElement.clientWidth - 2, 320);
  const dpr = window.devicePixelRatio || 1;
  const rowH = 96;
  const geneH = 52;
  const topPad = 6;
  // label lane: every promoter/enhancer tag gets a uniform evenly-spaced slot
  const visibleCount =
    (d.promoters || []).filter((p) => p.end > ws && p.start < we).length +
    (d.enhancers || []).filter((e) => e.end > ws && e.start < we).length;
  const perRow = Math.max(6, Math.floor(cssWidth / 72));
  const labelRows = Math.max(1, Math.ceil((visibleCount || 1) / perRow));
  const laneH = labelRows * 12 + 6;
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
      const band = { ...p, kind: "promoter", color: accent, support: [p.track] };
      promoterByKey.set(k, band);
      bands.push(band);
    } else {
      promoterByKey.get(k).support.push(p.track);
    }
  });
  (d.enhancers || []).forEach((e) => bands.push({ ...e, kind: "enhancer", tag: e.tag || "E", color: muted }));
  bands.forEach((b) => {
    const bx0 = Math.max(x(b.start), 0);
    const bx1 = Math.min(x(b.end), W);
    if (bx1 <= bx0) return;
    ctx.fillStyle = b.kind === "promoter" ? "rgba(220,38,38,0.10)" : "rgba(120,120,130,0.12)";
    ctx.fillRect(bx0, laneBottom, bx1 - bx0, height - laneBottom - 6);
    ctx.strokeStyle = b.color;
    ctx.globalAlpha = 0.55;
    ctx.strokeRect(bx0 + 0.5, laneBottom + 0.5, bx1 - bx0 - 1, height - laneBottom - 7);
    ctx.globalAlpha = 1;
  });

  // gene model
  const geneY = laneBottom + geneH / 2;
  const g = d.gene;

  // gene direction arrow above the gene track
  const arrowY = geneY - 16;
  const gx0 = Math.max(x(g.start), 2);
  const gx1 = Math.min(x(g.end), W - 2);
  if (gx1 - gx0 > 24) {
    ctx.strokeStyle = muted;
    ctx.fillStyle = muted;
    ctx.lineWidth = 1.2;
    ctx.beginPath();
    ctx.moveTo(gx0, arrowY);
    ctx.lineTo(gx1, arrowY);
    ctx.stroke();
    const head = 7;
    const tip = g.strand === "-" ? gx0 : gx1;
    const dir = g.strand === "-" ? -1 : 1;
    ctx.beginPath();
    ctx.moveTo(tip, arrowY);
    ctx.lineTo(tip - dir * head, arrowY - 4);
    ctx.lineTo(tip - dir * head, arrowY + 4);
    ctx.closePath();
    ctx.fill();
    ctx.font = "10px system-ui, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(g.strand === "-" ? "3\u2032 \u2190 5\u2032" : "5\u2032 \u2192 3\u2032", (gx0 + gx1) / 2, arrowY - 6);
    ctx.textAlign = "left";
  }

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

  // label track: tags at uniform even spacing in a dedicated lane above the
  // gene model, each connected to its region by a leader line (no tag dropped)
  ctx.font = "600 10px system-ui, sans-serif";
  bands
    .filter((b) => b.end > ws && b.start < we)
    .forEach((b, i) => {
      const row = Math.floor(i / perRow);
      const col = i % perRow;
      const slotW = W / perRow;
      const cx = (col + 0.5) * slotW;
      const ty = topPad + row * 12 + 9;
      const tag = b.kind === "promoter" ? "promoter" : b.tag;
      ctx.fillStyle = b.color;
      ctx.textAlign = "center";
      ctx.fillText(tag, cx, ty);
      ctx.textAlign = "left";
      const bandCx = (Math.max(x(b.start), 0) + Math.min(x(b.end), W)) / 2;
      ctx.strokeStyle = b.color;
      ctx.globalAlpha = 0.5;
      ctx.lineWidth = 0.8;
      ctx.beginPath();
      ctx.moveTo(cx, ty + 2);
      ctx.lineTo(cx, laneBottom - 1);
      ctx.lineTo(bandCx, laneBottom - 1);
      ctx.stroke();
      ctx.globalAlpha = 1;
    });

  // legend: aggregation disclosure and data-limitation notes first, then chips
  const agg = d.aggregation || {};
  const aggNote = agg.aggregated
    ? `<span class="agg-note">H3K27ac peak sets aggregated: ${esc((agg.conditions || []).join(", "))}</span>`
    : "";
  const limNote = (d.limitations || []).length
    ? `<span class="agg-note limit">${esc(d.limitations.join(" · "))}</span>`
    : "";
  const zoomNote = BROWSER.zoom
    ? `<span class="agg-note">zoomed to ${BROWSER.zoom.band} (${((we - ws) / 1000).toFixed(1)}kb); press Reset view to zoom out</span>`
    : "";
  $("#browser-legend").innerHTML =
    zoomNote +
    aggNote +
    limNote +
    bands
      .map((b) => {
        const label = b.kind === "promoter" ? b.label : `${b.tag}: ${b.label}`;
        return `<span class="chip" data-band="${b.kind === "promoter" ? "promoter" : b.tag}">${esc(label)}</span>`;
      })
      .join("");
  BROWSER.bands = bands;
  $("#browser-reset").hidden = !BROWSER.zoom;
}

function browserClick(ev) {
  const d = BROWSER.data;
  if (!d || !BROWSER.bands) return;
  const view = BROWSER.zoom || d.window;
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
    <p class="sub">Motif enrichment, eQTL-linked enhancer evidence, and transcription-factor network
    analysis for this element arrive in the next build phase.</p>`;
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
