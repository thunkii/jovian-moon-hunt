  // Shared 2D polar orbital atlas engine (matches viz/orbital_atlas.js design).
  const MOONS = [...(RAW.extra || []), ...(RAW.known || [])];
  const DEG = Math.PI / 180;
  const FAMILY_COLORS = CONFIG.familyColors;
  const REGULAR_GROUPS = new Set(CONFIG.regularGroups || ["Major", "Inner"]);
  const LAYERS = [
    { key: "extra", label: "Other public", kind: "extra" },
    ...Object.keys(FAMILY_COLORS).map(key => ({ key, label: key, kind: "known" }))
  ];

  function layerKeyFor(m) {
    return m.x ? "extra" : m.g;
  }
  for (const m of MOONS) {
    m.layer = layerKeyFor(m);
  }

  // Theme initialization
  if (!document.documentElement.classList.contains("light") && !document.documentElement.classList.contains("dark")) {
    if (window.matchMedia && window.matchMedia("(prefers-color-scheme: light)").matches) {
      document.documentElement.classList.add("light");
    } else {
      document.documentElement.classList.add("dark");
    }
  }
  function isLightTheme() {
    return document.documentElement.classList.contains("light");
  }
  function getPalette() {
    const light = isLightTheme();
    const families = {};
    for (const [k, pair] of Object.entries(FAMILY_COLORS)) {
      families[k] = light ? pair[0] : pair[1];
    }
    return {
      light,
      canvasBg: light ? "#f8fafc" : "#070b14",
      muted: light ? "#64748b" : "#94a3b8",
      families
    };
  }
  let pal = getPalette();

  function moonColor(m) {
    return pal.families[m.g] || pal.muted;
  }
  function orbitLabel(m) {
    return m.x ? "Other public" : "Known moon";
  }
  function subgroupLabel(m) {
    return m.sg || "";
  }
  function diameterLabel(m) {
    if (m.diameter == null) return "Diameter unavailable";
    if (m.radius != null && m.diameter < 20) {
      const approx = m.measured ? "" : "≈ ";
      return `Radius ${approx}${m.radius.toFixed(2)} km · Diameter ${approx}${m.diameter.toFixed(2)} km`;
    }
    return `Diameter ${m.measured ? "" : "≈ "}${m.diameter} km`;
  }
  function symbolClass(extra) {
    return "moonSymbol" + (extra ? " extra" : "");
  }
  function symbol(color, extra) {
    return `<span class="${symbolClass(extra)}" style="--family:${color}"></span>`;
  }
  const escapeText = (s) =>
    String(s).replaceAll("&", "&amp;").replaceAll("<", "&lt;").replaceAll(">", "&gt;").replaceAll('"', "&quot;");

  const state = {
    selected: null,
    catFilter: "all",
    search: "",
    layers: Object.fromEntries(LAYERS.map(l => [l.key, true]))
  };

  // === POLAR PLOT ===
  const $ = (id) => document.getElementById(id);
  const plot = $("polarPlot"), mode = $("atlasMode"), group = $("atlasGroup"), tip = $("atlasTip");
  const W = 1080, limit = CONFIG.limit, rad = DEG, halfHill = CONFIG.halfHill, tickStep = CONFIG.tickStep || 5;
  const num = (n, d = 2) => n.toFixed(d);
  let H, cy, R, unit, fs, small, origin, points = [], zoom = 1, dx = 0, dy = 0;
  let ink, accent, grid, spoke, halo, frame = 0;

  function geometry() {
    small = plot.clientWidth > 0 && plot.clientWidth < 630;
    const previousR = R, previousOffset = cy - H / 2;
    H = small ? 708 : 628;
    cy = small ? 558 : 525;
    R = small ? 460 : 484;
    fs = small ? 28 : 16;
    if (previousR && previousR !== R && zoom > 1) {
      dx *= R / previousR;
      dy = (dy + previousOffset) * R / previousR + H / 2 - cy;
    }
    unit = R / limit * zoom;
    origin = [W / 2 + dx, cy + dy];
    plot.setAttribute("viewBox", `0 0 ${W} ${H}`);
    ink = pal.light ? "#475569" : "#b3c4d8";
    accent = pal.light ? "#a34932" : "#f9b695";
    grid = pal.light ? "#b7c6d5" : "#3c506a";
    spoke = pal.light ? "#d5a398" : "#704b47";
    halo = `paint-order="stroke" stroke="${pal.canvasBg}" stroke-width="5" stroke-linejoin="round"`;
  }

  function values(m) {
    const modeKey = mode.value;
    const i = modeKey === "porb" ? m.porb : modeKey === "ecl" ? m.ecl : m.i;
    return { a: m.a, e: m.e, P: m.P, i, q: m.a * (1 - m.e), Q: m.a * (1 + m.e) };
  }

  function pos(d, i) {
    return [origin[0] + d * unit * Math.cos(i * rad), origin[1] - d * unit * Math.sin(i * rad)];
  }
  const line = ([x, y], [u, v], s, w = 1, opt = "") =>
    `<path d="M${x} ${y}L${u} ${v}" stroke="${s}" stroke-width="${w}" ${opt}/>`;
  const circle = ([x, y], r, s, w, opt = "") =>
    `<circle cx="${x}" cy="${y}" r="${r}" fill="none" stroke="${s}" stroke-width="${w}" ${opt}/>`;
  const text = ([x, y], str, size = fs, c = ink, anchor = "middle", weight = 450, opt = "") =>
    `<text x="${x}" y="${y}" fill="${c}" font-size="${size}" font-weight="${weight}" text-anchor="${anchor}" ${opt}>${escapeText(str)}</text>`;
  const step = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];

  function visibleArcs(r) {
    const [x, y] = origin, cuts = [0, 180];
    for (const edge of [-6, W + 6]) {
      const u = (edge - x) / r;
      if (Math.abs(u) < 1) cuts.push(Math.acos(u) / rad);
    }
    for (const edge of [-6, H + 6]) {
      const u = (y - edge) / r;
      if (u > 0 && u < 1) {
        const i = Math.asin(u) / rad;
        cuts.push(i, 180 - i);
      }
    }
    cuts.sort((a, b) => a - b);
    const parts = [];
    for (let j = 1; j < cuts.length; j++) {
      const lo = cuts[j - 1], hi = cuts[j], mid = (lo + hi) * rad / 2;
      const u = x + r * Math.cos(mid), v = y - r * Math.sin(mid);
      if (hi > lo && u >= -6 && u <= W + 6 && v >= -6 && v <= H + 6) parts.push([lo, hi]);
    }
    return parts;
  }

  function clipLine(a, b) {
    let lo = 0, hi = 1;
    for (let k = 0; k < 2; k++) {
      const delta = b[k] - a[k], max = (k ? H : W) + 6;
      if (!delta) {
        if (a[k] < -6 || a[k] > max) return null;
        continue;
      }
      const l = (-6 - a[k]) / delta, h = (max - a[k]) / delta;
      lo = Math.max(lo, Math.min(l, h));
      hi = Math.min(hi, Math.max(l, h));
      if (hi <= lo) return null;
    }
    return [step(a, b, lo), step(a, b, hi)];
  }

  function spacing(minimum) {
    const mag = 10 ** Math.floor(Math.log10(minimum));
    return mag * [1, 2, 2.5, 5, 10].find((n) => n * mag >= minimum);
  }

  function zoomGrid() {
    const [x, y] = origin, reach = limit * unit;
    const near = Math.hypot(Math.max(-x, x - W, 0), Math.max(-y, y - H, 0));
    const far = Math.hypot(Math.max(Math.abs(x), Math.abs(x - W)), Math.max(Math.abs(y), Math.abs(y - H)));
    const interval = spacing((small ? 126 : 94) / unit);
    const first = Math.max(1, Math.ceil((near - 7) / (interval * unit)));
    const last = Math.min(Math.floor((far + 7) / (interval * unit)), Math.floor((limit - 1e-6) / interval));
    let paths = "", labels = "";
    const size = small ? 29 : 17;
    const boxes = [];
    for (const { xy: [u, v], r, m } of points) {
      const pad = r + 5;
      if (u > -pad && u < W + pad && v > -pad && v < H + pad) {
        boxes.push([u - pad, v - pad, u + pad, v + pad]);
        if (m === state.selected) {
          boxes.push([u - (u < 540 ? 10 : 240), v - 78, u + (u < 540 ? 240 : 10), v + 78]);
        }
      }
    }
    function label([u, v], angle, str, colour, cls) {
      const w = size * str.length * .29 + 6, h = size * .66 + 4;
      const c = Math.abs(Math.cos(angle * rad)), s = Math.abs(Math.sin(angle * rad));
      const l = u - w * c - h * s, r = u + w * c + h * s, t = v - w * s - h * c, b = v + w * s + h * c;
      if (
        l < 8 || r > W - 8 || t < 6 || b > H - 6 ||
        boxes.some((a) => l < a[2] && r > a[0] && t < a[3] && b > a[1])
      ) return false;
      boxes.push([l, t, r, b]);
      labels += text(
        [0, size * .34], str, size, colour, "middle", 500,
        `${halo} class="${cls}" transform="translate(${u} ${v}) rotate(${angle})"`
      );
      return true;
    }
    function ring(d, col, width, style, caption) {
      const radius = d * unit;
      if (radius < near - 7 || radius > far + 7) return;
      for (const [lo, hi] of visibleArcs(radius)) {
        const [u, v] = pos(d, lo), [a, b] = pos(d, hi);
        paths += `<path d="M${u} ${v}A${radius} ${radius} 0 0 0 ${a} ${b}" fill="none" stroke="${col}" stroke-width="${width}" ${style}/>`;
        const length = radius * (hi - lo) * rad;
        if (!caption || length < size * caption.length * .72) continue;
        for (const f of [.18, .82, .33, .67, .5]) {
          const i = lo + f * (hi - lo);
          if (label(pos(d, i), 90 - i, caption, d === halfHill ? accent : ink, "distance-label")) break;
        }
      }
    }
    ring(halfHill, accent, 1.65, 'stroke-dasharray="7 5"', `½ Hill · ${halfHill} Gm`);
    for (let j = first; j <= last; j++) {
      const d = +num(j * interval, 5);
      if (Math.abs(d - halfHill) * unit > 18) ring(d, grid, 1.2, 'stroke-dasharray="3 5"', `${d} Gm`);
    }
    ring(limit, ink, 1.6, "", `${limit} Gm`);
    const radius = Math.min(reach, Math.max(395, Math.hypot(x - W / 2, y - H / 2)));
    const stepDeg = [.05, .1, .2, .25, .5, 1, 2, 2.5, 5, 10, 15, 30].find((i) => i * rad * radius >= (small ? 164 : 122)) || 30;
    let lo = 0, hi = 180;
    if (y < -6) return { paths, labels };
    if (y >= 0 && near > 0) {
      const angles = [];
      for (const u of [0, W]) {
        for (const v of [0, Math.min(y, H)]) angles.push(Math.atan2(y - v, u - x) / rad);
      }
      lo = Math.min(...angles);
      hi = Math.max(...angles);
    }
    for (let k = Math.max(0, Math.floor(lo / stepDeg)); k <= Math.ceil(hi / stepDeg); k++) {
      const i = +num(k * stepDeg, 4);
      if (i > 180) break;
      const ends = clipLine(origin, pos(limit, i));
      if (!ends) continue;
      const [a, b] = ends, axis = i === 0 || i === 180;
      paths += line(a, b, axis ? ink : spoke, axis ? 1.6 : 1.1, axis ? "" : 'stroke-dasharray="7 5 2 5"');
      for (const f of [.84, .16, .7, .3, .5]) {
        const pt = step(a, b, f);
        if (Math.hypot(pt[0] - x, pt[1] - y) < 120) continue;
        if (label(pt, i > 90 ? 180 - i : -i, `${i}°`, axis ? ink : accent, "angle-label")) break;
      }
    }
    return { paths, labels };
  }

  function overviewGrid() {
    let t = "";
    function arc(d, col, w = 1, opt = "") {
      const [x, y] = pos(d, 180), r = d * unit;
      return `<path d="M${x} ${y}a${r} ${r} 0 0 1 ${2 * r} 0" fill="none" stroke="${col}" stroke-width="${w}" ${opt}/>`;
    }
    for (let d = tickStep; d < limit; d += tickStep) t += arc(d, grid, 1, 'stroke-dasharray="4 5"');
    for (let i = 15; i < 180; i += 15) {
      t += line(origin, pos(limit, i), grid, 1, i === 90 ? "" : 'stroke-dasharray="3 5"');
    }
    t += arc(halfHill, accent, 1.65, 'stroke-dasharray="7 5"');
    t += arc(limit, ink, 1.6) + line(pos(limit, 180), pos(limit, 0), ink, 1.6);
    for (let i = 0; i <= 180; i += 5) {
      t += line(pos(limit, i), pos(limit - (i % 15 ? 6 : 12) / unit, i), ink, 1.5);
      if (!(i % (small ? 30 : 15))) {
        const [x, y] = pos(limit + (small ? 39 : 28) / unit, i);
        t += text([x, y + fs * .34], i + "°");
      }
    }
    const nTicks = Math.floor(limit / tickStep);
    for (let j = -nTicks; j <= nTicks; j++) {
      const d = Math.abs(j) * tickStep, p = pos(d, j < 0 ? 180 : 0);
      t += line(p, [p[0], p[1] + 7], ink, 1.4);
      if (small && j % 2) continue;
      t += text([p[0], p[1] + (small ? 39 : 27)], d);
    }
    t += text([W / 2, cy - halfHill * unit - (small ? 18 : 13)], "½ Hill radius", fs, accent, "middle", 520, halo);
    t += text([W / 2, H - (small ? 38 : 28)], "Semi-major axis  ·  million km", fs + 2, ink, "middle", 540);
    const retrograde = points.filter((p) => p.i >= 90).length;
    for (const left of [true, false]) {
      const pad = small ? 30 : 26;
      const x = left ? pad : W - pad, y = small ? 52 : 36;
      const anchor = left ? "start" : "end";
      const n = left ? retrograde : points.length - retrograde;
      t += text([x, y], left ? "RETROGRADE" : "PROGRADE", fs, ink, anchor, 600, 'letter-spacing="2"');
      t += text([x, y + fs * 1.4], `${n} ${n === 1 ? "moon" : "moons"}`, fs, ink, anchor, 450, 'class="direction-count"');
    }
    return { paths: t, labels: "" };
  }

  function markerRadius(m) {
    const d = Math.sqrt(m.diameter ?? 2);
    const regular = REGULAR_GROUPS.has(m.g);
    const r = regular ? Math.min(5, 2 + 0.05 * d) : Math.min((CONFIG.irregularCap || 14) * Math.sqrt(zoom), 2.55 * d);
    return .6 * r * (m.x ? Math.sqrt(Math.PI) / 2 : 1);
  }

  function marker(p) {
    const { m, xy: [x, y], r, color } = p;
    const width = small ? 1.8 : 1.1;
    const opacity = m.x ? .36 : .14;
    const opts = `class="moon" data-name="${escapeText(m.n)}" fill="${color}" fill-opacity="${opacity}" stroke="${color}" stroke-width="${width}"`;
    if (m.x) return `<rect x="${x - r}" y="${y - r}" width="${2 * r}" height="${2 * r}" ${opts}/>`;
    return `<circle cx="${x}" cy="${y}" r="${r}" ${opts}/>`;
  }

  function callouts(selected) {
    let t = "";
    if (zoom === 1) {
      const anchors = (CONFIG.anchors || []).filter(a => !small || a.mobile);
      for (const a of anchors) {
        if (a.modes && !a.modes.includes(mode.value)) continue;
        const p = points.find((p) => p.m.n === a.name);
        if (!p || p === selected) continue;
        const [x, y] = p.xy, ox = a.ox, oy = a.oy, side = Math.sign(ox) || 1;
        const to = [x + ox, y + oy];
        if (selected) {
          const [sx, sy] = selected.xy, offset = small ? 78 : 55;
          const lx = sx + (sx < W / 2 ? offset : -offset);
          if (Math.abs(lx - to[0]) < fs * 6 && Math.abs(sy - offset - to[1]) < fs * 1.5) continue;
        }
        t += line(step(p.xy, to, (p.r + 3) / Math.hypot(ox, oy)), to, p.color, 1.2);
        t += text([to[0] + side * 5, to[1] + fs * .33], a.label || a.name, fs + 1, p.color, side < 0 ? "end" : "start", 600, halo);
      }
    }
    if (selected && selected.visible) {
      const { xy, r, m, color } = selected;
      t += circle(xy, r + 5, pal.canvasBg, 5) + circle(xy, r + 5, color, 2) + marker(selected);
      const side = xy[0] < W / 2 ? 1 : -1, off = small ? 78 : 55;
      const to = [xy[0] + side * off, xy[1] + (xy[1] < 100 ? off : -off)];
      t += line(step(xy, to, (r + 7) / Math.hypot(off, off)), to, color, 1.7);
      t += text([to[0] + side * 6, to[1] + 6], m.n, fs + 3, color, side > 0 ? "start" : "end", 650, halo);
    }
    return t;
  }

  function spanOpacityFor(p) {
    if (zoom > 1) return pal.light ? .085 : .14;
    if (CONFIG.spanOpacity && CONFIG.spanOpacity[p.m.g] != null) return CONFIG.spanOpacity[p.m.g];
    return p.i > 90 ? .22 : .42;
  }

  function draw() {
    if (frame) cancelAnimationFrame(frame);
    frame = 0;
    tip.hidden = true;
    geometry();
    const shown = MOONS.filter((m) => state.layers[m.layer]);
    points = shown.map((m) => {
      const { a, i, q, Q } = values(m), xy = pos(a, i), [x, y] = xy;
      const r = markerRadius(m) * (small ? 1.5 : 1) * Math.min(1.65, zoom ** .15);
      const visible = x >= -r && x <= W + r && y >= -r && y <= H + r;
      return { m, xy, i, q, Q, r, visible, color: moonColor(m) };
    }).sort((a, b) => ((a.m.x ? 1 : 0) - (b.m.x ? 1 : 0)) || b.r - a.r);
    const fg = points.find((p) => p.m === state.selected);
    const { paths, labels } = zoom > 1 ? zoomGrid() : overviewGrid();
    let t = `<rect width="${W}" height="${H}" fill="${pal.canvasBg}"/><g font-family="system-ui, sans-serif">` + paths;
    if ($("atlasSpans").checked) {
      for (const p of points) {
        if (p === fg) continue;
        const ends = clipLine(pos(p.q, p.i), pos(p.Q, p.i));
        if (!ends) continue;
        t += line(...ends, p.color, small ? 2.7 : 1.9, `class="span" opacity="${spanOpacityFor(p)}"`);
      }
      if (fg) {
        const ends = clipLine(pos(fg.q, fg.i), pos(fg.Q, fg.i));
        if (ends) t += line(...ends, fg.color, small ? 4 : 3, 'class="span"');
      }
    }
    t += labels;
    for (const p of points) if (p.visible && p !== fg) t += marker(p);
    plot.innerHTML = t + callouts(fg) + "</g>";
    $("atlasCount").textContent = `${points.filter((p) => p.visible).length} of ${points.length} in view · ${zoom.toFixed(zoom >= 10 ? 0 : 1)}×`;
    $("atlasMinus").disabled = zoom === 1;
    $("atlasPlus").disabled = zoom === 300;
  }

  function schedule() {
    if (!frame) frame = requestAnimationFrame(draw);
    tip.hidden = true;
  }
  function reset() {
    zoom = 1; dx = dy = 0;
    schedule();
  }
  function zoomAt(k, [x, y] = [W / 2, H / 2]) {
    const next = Math.max(1, Math.min(300, k));
    if (next === 1) return reset();
    const ratio = next / zoom;
    dx = (dx + W / 2 - x) * ratio + x - W / 2;
    dy = (dy + cy - y) * ratio + y - cy;
    zoom = next;
    schedule();
  }
  function fit(moons) {
    if (!moons.length) return;
    geometry();
    const xs = [], ys = [];
    for (const m of moons) {
      const { a, i } = values(m);
      xs.push(a * Math.cos(i * rad));
      ys.push(a * Math.sin(i * rad));
    }
    const x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
    const unit0 = R / limit;
    const minWidth = moons.length === 1 ? Math.max(.25, values(moons[0]).a * .21) : .25;
    zoom = Math.min(300, .77 * W / (unit0 * Math.max(minWidth, x1 - x0)), .68 * H / (unit0 * Math.max(.14, y1 - y0)));
    if (zoom <= 1) return reset();
    dx = -(x0 + x1) / 2 * unit0 * zoom;
    dy = H / 2 - cy + (y0 + y1) / 2 * unit0 * zoom;
    schedule();
  }
  function cursor(e) {
    const rect = plot.getBoundingClientRect();
    return [(e.clientX - rect.left) * W / rect.width, (e.clientY - rect.top) * H / rect.height];
  }
  function hit([x, y]) {
    let best = null, bestScore = Infinity;
    for (const p of points) {
      if (!p.visible) continue;
      const d = Math.hypot(p.xy[0] - x, p.xy[1] - y);
      if (d <= Math.max(p.r + (small ? 12 : 6), small ? 18 : 9)) {
        const score = d - (p.m.x ? 2.5 : 0);
        if (score < bestScore) { best = p; bestScore = score; }
      }
    }
    return best;
  }
  function hover(e) {
    const p = hit(cursor(e));
    plot.style.cursor = p ? "pointer" : "grab";
    tip.hidden = !p;
    if (!p) return;
    const { m } = p, { a, i, e: ecc } = values(m);
    tip.innerHTML = `${symbol(moonColor(m), m.x)} <strong>${escapeText(m.n)}</strong> · ${
      escapeText(m.sg ? `${m.g} · ${subgroupLabel(m)}` : m.g)
    }<br>${orbitLabel(m)}<br>${diameterLabel(m)}<br>${a.toFixed(3)} Gm · ${i.toFixed(2)}° · e ${ecc.toFixed(3)}`;
    const rect = plot.getBoundingClientRect(), x = e.clientX - rect.left, y = e.clientY - rect.top;
    tip.style.left = Math.max(4, x + tip.offsetWidth + 20 > rect.width ? x - tip.offsetWidth - 15 : x + 15) + "px";
    tip.style.top = Math.max(4, Math.min(y - 30, rect.height - tip.offsetHeight - 5)) + "px";
  }

  const pointers = new Map();
  let start, moved;
  plot.onpointerdown = (e) => {
    plot.setPointerCapture(e.pointerId);
    pointers.set(e.pointerId, cursor(e));
    start = [e.clientX, e.clientY];
    moved = pointers.size > 1;
    tip.hidden = true;
  };
  plot.onpointermove = (e) => {
    const prev = pointers.get(e.pointerId);
    if (!prev) return hover(e);
    if (!moved && Math.hypot(e.clientX - start[0], e.clientY - start[1]) < 3) return;
    moved = true;
    const xy = cursor(e);
    if (pointers.size === 2) {
      const [x, y] = Array.from(pointers.values()).find((p) => p !== prev);
      const dist = (p) => Math.hypot(p[0] - x, p[1] - y);
      zoomAt(zoom * dist(xy) / Math.max(1, dist(prev)), [x, y]);
    } else if (zoom > 1) {
      dx += xy[0] - prev[0];
      dy += xy[1] - prev[1];
      schedule();
    }
    pointers.set(e.pointerId, xy);
  };
  plot.onpointerup = (e) => {
    if (pointers.delete(e.pointerId) && !moved) {
      const p = hit(cursor(e));
      selectMoon(p?.m || null);
    }
  };
  plot.onlostpointercapture = plot.onpointercancel = (e) => pointers.delete(e.pointerId);
  plot.onpointerleave = () => tip.hidden = true;
  plot.addEventListener("wheel", (e) => {
    e.preventDefault();
    const delta = e.deltaY * (e.deltaMode === 1 ? 16 : e.deltaMode === 2 ? 300 : 1);
    zoomAt(zoom * Math.exp(-delta * .0016), cursor(e));
  }, { passive: false });
  plot.ondblclick = reset;

  function zoomButton(factor) {
    const selected = points.find((p) => p.visible && p.m === state.selected);
    zoomAt(zoom * factor, selected?.xy);
  }
  $("atlasPlus").onclick = () => zoomButton(1.5);
  $("atlasMinus").onclick = () => zoomButton(1 / 1.5);
  $("atlasReset").onclick = reset;
  $("atlasSpans").onchange = schedule;
  $("atlasSave").onclick = () => {
    draw();
    const copy = plot.cloneNode(true);
    const key = $("spanKey").cloneNode(true);
    const height = small ? 120 : 76;
    copy.setAttribute("viewBox", `0 0 ${W} ${H + height}`);
    const footer = copy.querySelector("rect").cloneNode();
    footer.setAttribute("y", H);
    footer.setAttribute("height", height);
    copy.append(footer);
    key.setAttribute("width", height * 2);
    key.setAttribute("height", height);
    key.setAttribute("x", W / 2 - height);
    key.setAttribute("y", H);
    key.setAttribute("color", pal.families[CONFIG.spanKeyFamily] || pal.primary || "#60a5fa");
    key.querySelector("g").setAttribute("color", ink);
    copy.append(key);
    const svg = new XMLSerializer().serializeToString(copy);
    const url = URL.createObjectURL(new Blob([svg], { type: "image/svg+xml" }));
    const a = document.createElement("a");
    a.href = url;
    a.download = `${CONFIG.slug}-${mode.value}.svg`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  };

  // Populate Fit family dropdown with optional subgroups
  for (const l of LAYERS.filter((l) => l.kind === "known")) {
    group.add(new Option(l.label, l.key));
    const sgs = (CONFIG.subgroups && CONFIG.subgroups[l.key]) || [];
    for (const sg of sgs) {
      group.add(new Option(`  ↳ ${sg}`, `sg:${l.key}:${sg}`));
    }
  }
  group.onchange = () => {
    const key = group.value;
    if (!key) return;
    if (key.startsWith("sg:")) {
      const [, fam, sg] = key.split(":");
      state.layers[fam] = true;
      state.layers.extra = true;
      renderLayerChips();
      fit(MOONS.filter((m) => m.sg === sg && state.layers[m.layer]));
    } else {
      state.layers[key] = true;
      renderLayerChips();
      fit(MOONS.filter((m) => m.g === key && state.layers[m.layer]));
    }
    group.value = "";
  };
  mode.onchange = () => {
    updateInspector();
    renderMoonList();
    schedule();
  };

  // === SIDEBAR UI ===
  function selectMoon(m) {
    if (m && zoom > 1 && plot.clientWidth) {
      const { a, i } = values(m);
      const [x, y] = pos(a, i);
      if (x < 0 || x > W || y < 0 || y > H) fit([m]);
    }
    state.selected = m;
    updateInspector();
    renderMoonList();
    draw();
  }

  function updateInspector() {
    const m = state.selected;
    const sw = $("inspSwatch"), nm = $("inspName"), bg = $("inspBadge");
    const gp = $("inspGroup"), lk = $("inspLinkBox"), gr = $("inspGrid"), mt = $("inspMeta");
    if (!m) {
      sw.hidden = true;
      nm.textContent = "Select a moon";
      bg.textContent = "";
      gp.textContent = "Click any moon in the plot or catalog list to inspect its orbit.";
      lk.classList.add("hidden");
      lk.innerHTML = "";
      gr.innerHTML = "";
      mt.classList.add("hidden");
      return;
    }
    sw.hidden = false;
    sw.className = symbolClass(m.x);
    sw.style.setProperty("--family", moonColor(m));
    nm.textContent = m.n;
    bg.textContent = orbitLabel(m);
    const orbit = values(m);
    const sense = orbit.i >= 90 ? "Retrograde" : "Prograde";
    const sizes = diameterLabel(m).split(" · ").map(s => s.replaceAll(" ", "\u00a0"));
    gp.textContent = `${m.sg ? `${m.g} · ${subgroupLabel(m)}` : `${m.g} group`} · ${sense} · ${sizes.join(" · ")}`;

    lk.innerHTML = "";
    const noteParts = [];
    if (m.note) noteParts.push(m.note);
    if (noteParts.length) {
      const p = document.createElement("div");
      p.textContent = noteParts.join(" ");
      lk.appendChild(p);
    }
    if (m.links && m.links.length) {
      const row = document.createElement("div");
      row.className = "flex flex-wrap gap-x-3 gap-y-1";
      for (const ln of m.links) {
        const a = document.createElement("a");
        a.href = ln.url;
        a.target = "_blank";
        a.rel = "noopener noreferrer";
        a.className = "insp-link font-medium";
        a.textContent = ln.label;
        row.appendChild(a);
      }
      lk.appendChild(row);
    }
    lk.classList.toggle("hidden", !lk.childNodes.length);

    const cells = [
      ["Mean a (Gm)", orbit.a.toFixed(3)],
      ["e", orbit.e.toFixed(4)],
      ["i (°)", orbit.i.toFixed(2) + "°"],
      ["Period", orbit.P >= 10 ? (orbit.P.toFixed(1) + " d") : (orbit.P.toFixed(2) + " d")],
      ["a (1 − e)", orbit.q.toFixed(2) + " Gm"],
      ["a (1 + e)", orbit.Q.toFixed(2) + " Gm"],
    ];
    gr.innerHTML = cells.map(([k, v]) => `
      <div class="rounded-lg border border-[var(--border)] bg-[var(--background)] px-2.5 py-1.5">
        <div class="text-xs text-[var(--muted-foreground)]">${k}</div>
        <div class="text-xs font-mono font-semibold text-[var(--foreground)] mt-0.5">${v}</div>
      </div>
    `).join("");

    const rows = [];
    if (m.nobs != null) {
      const epoch = m.x || m.fit ? "Fit epoch" : "Orbit epoch";
      const arc = m.arc >= 365 ? `${(m.arc / 365.25).toFixed(1)} yr (${m.arc.toFixed(0)} d)` : `${m.arc.toFixed(1)} d`;
      const rms = m.rms != null ? `${m.rms.toFixed(3)}″` : "no local fit";
      rows.push(
        [`${epoch} / oppositions`, `${m.ep} / ${m.opp ?? "—"}`],
        ["Observational arc", arc],
        ["Date span", m.span || "—"],
        ["Obs / 2D RMS", `${m.nobs} obs · ${rms}`],
      );
    } else {
      rows.push(["Orbit epoch", m.ep || "—"], ["Local astrometry", "Not available"]);
    }
    rows.push(["Est. abs. mag H<sub>V</sub>", m.H != null ? m.H.toFixed(2) : "—"]);
    let htmlRows = rows.map(([label, value]) => `
      <div class="flex flex-wrap justify-between gap-x-2"><span>${label}</span><span class="font-mono text-[var(--foreground)]">${escapeText(value)}</span></div>
    `).join("");
    if (m.alias) {
      htmlRows += `<div class="flex justify-between items-baseline gap-x-3"><span class="shrink-0">Other designations</span><span class="font-mono text-[var(--foreground)] text-right">${escapeText(m.alias)}</span></div>`;
    }
    mt.innerHTML = htmlRows;
    mt.classList.remove("hidden");
  }

  function renderLayerChips() {
    const wrap = $("layerChips");
    wrap.innerHTML = "";
    for (const l of LAYERS) {
      const cnt = MOONS.filter(m => m.layer === l.key).length;
      if (!cnt) continue;
      const active = state.layers[l.key];
      const col = l.kind === "known" ? pal.families[l.key] : pal.muted;
      const btn = document.createElement("button");
      btn.className = `inline-flex items-center gap-1.5 text-xs px-2.5 py-1 rounded-md border transition font-medium ${active ? "chip-active" : "chip-inactive"}`;
      btn.innerHTML = `${symbol(col, l.kind === "extra")}<span>${escapeText(l.label)}</span><span class="font-mono text-[var(--muted-foreground)]">${cnt}</span>`;
      btn.onclick = () => {
        state.layers[l.key] = !state.layers[l.key];
        renderLayerChips();
        draw();
      };
      wrap.appendChild(btn);
    }
  }

  function renderMoonList() {
    const listEl = $("moonList");
    const q = state.search.trim().toLowerCase();
    const filtered = MOONS.filter(m => {
      if (state.catFilter === "extra" && !m.x) return false;
      if (state.catFilter === "known" && m.x) return false;
      if (q && ![m.n, m.g, m.sg, m.alias, m.note].some(s => s && s.toLowerCase().includes(q))) return false;
      return true;
    });
    listEl.innerHTML = "";
    if (!filtered.length) {
      listEl.innerHTML = `<div class="text-xs text-[var(--muted-foreground)] py-4 text-center">No matching moons</div>`;
      return;
    }
    for (const m of filtered) {
      const isSel = m === state.selected;
      const col = moonColor(m);
      const row = document.createElement("button");
      row.className = `w-full text-left px-2 py-1.5 flex items-center justify-between gap-2 hover:bg-[var(--secondary)] transition rounded ${isSel ? "bg-[var(--secondary)]" : ""}`;
      const orbit = values(m);
      const rightTxt = m.x
        ? `${(m.arc / 365.25).toFixed(1)}y · ${orbit.a.toFixed(1)}`
        : `${orbit.a.toFixed(orbit.a < 1 ? 2 : 1)} Gm · ${orbit.i.toFixed(0)}°`;
      row.innerHTML = `
        <span class="flex items-center gap-2 min-w-0">
          ${symbol(col, m.x)}
          <span class="text-xs font-medium text-[var(--foreground)] truncate">${escapeText(m.n)}</span>
          <span class="text-xs text-[var(--muted-foreground)] truncate">${escapeText(m.sg ? `${m.g} (${subgroupLabel(m)})` : m.g)}</span>
        </span>
        <span class="text-xs font-mono text-[var(--muted-foreground)] shrink-0">${rightTxt}</span>
      `;
      row.onclick = () => {
        if (!state.layers[m.layer]) {
          state.layers[m.layer] = true;
          renderLayerChips();
        }
        selectMoon(m);
      };
      listEl.appendChild(row);
    }
  }

  $("btnFocusSel").onclick = () => {
    const m = state.selected;
    if (!m) return;
    if (!state.layers[m.layer]) {
      state.layers[m.layer] = true;
      renderLayerChips();
    }
    fit([m]);
  };
  $("btnClearSel").onclick = () => selectMoon(null);
  $("btnLayerAll").onclick = () => {
    for (const l of LAYERS) state.layers[l.key] = true;
    renderLayerChips(); draw();
  };
  $("btnLayerExtra").onclick = () => {
    for (const l of LAYERS) state.layers[l.key] = (l.kind === "extra");
    renderLayerChips(); draw();
  };
  $("txtSearch").oninput = (e) => {
    state.search = e.target.value;
    renderMoonList();
  };
  document.querySelectorAll(".cat-btn").forEach(btn => {
    btn.onclick = () => {
      state.catFilter = btn.dataset.cat;
      document.querySelectorAll(".cat-btn").forEach(b => {
        b.className = "cat-btn text-xs px-2 py-1 rounded " + (b === btn ? "tab-active" : "tab-inactive");
      });
      renderMoonList();
    };
  });

  // Theme toggle
  const btnTheme = $("btnTheme");
  function syncThemeLabel() {
    btnTheme.textContent = isLightTheme() ? "Dark" : "Light";
  }
  function syncSpanKeyColor() {
    const key = $("spanKey");
    if (key) key.style.color = pal.families[CONFIG.spanKeyFamily] || "#60a5fa";
  }
  function onThemeChange() {
    pal = getPalette();
    tip.hidden = true;
    syncThemeLabel();
    syncSpanKeyColor();
    renderLayerChips();
    updateInspector();
    renderMoonList();
    draw();
  }
  btnTheme.onclick = () => {
    const toLight = !isLightTheme();
    document.documentElement.classList.toggle("light", toLight);
    document.documentElement.classList.toggle("dark", !toLight);
    window.dispatchEvent(new Event("themechange"));
  };
  window.addEventListener("themechange", onThemeChange);
  window.matchMedia("(prefers-color-scheme: light)").addEventListener("change", e => {
    if (document.documentElement.classList.contains("dark")) return;
    document.documentElement.classList.toggle("light", e.matches);
    onThemeChange();
  });
  window.addEventListener("resize", schedule);

  if (!(RAW.extra && RAW.extra.length)) {
    for (const id of ["legendExtra", "btnLayerExtra", "catFilterWrap"]) {
      const el = $(id);
      if (el) el.hidden = true;
    }
    const sub = $("layerSubtext");
    if (sub) sub.textContent = "● Known moons colored by dynamical family.";
  }

  syncThemeLabel();
  syncSpanKeyColor();
  renderLayerChips();
  renderMoonList();
  draw();
