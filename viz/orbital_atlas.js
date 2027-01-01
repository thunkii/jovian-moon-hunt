// Inlined by stage 6 inside the viewer: same catalog, filters, selection and palette.
const atlas = (() => {
  const $ = (id) => document.getElementById(id);
  const plot = $("polarPlot"), mode = $("atlasMode"), group = $("atlasGroup");
  const W = 1080, limit = 40, rad = DEG, halfHill = 25.1;
  const num = (n, d = 2) => n.toFixed(d);
  const escapeText = (s) =>
    String(s).replaceAll("&", "&amp;").replaceAll("<", "&lt;").replaceAll(">", "&gt;").replaceAll(
      '"',
      "&quot;",
    );
  let H, cy, R, unit, fs, small, origin, points = [], zoom = 1, dx = 0, dy = 0;
  let ink, accent, grid, spoke, halo, frame = 0;

  function geometry() {
    small = plot.clientWidth < 630;
    const previousR = R, previousOffset = cy - H / 2;
    H = small ? 708 : 628;
    cy = small ? 558 : 525;
    R = small ? 460 : 484;
    fs = small ? 28 : 16;
    if (previousR && previousR !== R && zoom > 1) {
      // Preserve the physical point at the centre when the layout changes.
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
    if (mode.value === "epoch" || !m.mean) return m;
    const { a, e, P, i, jorb } = m.mean;
    return { a, e, P, i: mode.value === "jorb" ? jorb : i, q: a * (1 - e), Q: a * (1 + e) };
  }
  function eligible(m) {
    return mode.value === "epoch" || !!m.mean;
  }
  function pos(d, i) {
    return [origin[0] + d * unit * Math.cos(i * rad), origin[1] - d * unit * Math.sin(i * rad)];
  }
  const line = ([x, y], [u, v], s, w = 1, opt = "") =>
    `<path d="M${x} ${y}L${u} ${v}" stroke="${s}" stroke-width="${w}" ${opt}/>`;
  const circle = ([x, y], r, s, w, opt = "") =>
    `<circle cx="${x}" cy="${y}" r="${r}" fill="none" stroke="${s}" stroke-width="${w}" ${opt}/>`;
  const text = ([x, y], str, size = fs, c = ink, anchor = "middle", weight = 450, opt = "") =>
    `<text x="${x}" y="${y}" fill="${c}" font-size="${size}" font-weight="${weight}" text-anchor="${anchor}" ${opt}>${
      escapeText(str)
    }</text>`;
  const step = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
  // Restrict paths to visible sections even at 300×. In particular, never ask
  // the SVG renderer to dash a full, mostly off-screen 450,000-unit arc.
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
  // Parametric segment clipping, also used for spans with both endpoints off screen.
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
    // Avoid placing text on top of markers or the selection label.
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
        [0, size * .34],
        str,
        size,
        colour,
        "middle",
        500,
        `${halo} class="${cls}" transform="translate(${u} ${v}) rotate(${angle})"`,
      );
      return true;
    }
    function ring(d, col, width, style, caption) {
      const radius = d * unit;
      if (radius < near - 7 || radius > far + 7) return;
      for (const [lo, hi] of visibleArcs(radius)) {
        const [u, v] = pos(d, lo), [a, b] = pos(d, hi);
        paths +=
          `<path d="M${u} ${v}A${radius} ${radius} 0 0 0 ${a} ${b}" fill="none" stroke="${col}" stroke-width="${width}" ${style}/>`;
        const length = radius * (hi - lo) * rad;
        if (!caption || length < size * caption.length * .72) continue;
        // Keep each label tangent, upright and near one end of the visible section.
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
    // Choose an angular step based on the radius within the view, not the full disk.
    const radius = Math.min(reach, Math.max(395, Math.hypot(x - W / 2, y - H / 2)));
    const stepDeg =
      [.05, .1, .2, .25, .5, 1, 2, 2.5, 5, 10, 15, 30].find((i) => i * rad * radius >= (small ? 164 : 122)) ||
      30;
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
      return `<path d="M${x} ${y}a${r} ${r} 0 0 1 ${
        2 * r
      } 0" fill="none" stroke="${col}" stroke-width="${w}" ${opt}/>`;
    }
    for (let d = 5; d < limit; d += 5) t += arc(d, grid, 1, 'stroke-dasharray="4 5"');
    for (let i = 15; i < 180; i += 15) {
      t += line(origin, pos(limit, i), grid, 1, i === 90 ? "" : 'stroke-dasharray="3 5"');
    }
    t += arc(halfHill, accent, 1.65, 'stroke-dasharray="7 5"');
    t += arc(limit, ink, 1.6) + line(pos(limit, 180), pos(limit, 0), ink, 1.6);
    for (let i = 0; i <= 180; i += 5) {
      t += line(pos(limit, i), pos(limit - (i % 15 ? 6 : 12) / unit, i), ink, 1.5);
      if (!(i % (small ? 30 : 15))) {
        let [x, y] = pos(limit + (small ? 39 : 28) / unit, i);
        t += text([x, y + fs * .34], i + "°");
      }
    }
    for (let j = -8; j <= 8; j++) {
      const d = Math.abs(j) * 5, p = pos(d, j < 0 ? 180 : 0);
      t += line(p, [p[0], p[1] + 7], ink, 1.4);
      if (small && j % 2) continue;
      t += text([p[0], p[1] + (small ? 39 : 27)], d);
    }
    t += text(
      [W / 2, cy - halfHill * unit - (small ? 18 : 13)],
      "½ Hill radius",
      fs,
      accent,
      "middle",
      520,
      halo,
    );
    t += text([W / 2, H - (small ? 38 : 28)], "Semi-major axis  ·  million km", fs + 2, ink, "middle", 540);
    const retrograde = points.filter((p) => p.i >= 90).length;
    for (const left of [true, false]) {
      const pad = small ? 30 : 26;
      const x = left ? pad : W - pad, y = small ? 52 : 36;
      const anchor = left ? "start" : "end";
      const n = left ? retrograde : points.length - retrograde;
      t += text([x, y], left ? "RETROGRADE" : "PROGRADE", fs, ink, anchor, 600, 'letter-spacing="2"');
      t += text(
        [x, y + fs * 1.4],
        `${n} ${n === 1 ? "moon" : "moons"}`,
        fs,
        ink,
        anchor,
        450,
        'class="direction-count"',
      );
    }
    return { paths: t, labels: "" };
  }
  // Equal outer area at the same diameter: πr² for a circle, 2s² for a
  // diamond with half-diagonal s, 4h² for a square with half-side h.
  // Relax the overview cap as clusters spread out.
  function markerRadius(m) {
    const d = Math.sqrt(m.diameter ?? 2);
    const regular = m.g === "Galilean" || m.g === "Inner";
    const r = regular ? Math.min(5, 2 + 0.05 * d) : Math.min(14 * Math.sqrt(zoom), 2.55 * d);
    return .6 * r * (m.j ? Math.sqrt(Math.PI / 2) : m.x ? Math.sqrt(Math.PI) / 2 : 1);
  }

  function marker(p) {
    const { m, xy: [x, y], r, color } = p;
    const hollow = m.j && !m.my;
    const width = small ? 1.8 : 1.1;
    const opacity = hollow ? 0 : (m.j || m.x) ? .36 : .14;
    const opts = `class="moon" data-name="${
      escapeText(m.n)
    }" fill="${color}" fill-opacity="${opacity}" stroke="${color}" stroke-width="${width}"`;
    if (m.j) return `<path d="M${x} ${y - r}l${r} ${r}l${-r} ${r}l${-r} ${-r}Z" ${opts}/>`;
    if (m.x) return `<rect x="${x - r}" y="${y - r}" width="${2 * r}" height="${2 * r}" ${opts}/>`;
    return `<circle cx="${x}" cy="${y}" r="${r}" ${opts}/>`;
  }
  function callouts(selected) {
    let t = "";
    if (zoom === 1) {
      // Label the best-known member of each cluster. Leave the selected label clear.
      const anchors = [
        ["Pasiphae", -44, -85],
        ["Ananke", 68, -70],
        ["Iocaste", 62, -44],
        ["Hermippe", 56, -18],
        ["Euporie", 78, 17],
        ["Carme", -32, 48],
        ["Himalia", 57, 37],
        ["Carpo", 40, -52],
        ["Themisto", -36, -23],
        ["Valetudo", 71, 5],
      ];
      for (const [name, ox, oy] of anchors) {
        if (small && !["Carme", "Ananke", "Himalia"].includes(name)) continue;
        const p = points.find((p) => p.m.n === name);
        if (!p || p === selected) continue;
        const [x, y] = p.xy, side = Math.sign(ox);
        const to = [x + ox, y + oy];
        if (selected) {
          const [sx, sy] = selected.xy, offset = small ? 78 : 55;
          const lx = sx + (sx < W / 2 ? offset : -offset);
          if (Math.abs(lx - to[0]) < fs * 6 && Math.abs(sy - offset - to[1]) < fs * 1.5) continue;
        }
        t += line(step(p.xy, to, (p.r + 3) / Math.hypot(ox, oy)), to, p.color, 1.2);
        t += text(
          [to[0] + side * 5, to[1] + fs * .33],
          name,
          fs + 1,
          p.color,
          side < 0 ? "end" : "start",
          600,
          halo,
        );
      }
    }
    if (selected && selected.visible) {
      const { xy, r, m, color } = selected;
      t += circle(xy, r + 5, pal.canvasBg, 5) + circle(xy, r + 5, color, 2) + marker(selected);
      const side = xy[0] < W / 2 ? 1 : -1, off = small ? 78 : 55;
      const to = [xy[0] + side * off, xy[1] + (xy[1] < 100 ? off : -off)];
      t += line(step(xy, to, (r + 7) / Math.hypot(off, off)), to, color, 1.7);
      t += text(
        [to[0] + side * 6, to[1] + 6],
        m.n,
        fs + 3,
        color,
        side > 0 ? "start" : "end",
        650,
        halo,
      );
    }
    return t;
  }
  function draw() {
    if (frame) cancelAnimationFrame(frame);
    frame = 0;
    if (state.view !== "2d") return;
    tip.hidden = true;
    geometry();
    const shown = MOONS.filter((m) => state.layers[m.layer] && eligible(m));
    points = shown.map((m) => {
      const { a, i, q, Q } = values(m), xy = pos(a, i), [x, y] = xy;
      const r = markerRadius(m) * (small ? 1.5 : 1) * Math.min(1.65, zoom ** .15);
      const visible = x >= -r && x <= W + r && y >= -r && y <= H + r;
      return { m, xy, i, q, Q, r, visible, color: moonColor(m) };
    }).sort((a, b) => ((a.m.j ? 2 : a.m.x ? 1 : 0) - (b.m.j ? 2 : b.m.x ? 1 : 0)) || b.r - a.r);
    const fg = points.find((p) => p.m === state.selected);
    const { paths, labels } = zoom > 1 ? zoomGrid() : overviewGrid();
    let t =
      `<rect width="${W}" height="${H}" fill="${pal.canvasBg}"/><g font-family="system-ui, sans-serif">` +
      paths;
    if ($("atlasSpans").checked) {
      for (const p of points) {
        if (p === fg) continue;
        const ends = clipLine(pos(p.q, p.i), pos(p.Q, p.i));
        if (!ends) continue;
        const opacity = zoom > 1 ? (pal.light ? .065 : .13) : p.m.g === "Carme" ? .12 : p.i > 90 ? .22 : .5;
        t += line(...ends, p.color, small ? 2.7 : 1.9, `class="span" opacity="${opacity}"`);
      }
      if (fg) {
        const ends = clipLine(pos(fg.q, fg.i), pos(fg.Q, fg.i));
        if (ends) t += line(...ends, fg.color, small ? 4 : 3, 'class="span"');
      }
    }
    t += labels;
    for (const p of points) if (p.visible && p !== fg) t += marker(p);
    plot.innerHTML = t + callouts(fg) + "</g>";
    $("atlasCount").textContent = `${points.filter((p) => p.visible).length} of ${points.length} in view · ${
      zoom.toFixed(zoom >= 10 ? 0 : 1)
    }×`;
    $("atlasMinus").disabled = zoom === 1;
    $("atlasPlus").disabled = zoom === 300;
  }
  function schedule() {
    if (!frame) frame = requestAnimationFrame(draw);
    tip.hidden = true;
  }
  function reset() {
    zoom = 1;
    dx = dy = 0;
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
  // Fit marker centres, not full spans: dense families should fill the plot.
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
    zoom = Math.min(
      300,
      .77 * W / (unit0 * Math.max(minWidth, x1 - x0)),
      .68 * H / (unit0 * Math.max(.14, y1 - y0)),
    );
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
    let best = null, distance = Infinity;
    for (const p of points) {
      if (!p.visible) continue;
      const d = Math.hypot(p.xy[0] - x, p.xy[1] - y);
      if (d < distance && d <= Math.max(p.r + (small ? 12 : 6), small ? 18 : 9)) {
        best = p;
        distance = d;
      }
    }
    return best;
  }
  const tip = $("atlasTip");
  function hover(e) {
    const p = hit(cursor(e));
    plot.style.cursor = p ? "pointer" : "grab";
    tip.hidden = !p;
    if (!p) return;
    const { m } = p, { a, i, e: ecc } = values(m);
    tip.innerHTML = `${symbol(moonColor(m), m.j, m.my, m.x)} <strong>${escapeText(m.n)}</strong> · ${
      escapeText(m.sg ? `${m.g} · ${subgroupLabel(m)}` : m.g)
    }<br>${orbitLabel(m)}<br>${diameterLabel(m)}<br>${a.toFixed(3)} Gm · ${i.toFixed(2)}° · e ${
      ecc.toFixed(3)
    }`;
    const rect = plot.getBoundingClientRect(), x = e.clientX - rect.left, y = e.clientY - rect.top;
    tip.style.left = Math.max(4, x + tip.offsetWidth + 20 > rect.width ? x - tip.offsetWidth - 15 : x + 15) +
      "px";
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
    // Cover the margin used for path clipping so it cannot bleed into the key.
    const footer = copy.querySelector("rect").cloneNode();
    footer.setAttribute("y", H);
    footer.setAttribute("height", height);
    copy.append(footer);
    key.setAttribute("width", height * 2);
    key.setAttribute("height", height);
    key.setAttribute("x", W / 2 - height);
    key.setAttribute("y", H);
    key.setAttribute("color", pal.families.Himalia);
    key.querySelector("g").setAttribute("color", ink);
    copy.append(key);
    const svg = new XMLSerializer().serializeToString(copy);
    const url = URL.createObjectURL(new Blob([svg], { type: "image/svg+xml" }));
    const a = document.createElement("a");
    a.href = url;
    a.download = `jupiter-${mode.value}.svg`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  };
  for (const l of LAYERS.filter((l) => l.kind === "known")) {
    group.add(new Option(l.label, l.key));
    if (l.key === "Ananke") {
      group.add(new Option("  ↳ core", "sg:Core Ananke"));
      group.add(new Option("  ↳ Iocaste", "sg:Iocaste"));
      group.add(new Option("  ↳ Hermippe", "sg:Hermippe"));
      group.add(new Option("  ↳ Euporie", "sg:Euporie"));
    }
  }
  group.onchange = () => {
    const key = group.value;
    if (!key) return;
    if (key.startsWith("sg:")) {
      const sg = key.slice(3);
      state.layers.Ananke = true;
      state.layers.jmrd_my = true;
      state.layers.extra = true;
      renderLayerChips();
      fit(MOONS.filter((m) => eligible(m) && m.sg === sg && state.layers[m.layer]));
    } else {
      state.layers[key] = true;
      renderLayerChips();
      fit(MOONS.filter((m) => eligible(m) && m.g === key && state.layers[m.layer]));
    }
    group.value = "";
  };
  mode.onchange = () => {
    if (state.selected && !eligible(state.selected)) state.selected = null;
    updateInspector();
    renderMoonList();
    schedule();
  };
  // A single-opposition object has no long-term mean. Never present its
  // osculating elements as a mean, or put them in a different reference plane.
  function reveal(m) {
    if (!m) return;
    if (!eligible(m)) mode.value = "epoch";
    if (zoom > 1 && plot.clientWidth) {
      const { a, i } = values(m);
      const [x, y] = pos(a, i);
      if (x < 0 || x > W || y < 0 || y > H) fit([m]);
    }
  }
  return { draw, values, reveal, fit, isMean: () => mode.value !== "epoch" };
})();
