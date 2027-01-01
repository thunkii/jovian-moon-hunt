// Jovian family plots. The catalog is the only source of moon data.
'use strict';
const populations = {
  published: 'Published', published_extended: 'Published', jmrd: 'JMRD',
  extra_unpublished: 'Other candidates', extra_unpublished_extended: 'Other candidates',
};

// Windows from K Ly's rank-size plots; Carme has two fits to the same curve.
const families = [
  {name: 'Himalia', color: 'blue', windows: [[3, 6]]},
  {name: 'Carpo', color: 'cyan', windows: [[1.5, Infinity]]},
  {name: 'Ananke', color: 'gold', windows: [[3, 6]]},
  {name: 'Core Ananke', color: 'orange', windows: [[3, 6]]},
  // Include all three Iocaste members, including JMRD263 at 1.43 km.
  {name: 'Iocaste', color: 'violet', windows: [[1, Infinity]]},
  {name: 'Hermippe', color: 'olive', windows: [[1.5, Infinity]]},
  {name: 'Euporie', color: 'green', windows: [[1.5, Infinity]]},
  {name: 'Carme', color: 'red', windows: [[3.5, 6], [2.2, 3.5]]},
  {name: 'Pasiphae', color: 'slate', windows: [[2.8, 3.3]]},
];

function member(m, family) {
  return m.group === family || (m.group === 'Ananke' && m.subgroup === family);
}

function readCatalog(catalog) {
  if (!Array.isArray(catalog.moons) || catalog.moons.length !== catalog.n_moons || catalog.span_years !== 1000) {
    throw Error('Expected the complete 1,000-year mean-elements catalog.');
  }
  const seen = new Set();
  const rows = [];
  for (const m of catalog.moons) {
    if (!families.some(f => f.name === m.group)) continue;
    const {name, group, subgroup, diameter_km: d, a_mean_mkm: a, e_mean: e, i_jorb_mean_deg: i} = m;
    if (!name || seen.has(name) || !Object.hasOwn(populations, m.source) ||
        ![d, a, e, i].every(Number.isFinite) || d <= 0 || a <= 0 || i < 0 || i > 180 || e < 0 || e >= 1) {
      throw Error(`Check the name, source, size and mean elements for ${name || 'an unnamed moon'}.`);
    }
    seen.add(name);
    rows.push({name, group, subgroup, d, a: a / 149.5978707, e, i, inv: 1 / d,
      source: populations[m.source], diameterSource: m.diameter_src});
  }
  if (!rows.length) throw Error('No family members found.');
  return rows;
}

function rankSize(moons) {
  // Keep a rank for every object, including tied, rounded diameters, as in the reference.
  return [...moons].sort((a, b) => b.d - a.d || a.name.localeCompare(b.name, 'en'))
    .map((m, j) => ({...m, rank: j + 1}));
}

function fitWindow(ranked, lo, hi) {
  if (!Number.isFinite(lo) || lo <= 0 || !(hi > lo)) return {error: 'Use 0 < min < max'};
  // Rank the whole sample first. Changing the window must not renumber the tail.
  const points = ranked.filter(m => m.d >= lo && m.d <= hi);
  const n = points.length;
  if (n < 3) return {n, error: 'Need ≥ 3 points'};
  const x = points.map(m => Math.log(m.d));
  const y = points.map(m => Math.log(m.rank));
  const sum = values => values.reduce((a, b) => a + b, 0);
  const mx = sum(x) / n, my = sum(y) / n;
  const xx = sum(x.map(v => (v - mx) ** 2));
  if (x[0] === x[n - 1]) return {n, error: 'Need distinct sizes'};
  const q = -sum(x.map((v, j) => (v - mx) * (y[j] - my))) / xx;
  const residuals = y.map((v, j) => v - my + q * (x[j] - mx));
  const se = Math.sqrt(sum(residuals.map(r => r * r)) / (n - 2) / xx);
  const line = [points[n - 1].d, points[0].d].map(d => [d, Math.exp(my - q * (Math.log(d) - mx))]);
  return {n, q, se, line};
}

// Use the same scales for points, tick marks and the fit. Leave room for small
// samples with coincident values, including a single moon after filtering.
function axis(values, length, logarithmic, vertical) {
  const transform = logarithmic ? Math.log10 : v => v;
  const first = Math.min(...values), last = Math.max(...values);
  const min = transform(first), max = transform(last);
  const pad = min === max ? (logarithmic ? 0.15 : Math.abs(min) * .02 || .01) : .055 * (max - min);
  const lower = min - pad, upper = max + pad;
  const fraction = value => (transform(value) - lower) / (upper - lower);
  let ticks = [];
  const target = length / (vertical ? 35 : 65);
  if (logarithmic) {
    // Prefer powers of ten, then major subdivisions. Skip crowded labels.
    for (const scale of [1, 2, 5, 3, 4, 6, 7, 8, 9, 1.5, 2.5, 3.5]) {
      for (let p = Math.floor(lower); p <= upper; p++) {
        const v = scale * 10 ** p, f = fraction(v);
        if (vertical && !Number.isInteger(v)) continue;
        if (f >= 0 && f <= 1 && ticks.every(t => Math.abs(fraction(t) - f) * length > (vertical ? 21 : 34))) {
          ticks.push(v);
        }
      }
    }
  }
  if (ticks.length < 2) {
    const span = logarithmic ? 10 ** upper - 10 ** lower : upper - lower;
    const rough = span / Math.max(2, target), base = 10 ** Math.floor(Math.log10(rough));
    let step = base * ([1, 2, 2.5, 5, 10].find(k => k * base >= rough) || 10);
    if (vertical && logarithmic) step = Math.max(1, Math.ceil(step));
    ticks = [];
    const start = Math.ceil((logarithmic ? 10 ** lower : lower) / step);
    for (let j = start; fraction(j * step) <= 1; j++) ticks.push(+(j * step).toPrecision(8));
  }
  return {ticks, fraction};
}

const projections = {a: 'Mean semimajor axis (au)', e: 'Mean eccentricity', i: 'Mean inclination (°)'};
function draw(plot, panel, field) {
  const {ranked, fit, lo, hi} = panel;
  const log = field === 'd';
  const w = plot.clientWidth;
  if (w < 100 || !ranked.length) return;
  const h = Math.round(Math.max(215, Math.min(405, w * (log ? .62 : .73))));
  const left = log ? 44 : 55, top = 12, width = w - left - 12, height = h - top - 44;
  const xs = ranked.map(m => m[field]);
  const ys = ranked.map(m => log ? m.rank : m.inv);
  if (log && !fit.error) {
    xs.push(lo);
    if (Number.isFinite(hi)) xs.push(hi);
    for (const [, y] of fit.line) ys.push(y);
  }
  if (!log) ys.push(0);
  const ax = axis(xs, width, log, false), ay = axis(ys, height, log, true);
  const X = x => left + width * ax.fraction(x), Y = y => top + height * (1 - ay.fraction(y));
  const bottom = top + height, right = left + width;
  const xLabel = log ? 'Diameter D (km)' : projections[field];
  const yLabel = log ? 'N(≥ D)' : '1/D (km⁻¹)';
  const label = `${panel.family.name} · ${yLabel} vs ${xLabel}, ${ranked.length} members`;
  const line = (cls,x,y,xx,yy) => `<path class="${cls}" d="M${x} ${y}L${xx} ${yy}"/>`;
  let svg = `<svg viewBox="0 0 ${w} ${h}" role="img" aria-label="${label}">`;
  for (const tick of ax.ticks) {
    const x = X(tick);
    svg += line('grid', x, top, x, bottom);
    svg += `<text x="${x}" y="${bottom + 17}" text-anchor="middle">${tick}</text>`;
  }
  for (const tick of ay.ticks) {
    const y = Y(tick);
    svg += line('grid', left, y, right, y);
    svg += `<text x="${left - 7}" y="${y + 4}" text-anchor="end">${tick}</text>`;
  }
  svg += line('axis-line', left, top, left, bottom) + line('axis-line', left, bottom, right, bottom);
  svg += `<text class="axis" x="${left + width/2}" y="${h-4}" text-anchor="middle">${xLabel}</text>
    <text class="axis" transform="translate(11 ${top + height/2}) rotate(-90)" text-anchor="middle">${yLabel}</text>`;
  if (log) {
    svg += `<polyline class="series" points="${ranked.map(m => `${X(m.d)},${Y(m.rank)}`).join(' ')}"/>`;
    if (!fit.error) {
      for (const bound of [lo, hi].filter(Number.isFinite)) svg += line('bound', X(bound), top, X(bound), bottom);
    }
  }
  // Only numeric coordinates and indexes enter the SVG, not catalog strings.
  const points = ranked.map((m, j) => {
    const x = X(xs[j]), y = Y(ys[j]);
    svg += `<circle class="point" data-index="${m.index}" cx="${x}" cy="${y}" r="${log ? 3.6 : 4}"/>`;
    return {x, y, m};
  });
  if (log && !fit.error) {
    const ends = fit.line.flatMap(([x, y]) => [X(x), Y(y)]);
    svg += line('fit-under', ...ends) + line('fit', ...ends);
  }
  plot.innerHTML = svg + '</svg>';
  plot.points = points;
}

function start() {
  const $ = id => document.getElementById(id);
  const plots = $('plots');
  let moons = [], panels = [], pinned = null, vMode = location.hash === '#v';
  const windows = new Map();
  const resize = new ResizeObserver(entries => {
    for (const {target} of entries) {
      if (target.isConnected && target.clientWidth !== target.lastWidth) {
        target.lastWidth = target.clientWidth;
        draw(target, target.panel, target.field);
      }
    }
    highlight(pinned);
  });

  function highlight(m) {
    for (const point of plots.querySelectorAll('.active')) point.classList.remove('active');
    if (!m) return;
    for (const point of plots.querySelectorAll(`[data-index="${m.index}"]`)) {
      point.classList.add('active');
      point.parentNode.append(point);
    }
  }

  function describe(m) {
    const provenance = m.diameterSource === 'measured' ? 'measured' : 'estimated';
    return `${m.source} · ${m.subgroup || m.group}\n` +
      `D ${m.d} km (${provenance}) · 1/D ${m.inv.toFixed(3)} km⁻¹\n` +
      `a ${m.a.toFixed(5)} au · e ${m.e.toFixed(4)} · i ${m.i.toFixed(2)}°`;
  }

  function pin(m) {
    pinned = m;
    $('inspect').classList.toggle('pinned', !!m);
    $('moon').value = m ? m.name : '';
    $('detail').textContent = m ? `${m.name} · ` + describe(m).replaceAll('\n', '   /   ') :
      'Select a point to follow a moon across plots. Select a family title to zoom.';
    highlight(m);
  }

  function nearest(event, plot) {
    const bounds = plot.getBoundingClientRect();
    const x = event.clientX - bounds.left, y = event.clientY - bounds.top;
    let distance = event.pointerType === 'touch' ? 20 : 11, best;
    for (const p of plot.points || []) {
      const d = Math.hypot(p.x - x, p.y - y);
      if (d < distance) { distance = d; best = p.m; }
    }
    return best;
  }

  function hideTip() {
    $('tip').hidden = true;
    highlight(pinned);
  }

  function addPlot(parent, panel, field) {
    const plot = document.createElement('div');
    plot.className = 'plot';
    plot.panel = panel;
    plot.field = field;
    plot.onpointermove = event => {
      if (event.pointerType === 'touch') return;
      const m = nearest(event, plot);
      if (!m) return hideTip();
      highlight(m);
      const tip = $('tip');
      $('tipName').textContent = m.name;
      $('tipRank').textContent = `Rank ${m.rank} of ${panel.ranked.length}`;
      $('tipDetails').textContent = describe(m);
      tip.hidden = false;
      const x = event.clientX, y = event.clientY;
      const left = x + tip.offsetWidth + 20 <= innerWidth ? x + 14 : x - tip.offsetWidth - 14;
      const top = y + tip.offsetHeight + 20 <= innerHeight ? y + 14 : y - tip.offsetHeight - 14;
      tip.style.left = `${Math.max(6, left)}px`;
      tip.style.top = `${Math.max(6, top)}px`;
    };
    plot.onpointerleave = hideTip;
    plot.onclick = event => {
      const m = nearest(event, plot);
      pin(m && pinned?.name !== m.name ? m : null);
    };
    parent.append(plot);
    resize.observe(plot);
  }

  function fitControls(card, panel, defaults) {
    const {key, ranked} = panel;
    const form = document.createElement('div');
    form.className = 'fit-controls';
    form.innerHTML = `<span>Fit D (km)</span><input type="number" step="any" min="0" required>
      <span>–</span><input type="number" step="any" min="0" placeholder="∞"><button>Reset</button>`;
    const [min, max] = form.querySelectorAll('input');
    min.setAttribute('aria-label', `${key} minimum diameter (km)`);
    max.setAttribute('aria-label', `${key} maximum diameter (km), blank for infinity`);
    const update = () => {
      const lo = min.valueAsNumber;
      const hi = !max.value && max.validity.valid ? Infinity : max.valueAsNumber;
      const fit = fitWindow(ranked, lo, hi);
      Object.assign(panel, {lo, hi, fit});
      if (lo > 0 && hi > lo) windows.set(key, [lo, hi]);
      const stat = card.querySelector('.stat');
      stat.innerHTML = fit.error ? `<span class="warning">${fit.error}</span>` :
        `q<sub>c</sub> ${fit.q.toFixed(2)} ± ${fit.se.toFixed(2)}`;
      if (fit.n != null) stat.innerHTML += ` <small>n=${fit.n}</small>`;
      const plot = card.querySelector('.plot');
      if (plot) draw(plot, panel, 'd');
      highlight(pinned);
    };
    const set = ([lo, hi]) => {
      min.value = lo;
      max.value = Number.isFinite(hi) ? hi : '';
      update();
    };
    min.oninput = max.oninput = update;
    form.querySelector('button').onclick = () => set(defaults);
    card.append(form);
    set(windows.get(key) || defaults);
  }

  function addPanel(family, ranked, defaults, j) {
    const part = !vMode && family.windows.length > 1 ? (j ? 'small' : 'large') : '';
    const key = family.name + (part ? ` · ${part}` : '');
    const panel = {family, key, ranked};
    panels.push(panel);
    const card = document.createElement('article');
    card.className = 'chart';
    card.style.setProperty('--family', `var(--${family.color})`);
    card.innerHTML = `<div class="chart-head">
      <h2><button class="zoom">${key}</button><small>${ranked.length} ${ranked.length === 1 ? 'moon' : 'moons'}</small></h2>
      <span class="stat"></span></div><div class="graphs"></div>`;
    const button = card.querySelector('.zoom');
    button.title = $('family').value ? 'Show all families' : `Focus on ${family.name}`;
    button.onclick = () => {
      $('family').value = $('family').value ? '' : family.name;
      render();
      $('family').scrollIntoView({block: 'center'});
    };
    const graphs = card.querySelector('.graphs');
    for (const field of vMode ? Object.keys(projections) : ['d']) addPlot(graphs, panel, field);
    if (!vMode) fitControls(card, panel, defaults);
    plots.append(card);
  }

  function render() {
    resize.disconnect();
    plots.replaceChildren();
    panels = [];
    $('tip').hidden = true;
    const family = $('family').value;
    plots.classList.toggle('v', vMode);
    plots.classList.toggle('focus', !!family);
    $('sizes').setAttribute('aria-pressed', !vMode);
    $('orbits').setAttribute('aria-pressed', vMode);
    $('legend').hidden = vMode;
    const sources = [...$('filters').querySelectorAll(':checked')].map(box => box.value);
    const sample = moons.filter(m => sources.includes(m.source) && (!family || member(m, family)));
    $('summary').textContent = `${sample.length} of ${moons.length} family members · Multi-opposition catalog · ` +
      (vMode ? '1,000-year mean elements' : 'Cumulative counts on log scales');
    $('moon').replaceChildren(new Option('Highlight a moon…', ''));
    for (const m of sample.sort((a, b) => a.name.localeCompare(b.name, 'en', {numeric:true}))) {
      $('moon').add(new Option(m.name, m.name));
    }
    for (const f of families) {
      if (family && f.name !== family) continue;
      const ranked = rankSize(sample.filter(m => member(m, f.name)));
      if (!ranked.length) continue;
      if (vMode) addPanel(f, ranked);
      else f.windows.forEach((range, j) => addPanel(f, ranked, range, j));
    }
    pin(sample.find(m => m.name === pinned?.name));
    $('download').disabled = $('moon').disabled = !sample.length;
    if (!sample.length) plots.textContent = 'No matching moons. Select a population or another family.';
    $('hint').textContent = vMode ? 'Numerical means, not formal proper elements. A V-shape alone is not evidence of Yarkovsky drift.' :
      'Edit the fit limits in km. Leave the upper limit blank for no cutoff. Ranks include ties; slopes are descriptive, not corrected for survey biases.';
  }

  function exportCsv() {
    const rows = [['panel','name','population','D_km','diameter_source','rank','inverse_D_km-1',
      'mean_a_au','mean_e','mean_i_jorb_deg','min_km','max_km','in_fit','q_c','formal_se']];
    for (const {key, ranked, lo, hi, fit} of panels) {
      for (const m of ranked) {
        rows.push([key, m.name, m.source, m.d, m.diameterSource, m.rank, m.inv, m.a, m.e, m.i,
          Number.isFinite(lo) ? lo : '', Number.isFinite(hi) ? hi : '',
          fit && !fit.error ? m.d >= lo && m.d <= hi : '', fit?.q, fit?.se]);
      }
    }
    const csv = rows.map(row => row.map(x => `"${String(x ?? '').replaceAll('"','""')}"`).join(',')).join('\r\n');
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([csv], {type:'text/csv'}));
    a.download = vMode ? 'jupiter_v_shapes.csv' : 'jupiter_size_frequency.csv';
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1500);
  }

  for (const f of families) $('family').add(new Option(f.name, f.name));
  for (const source of new Set(Object.values(populations))) {
    const label = document.createElement('label');
    const box = document.createElement('input');
    box.type = 'checkbox';
    box.value = source;
    box.checked = true;
    label.append(box, source);
    $('filters').append(label);
  }
  $('filters').onchange = $('family').onchange = render;
  $('moon').onchange = () => pin(moons.find(m => m.name === $('moon').value));
  $('download').onclick = exportCsv;
  $('orbits').onclick = () => { location.hash = 'v'; };
  $('sizes').onclick = () => { location.hash = 'sizes'; };
  window.onhashchange = () => { vMode = location.hash === '#v'; if (moons.length) render(); };

  async function load(file) {
    try {
      let catalog;
      if (file) catalog = JSON.parse(await file.text());
      else {
        if (location.protocol === 'file:') throw Error('Choose a local catalog to start.');
        const response = await fetch('../catalog/mean_elements_1000yr.json', {cache:'no-cache'});
        if (!response.ok) throw Error(`Catalog unavailable (${response.status}).`);
        catalog = await response.json();
      }
      moons = readCatalog(catalog).map((m, index) => ({...m, index}));
      $('notice').hidden = $('local').hidden = true;
      $('app').hidden = false;
      render();
    } catch (e) {
      $('notice').textContent = e.message;
      $('notice').hidden = $('local').hidden = false;
    }
  }
  $('choose').onchange = event => { if (event.target.files.length) load(event.target.files[0]); };
  load();
}

if (typeof document !== 'undefined') start();
