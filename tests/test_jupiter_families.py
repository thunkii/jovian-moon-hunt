"""Check Jovian family assignments and the static family plots without a DOM."""
import json
import shutil
import subprocess
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


class JupiterFamilyClassificationTest(unittest.TestCase):
    def test_carpo_refits(self):
        from jovian_moons.dynamics import classify_group

        master = json.loads((ROOT / "catalog/multi_opp_moons_catalog.json").read_text())
        rows = {m["name"]: m for m in master["moons"]}
        for name in ("Carpo", "S/2018 J 4", "JMRD210", "Valetudo", "j4c0161", "j1c101a", "Themisto"):
            m = rows[name]
            expected = "Other Prograde" if name == "Themisto" else "Carpo"
            self.assertEqual(classify_group(m["a_mkm"], m["e"], m["i_deg"], name), expected, name)
        # Valetudo's assignment does not expand the cut for unknown objects.
        self.assertEqual(classify_group(18.8, 0.2, 35.2), "Other Prograde")


@unittest.skipUnless(shutil.which("node"), "Node.js required to exercise the plot calculations")
class JupiterFamilyPlotsTest(unittest.TestCase):
    def check_js(self, checks):
        source = (ROOT / "viz/jupiter_families.js").read_text(encoding="utf-8")
        result = subprocess.run(
            ["node"], cwd=ROOT, text=True, capture_output=True,
            input=source + "\nconst assert = require('node:assert/strict');\n" + checks,
        )
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_reference_rank_convention(self):
        self.check_js("""
          const sample = ds => rankSize(ds.map((d, i) => ({name: String(i), d})));
          // Carpo in the reference: rounded diameters tie, but ranks do not.
          const ranked = sample([2.65, 3.65, 2.65]);
          assert.deepEqual(ranked.map(m => [m.d, m.rank]), [[3.65, 1], [2.65, 2], [2.65, 3]]);
          const fit = fitWindow(ranked, 1.5, Infinity);
          assert.equal(fit.q.toFixed(2), '2.80');
          assert.equal(fit.se.toFixed(2), '1.10');
          // The cut retains full-family ranks 2, 3 and 4 at both inclusive endpoints.
          const exact = fitWindow(sample([12, 6, 4, 3, 1]), 3, 6);
          assert.equal(exact.n, 3);
          assert.ok(Math.abs(exact.q - 1) < 1e-12 && exact.se < 1e-12);
          assert.ok(fitWindow(ranked, 2, 3).error);
          assert.ok(fitWindow(ranked, 0, 2).error);
          assert.ok(fitWindow(ranked, 3, 2).error);
          assert.ok(fitWindow(sample([2, 2, 2]), 1, 5).error);
        """)

    def test_catalog_mapping_and_updates(self):
        self.check_js("""
          const cat = require('./catalog/mean_elements_1000yr.json');
          const rows = readCatalog(cat);
          const group = (data, name) => data.filter(m => member(m, name));
          const byName = name => rows.find(m => m.name === name);
          assert.ok(!byName('Io') && !byName('Themisto'));
          for (const name of ['Carpo', 'S/2018 J 4', 'Valetudo', 'JMRD210']) {
            assert.ok(member(byName(name), 'Carpo'), name);
          }
          // Unclassified progrades stay off the plots, including external candidates.
          for (const m of cat.moons.filter(m => m.group === 'Other Prograde')) {
            assert.ok(!byName(m.name));
          }
          const master = require('./catalog/multi_opp_moons_catalog.json');
          const examples = {j4c0161:'Carpo', j1c101a:'Carpo', j4c032a:'Himalia', jw8120c:'Carme'};
          for (const [name, original] of Object.entries(examples)) {
            const moon = master.moons.find(m => m.name === name);
            const updates = moon.external_updates || [];
            const family = updates.reduce((prev, r) => r.group || prev, original);
            assert.equal(moon.group, family);
            assert.equal(cat.moons.find(m => m.name === name).group, family);
          }
          // New candidates and recoveries retain distinct source filters.
          assert.equal(byName('JMRDS49').source, 'JMRD');
          assert.equal(byName('JMRD251').source, 'JMRD');
          assert.ok(!byName('EMv11') && !byName('EMv39') && !byName('JMRD206'));
          const fixed = {Himalia: 13, Carpo: 4, Ananke: 34, Carme: 64, Pasiphae: 25};
          const names = moons => moons.map(m => m.name).sort();
          for (const [name, count] of Object.entries(fixed)) {
            const plotted = group(rows, name);
            const catalog = cat.moons.filter(m => m.group === name);
            assert.equal(plotted.filter(m => m.source !== 'Other candidates').length, count, name);
            assert.deepEqual(names(plotted), names(catalog), name);
            assert.deepEqual(names(plotted.filter(m => m.source === 'Other candidates')),
                             names(catalog.filter(m => m.source.startsWith('extra_unpublished'))), name);
          }
          for (const [moon, family] of [['Ananke','Core Ananke'], ['Hermippe','Hermippe'],
                                       ['Euporie','Euporie']]) {
            assert.ok(member(byName(moon), 'Ananke') && member(byName(moon), family));
          }
          const iocaste = group(rows, 'Iocaste');
          assert.deepEqual(names(iocaste.filter(m => m.source !== 'Other candidates')),
                           ['Iocaste', 'JMRD251', 'JMRD263']);
          assert.ok(iocaste.every(m => member(m, 'Ananke') && !member(m, 'Core Ananke')));
          const window = families.find(f => f.name === 'Iocaste').windows[0];
          assert.ok(!fitWindow(rankSize(iocaste), ...window).error);
          assert.ok(!member(byName('Helike'), 'Euporie'));
          // Subgroup membership comes from the catalog, not an inclination cut.
          assert.ok(!member({...byName('Euporie'), subgroup: null}, 'Euporie'));
          assert.ok(member({...byName('JMRD301'), i: 146.5}, 'Euporie'));
          for (const m of rows) {
            const source = cat.moons.find(r => r.name === m.name);
            assert.ok(Math.abs(m.a * 149.5978707 - source.a_mean_mkm) < 1e-10);
            assert.equal(m.i, source.i_jorb_mean_deg);
            assert.equal(m.e, source.e_mean);
            assert.equal(m.inv, 1 / source.diameter_km);
          }
          const extra = {...cat.moons.find(m => m.group === 'Carme'), name:'Test moon', diameter_km:2.5};
          cat.moons.push(extra);
          cat.n_moons++;
          const carme = data => rankSize(group(data, 'Carme'));
          const fit = data => fitWindow(carme(data), 2.2, 3.5);
          assert.equal(fit(readCatalog(cat)).n, fit(rows).n + 1);
          extra.diameter_km = null;
          assert.throws(() => readCatalog(cat), /Test/);
        """)
