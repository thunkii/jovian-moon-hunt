"""Exercise the same plot math as the static Jovian family page, without a DOM."""
import shutil
import subprocess
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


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
          assert.ok(!byName('Io') && !byName('Valetudo') && !byName('j4c0161') && !byName('j1c101a'));
          // New candidates and recoveries retain distinct source filters.
          assert.equal(byName('j4c032a').group, 'Himalia');
          assert.equal(byName('j4c032a').source, 'Other candidates');
          assert.equal(byName('jw8120c').source, 'Other candidates');
          assert.equal(byName('JMRDS49').source, 'JMRD');
          assert.equal(byName('JMRD251').source, 'JMRD');
          assert.ok(!byName('EMv11') && !byName('EMv39') && !byName('JMRD206'));
          const counts = {Himalia: 16, Carpo: 3, Ananke: 42, Carme: 105, Pasiphae: 37};
          for (const [name, count] of Object.entries(counts)) {
            assert.equal(group(rows, name).length, count, name);
            assert.equal(cat.moons.filter(m => m.group === name).length, count, name);
          }
          for (const [moon, family] of [['Ananke','Core Ananke'], ['Hermippe','Hermippe'],
                                       ['Euporie','Euporie']]) {
            assert.ok(member(byName(moon), 'Ananke') && member(byName(moon), family));
          }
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
          const extra = {...cat.moons.find(m => m.group === 'Carme'), name:'Test', diameter_km:2.5};
          cat.moons.push(extra);
          cat.n_moons++;
          const carme = data => rankSize(group(data, 'Carme'));
          const fit = data => fitWindow(carme(data), 2.2, 3.5);
          assert.equal(fit(readCatalog(cat)).n, fit(rows).n + 1);
          extra.diameter_km = null;
          assert.throws(() => readCatalog(cat), /Test/);
        """)
