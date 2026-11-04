import gzip
import json
import tempfile
import unittest
from pathlib import Path

from operon_ec_prior import evaluate_v3, jobs_v3, run_cell

TMP_DIR = Path('/home/leechuck/tmp/gspa-v3-agy/operon-ec-margin-v3/tmp')
if not TMP_DIR.parent.exists():
    TMP_DIR = Path('/home/leechuck/tmp')
TMP_DIR.mkdir(parents=True, exist_ok=True)


def view(scores, tops, sha='sha_a', vs_a=None, boosted_labelled=None, neg_scores=None):
    return {
        'protein_scores': scores,
        'ec_top_proteins': tops,
        'output_sha256': sha,
        'vs_a': vs_a or {},
        'negative_scores': neg_scores or {},
        'operon_ec_report': {'boosted_on_labelled_proteins': boosted_labelled or []},
    }


def synthetic_registry() -> dict:
    """Synthetic registry with 7 selection (calibration) and 15 test Price genomes, plus 1 cohort genome."""
    loci = {}
    genomes = {}
    for i in range(1, 8):
        g = f'G_sel_{i:02d}'
        genomes[g] = {'domain': 'bacteria', 'group': 'price', 'split': 'calibration'}
        loci[f'L_sel_fb_{i}'] = {
            'locus_id': f'L_sel_fb_{i}',
            'genome': g,
            'protein_id': f'p_fb_{i}',
            'ec': f'1.1.1.{i}',
            'label_set': 'fb_new',
            'scope': 'heldout_primary',
            'split': 'calibration',
            'domain': 'bacteria',
            'group': 'price',
        }
        loci[f'L_sel_p148_{i}'] = {
            'locus_id': f'L_sel_p148_{i}',
            'genome': g,
            'protein_id': f'p_148_{i}',
            'ec': f'2.1.1.{i}',
            'label_set': 'price148',
            'scope': 'seen',
            'split': 'calibration',
            'domain': 'bacteria',
            'group': 'price',
        }
    for i in range(1, 16):
        g = f'G_test_{i:02d}'
        genomes[g] = {'domain': 'bacteria', 'group': 'price', 'split': 'test'}
        loci[f'L_test_fb_{i}'] = {
            'locus_id': f'L_test_fb_{i}',
            'genome': g,
            'protein_id': f'p_tfb_{i}',
            'ec': f'3.1.1.{i}',
            'label_set': 'fb_new',
            'scope': 'heldout_primary',
            'split': 'test',
            'domain': 'bacteria',
            'group': 'price',
        }
        loci[f'L_test_sp_{i}'] = {
            'locus_id': f'L_test_sp_{i}',
            'genome': g,
            'protein_id': f'p_tsp_{i}',
            'ec': f'4.1.1.{i}',
            'label_set': 'price_swissprot',
            'scope': 'heldout_secondary',
            'split': 'test',
            'domain': 'bacteria',
            'group': 'price',
        }
        loci[f'L_test_p148_{i}'] = {
            'locus_id': f'L_test_p148_{i}',
            'genome': g,
            'protein_id': f'p_t148_{i}',
            'ec': f'5.1.1.{i}',
            'label_set': 'price148',
            'scope': 'seen',
            'split': 'test',
            'domain': 'bacteria',
            'group': 'price',
        }
    genomes['G_cohort_01'] = {'domain': 'bacteria', 'group': 'cohort', 'split': 'train'}
    loci['L_cohort_1'] = {
        'locus_id': 'L_cohort_1',
        'genome': 'G_cohort_01',
        'protein_id': 'p_coh_1',
        'ec': '6.1.1.1',
        'label_set': 'cohort_swissprot',
        'scope': 'development',
        'split': 'train',
        'domain': 'bacteria',
        'group': 'cohort',
    }
    return {'genomes': genomes, 'loci': loci, 'negatives': []}


class ArmV3Test(unittest.TestCase):
    def test_arm_flags_for_finite_margins_and_infinity(self):
        self.assertEqual(len(run_cell.all_arms()), 39)
        self.assertEqual(len(run_cell.all_arms_v2()), 56)

        expected_map = {
            '0.25': '0.25',
            '0.5': '0.5',
            '1': '1.0',
            '2': '2.0',
            '4': '4.0',
            'inf': 'Infinity',
        }
        for tok, flag_val in expected_map.items():
            f, sh = run_cell.arm_flags(f'x_bp5k_1.5_m{tok}')
            self.assertFalse(sh)
            self.assertEqual(
                f,
                [
                    '--operon-ec-prior', '--operon-ec-window', 'bp', '--operon-ec-window-bp', '5000',
                    '--operon-ec-weight', '1.5', '--operon-ec-competition', 'exclusive',
                    '--operon-ec-competition-margin', flag_val,
                ],
            )
            f_sh, sh_sh = run_cell.arm_flags(f'xshuf_bp5k_1.5_m{tok}')
            self.assertTrue(sh_sh)
            self.assertEqual(f_sh[-1], flag_val)

            f_rd, sh_rd = run_cell.arm_flags(f'xrand_bp5k_1.5_m{tok}')
            self.assertFalse(sh_rd)
            self.assertIn(flag_val, f_rd)
            self.assertEqual(f_rd[-2:], ['--operon-ec-anchor-control', 'random'])

        for bad in ('x_bp5k_1.5_m0.1', 'x_bp5k_1.5_m3', 'x_op_1.0_m2', 'x_bp5k_1.5_m'):
            with self.assertRaises(ValueError):
                run_cell.arm_flags(bad)


class JobsV3Test(unittest.TestCase):
    def test_jobs_v3_split_whole_cells_a_first_and_counts(self):
        reg = synthetic_registry()
        with tempfile.TemporaryDirectory(dir=str(TMP_DIR)) as d:
            dp = Path(d)
            reg_p = dp / 'loci.json'
            reg_p.write_text(json.dumps(reg))

            v1_dir = dp / 'v1_jobs'
            v1_dir.mkdir()
            lines_0, lines_1 = [], []
            all_genomes = [f'G_sel_{i:02d}' for i in range(1, 8)] + [f'G_test_{i:02d}' for i in range(1, 16)] + ['G_cohort_01']
            idx = 0
            for g in all_genomes:
                for cs in jobs_v3.CLAIM_SETS:
                    (lines_0 if idx % 2 == 0 else lines_1).append(f'{g}\t{cs}\ta\n')
                    idx += 1
            (v1_dir / 'a_0.tsv').write_text(''.join(lines_0))
            (v1_dir / 'a_1.tsv').write_text(''.join(lines_1))

            sel_out = dp / 'sel_out'
            rc_sel = jobs_v3.main([
                'selection', '--registry', str(reg_p), '--cells-from', str(v1_dir),
                '--nodes', '4', '--out', str(sel_out),
            ])
            self.assertEqual(rc_sel, 0)

            sel_files = sorted(sel_out.glob('sel_*.tsv'))
            self.assertEqual(len(sel_files), 4)
            cell_to_file = {}
            total_sel_tasks = 0
            for sf in sel_files:
                rows = [ln.split('\t') for ln in sf.read_text().splitlines() if ln.strip()]
                total_sel_tasks += len(rows)
                by_cell = {}
                for g, cs, arm in rows:
                    self.assertTrue(g.startswith('G_sel_'))
                    by_cell.setdefault((g, cs), []).append(arm)
                for cell, arms in by_cell.items():
                    self.assertNotIn(cell, cell_to_file)
                    cell_to_file[cell] = sf.name
                    self.assertEqual(arms[0], 'a')
                    self.assertEqual(arms, list(jobs_v3.SELECTION_ARMS))
            self.assertEqual(len(cell_to_file), 49)
            self.assertEqual(total_sel_tasks, 49 * 7)

            # Test mode with finite margin (7 arms per cell)
            choice_finite = dp / 'choice_0.5.json'
            choice_finite.write_text(json.dumps({'margin': '0.5'}))
            test_out = dp / 'test_out'
            rc_test = jobs_v3.main([
                'test', '--registry', str(reg_p), '--cells-from', str(v1_dir),
                '--choice', str(choice_finite), '--nodes', '5', '--out', str(test_out),
            ])
            self.assertEqual(rc_test, 0)
            test_files = sorted(test_out.glob('test_*.tsv'))
            self.assertEqual(len(test_files), 5)
            test_cell_to_file = {}
            total_test_tasks = 0
            for tf in test_files:
                rows = [ln.split('\t') for ln in tf.read_text().splitlines() if ln.strip()]
                total_test_tasks += len(rows)
                by_cell = {}
                for g, cs, arm in rows:
                    self.assertTrue(g.startswith('G_test_'))
                    by_cell.setdefault((g, cs), []).append(arm)
                for cell, arms in by_cell.items():
                    self.assertNotIn(cell, test_cell_to_file)
                    test_cell_to_file[cell] = tf.name
                    self.assertEqual(arms[0], 'a')
                    self.assertEqual(
                        arms,
                        ['a', 'ashuf', 'noopx', 'x_bp5k_1.5_minf', 'x_bp5k_1.5_m0.5', 'xshuf_bp5k_1.5_m0.5', 'xrand_bp5k_1.5_m0.5'],
                    )
            self.assertEqual(len(test_cell_to_file), 105)
            self.assertEqual(total_test_tasks, 105 * 7)

            # Test mode with margin == 'inf' (deduplicated to 6 arms per cell)
            choice_inf = dp / 'choice_inf.json'
            choice_inf.write_text(json.dumps({'margin': 'inf'}))
            test_inf_out = dp / 'test_inf_out'
            rc_inf = jobs_v3.main([
                'test', '--registry', str(reg_p), '--cells-from', str(v1_dir),
                '--choice', str(choice_inf), '--nodes', '3', '--out', str(test_inf_out),
            ])
            self.assertEqual(rc_inf, 0)
            inf_tasks = sum(
                len(tf.read_text().splitlines()) for tf in sorted(test_inf_out.glob('test_*.tsv'))
            )
            self.assertEqual(inf_tasks, 105 * 6)


class PoisonDict(dict):
    def __init__(self, *args, forbidden_genomes=(), **kwargs):
        super().__init__(*args, **kwargs)
        self._forbidden = set(forbidden_genomes)

    def __getitem__(self, key):
        if isinstance(key, tuple) and key[0] in self._forbidden:
            raise AssertionError(f'forbidden test genome accessed: {key}')
        return super().__getitem__(key)


class EvaluateV3Test(unittest.TestCase):
    def _selection_reg_and_cells(self, margin_outcomes: dict[str, tuple[int, int]]):
        """Build a registry and selection cells where each margin m has (improved, harmed) discordant counts."""
        loci = {}
        max_n = max(imp + har for imp, har in margin_outcomes.values())
        max_n = max(max_n, 1)
        for i in range(1, max_n + 1):
            lid = f'L_sel_{i}'
            loci[lid] = {
                'locus_id': lid,
                'genome': 'G_sel_01',
                'protein_id': f'p_{i}',
                'ec': f'1.1.1.{i}',
                'label_set': 'fb_new' if i % 2 == 1 else 'price148',
                'scope': 'heldout_primary',
                'split': 'calibration',
                'domain': 'bacteria',
                'group': 'price',
            }
        loci['L_test_1'] = {
            'locus_id': 'L_test_1',
            'genome': 'G_test_01',
            'protein_id': 'p_test_1',
            'ec': '9.9.9.1',
            'label_set': 'fb_new',
            'scope': 'heldout_primary',
            'split': 'test',
            'domain': 'bacteria',
            'group': 'price',
        }
        reg = {'loci': loci, 'negatives': []}

        # In baseline 'a', all selection proteins have score 0.55 (call=1, top1=1, gene_for_ec=1).
        # To improve a locus in arm(m), baseline must start below 0.5 and arm(m) >= 0.5;
        # to harm a locus in arm(m), baseline starts >= 0.5 and arm(m) drops below 0.5.
        # So let's make baseline: first `max_n` proteins have 2.2.2.i at 0.6 so protein_top1=0, call=0 (score 0.4),
        # EXCEPT we can simply set per-locus baseline score to 0.4 for improved slots and 0.6 for harmed slots!
        # Even simpler: give every locus i baseline score 0.4 (call=0) AND a rival protein r_i at 0.5 (so gene_for_ec=0).
        # Then:
        # - unchanged: p_i stays 0.4, r_i stays 0.5
        # - improved: p_i rises to 0.8 (gains call, protein_top1, gene_for_ec)
        # - harmed: p_i stays 0.4, but wait: to lose an indicator from baseline, p_i needs an indicator in baseline!
        # Let's give every locus i in baseline: p_i has score 0.4 (call=0) and is unique top for 1.1.1.i (gene_for_ec=1, protein_top1=1):
        # - unchanged: p_i = 0.4, top = [[p_i, 0.4]]
        # - improved: p_i = 0.7, top = [[p_i, 0.7]] (gains call, loses nothing -> improved!)
        # - harmed: p_i = 0.4, top = [[r_i, 0.8], [p_i, 0.4]] (loses gene_for_ec -> harmed!)
        base_ps = {f'p_{i}': {f'1.1.1.{i}': 0.4} for i in range(1, max_n + 1)}
        base_top = {f'1.1.1.{i}': [[f'p_{i}', 0.4]] for i in range(1, max_n + 1)}
        arms = {'a': view(base_ps, base_top)}

        for m, (imp, har) in margin_outcomes.items():
            ps = {}
            top = {}
            for i in range(1, max_n + 1):
                ec = f'1.1.1.{i}'
                if i <= imp:
                    ps[f'p_{i}'] = {ec: 0.7}
                    top[ec] = [[f'p_{i}', 0.7]]
                elif i <= imp + har:
                    ps[f'p_{i}'] = {ec: 0.4}
                    top[ec] = [[f'r_{i}', 0.8], [f'p_{i}', 0.4]]
                else:
                    ps[f'p_{i}'] = {ec: 0.4}
                    top[ec] = [[f'p_{i}', 0.4]]
            arms[evaluate_v3.arm(m)] = view(ps, top, sha=f'sha_{m}')

        cells = PoisonDict(
            {('G_sel_01', 'diamond'): arms, ('G_test_01', 'diamond'): 'POISON'},
            forbidden_genomes={'G_test_01'},
        )
        return reg, cells

    def test_choose_rule_and_never_reads_test_cells(self):
        # inf has 4 improved, 1 harmed -> harm_rate = 0.2, net = 3
        # 0.25 has 10 improved, 3 harmed -> harm_rate = 3/13 = 0.2307 > 0.2 (ineligible despite net = 7)
        # 0.5 has 8 improved, 2 harmed -> harm_rate = 0.2 <= 0.2, net = 6 (eligible)
        # 1 has 6 improved, 0 harmed -> harm_rate = 0.0 <= 0.2, net = 6 (eligible; ties 0.5 on net -> larger margin '1' wins)
        # 2 has 5 improved, 1 harmed -> harm_rate = 1/6 <= 0.2, net = 4 (eligible)
        # 4 has 5 improved, 1 harmed -> harm_rate = 1/6 <= 0.2, net = 4 (eligible)
        reg, cells = self._selection_reg_and_cells({
            '0.25': (10, 3),
            '0.5': (8, 2),
            '1': (6, 0),
            '2': (5, 1),
            '4': (5, 1),
            'inf': (4, 1),
        })
        ch = evaluate_v3.choose(cells, reg)
        self.assertEqual(ch['margin'], '1')
        self.assertEqual(ch['arm'], 'x_bp5k_1.5_m1')
        by_m = {r['margin']: r for r in ch['table']}
        self.assertFalse(by_m['0.25']['eligible'])
        self.assertTrue(by_m['0.5']['eligible'])
        self.assertTrue(by_m['1']['eligible'])
        self.assertTrue(by_m['inf']['eligible'])

        # Check inf always eligible and tie -> inf when net ties with inf
        reg2, cells2 = self._selection_reg_and_cells({
            '0.25': (2, 1),
            '0.5': (2, 1),
            '1': (2, 1),
            '2': (3, 0),
            '4': (3, 0),
            'inf': (3, 0),
        })
        ch2 = evaluate_v3.choose(cells2, reg2)
        self.assertEqual(ch2['margin'], 'inf')

        # Also test via CLI with a poison non-JSON file inside G_test_01 on disk
        with tempfile.TemporaryDirectory(dir=str(TMP_DIR)) as d:
            dp = Path(d)
            cells_dir = dp / 'cells'
            sel_dir = cells_dir / 'G_sel_01' / 'diamond'
            sel_dir.mkdir(parents=True)
            for arm_name, data in cells[('G_sel_01', 'diamond')].items():
                (sel_dir / f'{arm_name}.retained.json').write_text(json.dumps(data))
            test_dir = cells_dir / 'G_test_01' / 'diamond'
            test_dir.mkdir(parents=True)
            (test_dir / 'a.retained.json').write_text('NOT VALID JSON - MUST NEVER BE READ BY CHOOSE')

            reg_p = dp / 'reg.json'
            reg_p.write_text(json.dumps(reg))
            out_dir = dp / 'out'
            rc = evaluate_v3.main([
                '--mode', 'choose', '--cells', str(cells_dir), '--registry', str(reg_p), '--out', str(out_dir),
            ])
            self.assertEqual(rc, 0)
            written = json.loads((out_dir / 'parameter_choice_v3.json').read_text())
            self.assertEqual(written['margin'], '1')
            self.assertEqual(written['rule'], evaluate_v3.SELECTION_RULE)
            self.assertTrue((out_dir / 'tables.md').is_file())

    def test_test_mode_refuses_without_choice(self):
        with tempfile.TemporaryDirectory(dir=str(TMP_DIR)) as d:
            dp = Path(d)
            reg_p = dp / 'reg.json'
            reg_p.write_text(json.dumps({'loci': {}, 'negatives': []}))
            rc = evaluate_v3.main([
                '--mode', 'test', '--cells', str(dp), '--registry', str(reg_p), '--out', str(dp / 'out'),
            ])
            self.assertEqual(rc, 2)

    def _build_test_fixture(self, margin: str = '1', unconfirmed: int = 0, fail_control: bool = False):
        # 6 test genomes, 1 fb_new locus per genome -> 6 improved, 0 harmed -> p_improve = 1/64 = 0.015625 <= 0.05
        loci = {}
        for i in range(1, 7):
            g = f'G_test_{i:02d}'
            loci[f'L_fb_{i}'] = {
                'locus_id': f'L_fb_{i}',
                'genome': g,
                'protein_id': f'p_{i}',
                'ec': f'1.1.1.{i}',
                'label_set': 'fb_new',
                'scope': 'heldout_primary',
                'split': 'test',
                'domain': 'bacteria',
                'group': 'price',
            }
        loci['L_sp_1'] = {
            'locus_id': 'L_sp_1',
            'genome': 'G_test_01',
            'protein_id': 'p_sp_1',
            'ec': '2.2.2.1',
            'label_set': 'price_swissprot',
            'scope': 'heldout_secondary',
            'split': 'test',
            'domain': 'bacteria',
            'group': 'price',
        }
        loci['L_148_1'] = {
            'locus_id': 'L_148_1',
            'genome': 'G_test_01',
            'protein_id': 'p_148_1',
            'ec': '3.3.3.1',
            'label_set': 'price148',
            'scope': 'seen',
            'split': 'test',
            'domain': 'bacteria',
            'group': 'price',
        }
        reg = {'loci': loci, 'negatives': []}

        cells = {}
        for i in range(1, 7):
            g = f'G_test_{i:02d}'
            ec = f'1.1.1.{i}'
            base_ps = {f'p_{i}': {ec: 0.3}, 'p_sp_1': {'2.2.2.1': 0.7}, 'p_148_1': {'3.3.3.1': 0.7}}
            base_top = {ec: [[f'p_{i}', 0.3]], '2.2.2.1': [['p_sp_1', 0.7]], '3.3.3.1': [['p_148_1', 0.7]]}
            imp_ps = {f'p_{i}': {ec: 0.8}, 'p_sp_1': {'2.2.2.1': 0.7}, 'p_148_1': {'3.3.3.1': 0.7}}
            imp_top = {ec: [[f'p_{i}', 0.8]], '2.2.2.1': [['p_sp_1', 0.7]], '3.3.3.1': [['p_148_1', 0.7]]}

            v_a = view(base_ps, base_top, sha=f'sha_a_{i}')
            v_noop = view(base_ps, base_top, sha=f'sha_DIFF_{i}' if (fail_control and i == 1) else f'sha_a_{i}')
            unconf = [[f'p_{i}', f'9.9.9.{u}', 0.6] for u in range(unconfirmed)] if i == 1 else []
            v_star = view(
                imp_ps, imp_top, sha=f'sha_star_{i}',
                vs_a={'changed_scores': 1, 'new_calls': 1, 'unconfirmed_new_calls_on_labelled_proteins': unconf},
            )
            # For inf: when margin != 'inf', let inf stay at baseline so T2 (inf -> m*) also has 6 improved, 0 harmed!
            v_inf = v_star if margin == 'inf' else view(base_ps, base_top, sha=f'sha_inf_{i}')

            arm_map = {
                'a': v_a,
                'ashuf': v_a,
                'noopx': v_noop,
                'x_bp5k_1.5_minf': v_inf,
                f'x_bp5k_1.5_m{margin}': v_star,
                f'xshuf_bp5k_1.5_m{margin}': v_a,
                f'xrand_bp5k_1.5_m{margin}': v_a,
            }
            cells[(g, 'diamond')] = arm_map
        return reg, cells, {'margin': margin}

    def test_t2_not_applicable_when_margin_is_inf_and_decision_cases(self):
        # 1. m* = inf -> T2 not applicable, t2_better_than_inf False, decision default on
        reg_inf, cells_inf, ch_inf = self._build_test_fixture(margin='inf', unconfirmed=0, fail_control=False)
        sum_inf, _, _ = evaluate_v3.evaluate_test(cells_inf, reg_inf, ch_inf)
        self.assertEqual(sum_inf['contrasts']['T2']['verdict'], 'not applicable')
        self.assertFalse(sum_inf['contrasts']['T2']['applicable'])
        self.assertFalse(sum_inf['t2_better_than_inf'])
        self.assertTrue(sum_inf['controls_pass'])
        self.assertEqual(sum_inf['decision'], evaluate_v3.DECISION_DEFAULT_ON)

        # 2. m* = '1', unconfirmed = 0 -> default on, T2 systematic improvement -> t2_better_than_inf True
        reg1, cells1, ch1 = self._build_test_fixture(margin='1', unconfirmed=0, fail_control=False)
        sum1, _, _ = evaluate_v3.evaluate_test(cells1, reg1, ch1)
        self.assertEqual(sum1['contrasts']['T1']['verdict'], 'systematic improvement')
        self.assertEqual(sum1['contrasts']['T2']['verdict'], 'systematic improvement')
        self.assertTrue(sum1['t2_better_than_inf'])
        self.assertTrue(sum1['controls_pass'])
        self.assertEqual(sum1['decision'], evaluate_v3.DECISION_DEFAULT_ON)

        # 3. unconfirmed (10) > T1 fb_test net (6) -> switch
        reg2, cells2, ch2 = self._build_test_fixture(margin='1', unconfirmed=10, fail_control=False)
        with tempfile.TemporaryDirectory(dir=str(TMP_DIR)) as d:
            dp = Path(d)
            cells_dir = dp / 'cells'
            for (g, cs), arms in cells2.items():
                cdir = cells_dir / g / cs
                cdir.mkdir(parents=True, exist_ok=True)
                for arm_name, data in arms.items():
                    (cdir / f'{arm_name}.retained.json').write_text(json.dumps(data))
            reg_p = dp / 'reg.json'
            reg_p.write_text(json.dumps(reg2))
            ch_p = dp / 'choice.json'
            ch_p.write_text(json.dumps(ch2))
            out_dir = dp / 'out'
            rc = evaluate_v3.main([
                '--mode', 'test', '--cells', str(cells_dir), '--registry', str(reg_p),
                '--choice', str(ch_p), '--out', str(out_dir),
            ])
            self.assertEqual(rc, 0)
            sum2 = json.loads((out_dir / 'summary.json').read_text())
            self.assertEqual(sum2['decision'], evaluate_v3.DECISION_SWITCH)
            self.assertTrue((out_dir / 'outcomes.tsv.gz').is_file())
            self.assertTrue((out_dir / 'tables.md').is_file())
            with gzip.open(out_dir / 'outcomes.tsv.gz', 'rt') as gz:
                tsv_lines = gz.read().splitlines()
            self.assertGreater(len(tsv_lines), 1)

        # 4. controls fail -> not kept
        reg3, cells3, ch3 = self._build_test_fixture(margin='1', unconfirmed=0, fail_control=True)
        sum3, _, _ = evaluate_v3.evaluate_test(cells3, reg3, ch3)
        self.assertFalse(sum3['controls_pass'])
        self.assertEqual(sum3['decision'], evaluate_v3.DECISION_NOT_KEPT)


class ReproV3Test(unittest.TestCase):
    def _write_cell(self, root: Path, genome: str, cs: str, arm_shas: dict[str, str]):
        cdir = root / genome / cs
        cdir.mkdir(parents=True, exist_ok=True)
        for arm_name, s in arm_shas.items():
            (cdir / f'{arm_name}.retained.json').write_text(json.dumps({'output_sha256': s}))

    def test_repro_exit_codes(self):
        with tempfile.TemporaryDirectory(dir=str(TMP_DIR)) as d:
            dp = Path(d)
            v2 = dp / 'v2'
            v3 = dp / 'v3'
            shas = {a: f'sha_{a}' for a in evaluate_v3.REPRO_ARMS}
            self._write_cell(v2, 'G1', 'diamond', shas)
            self._write_cell(v2, 'G2', 'diamond', shas)
            # v3 has G1 with a subset of shared arms matching, and G2 missing -> ok (exit 0)
            self._write_cell(v3, 'G1', 'diamond', {'a': 'sha_a', 'x_bp5k_1.5_m1': 'sha_x_bp5k_1.5_m1'})

            out_ok = dp / 'out_ok'
            rc_ok = evaluate_v3.main([
                '--mode', 'repro', '--cells', str(v3), '--v2-cells', str(v2), '--out', str(out_ok),
            ])
            self.assertEqual(rc_ok, 0)
            rep_ok = json.loads((out_ok / 'repro.json').read_text())
            self.assertTrue(rep_ok['ok'])
            self.assertEqual(rep_ok['totals']['equal'], 2)
            self.assertEqual(rep_ok['totals']['differ'], 0)

            # Now introduce a differing hash on G2 -> exit 1
            self._write_cell(v3, 'G2', 'diamond', {'a': 'sha_DIFFERENT'})
            out_bad = dp / 'out_bad'
            rc_bad = evaluate_v3.main([
                '--mode', 'repro', '--cells', str(v3), '--v2-cells', str(v2), '--out', str(out_bad),
            ])
            self.assertEqual(rc_bad, 1)
            rep_bad = json.loads((out_bad / 'repro.json').read_text())
            self.assertFalse(rep_bad['ok'])
            self.assertEqual(rep_bad['arms']['a']['differ'], 1)


if __name__ == '__main__':
    unittest.main()
