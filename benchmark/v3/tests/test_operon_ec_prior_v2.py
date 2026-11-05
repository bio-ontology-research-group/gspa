import gzip
import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from operon_ec_prior import evaluate_v2, jobs_v2, run_cell

TMP_DIR = Path('/home/leechuck/tmp/gspa-v3-agy/operon-ec-competition-bench/tmp')
if not TMP_DIR.parent.exists():
    TMP_DIR = Path('/home/leechuck/tmp')
TMP_DIR.mkdir(parents=True, exist_ok=True)


def view(scores, tops, sha='sha_a', vs_a=None, boosted_labelled=None):
    return {
        'protein_scores': scores,
        'ec_top_proteins': tops,
        'output_sha256': sha,
        'vs_a': vs_a or {},
        'operon_ec_report': {'boosted_on_labelled_proteins': boosted_labelled or []},
    }


class ArmV2Test(unittest.TestCase):
    def test_arm_flags_and_all_arms_v2(self):
        self.assertEqual(len(run_cell.all_arms()), 39)
        arms_v2 = run_cell.all_arms_v2()
        self.assertEqual(len(arms_v2), 56)
        self.assertEqual(
            arms_v2[:8],
            ['a', 'ashuf', 'noop', 'noopx', 'noopr', 'b_bp5k_1.5', 'bshuf_bp5k_1.5', 'brand_bp5k_1.5'],
        )
        self.assertEqual(arms_v2[8], 'x_op_1.0_m1')
        self.assertEqual(arms_v2[15], 'x_bp5k_1.5_minf')
        self.assertEqual(arms_v2[16], 'r_op_1.0_m1')
        self.assertEqual(arms_v2[24], 'xshuf_op_1.0_m1')
        self.assertEqual(arms_v2[32], 'rshuf_op_1.0_m1')
        self.assertEqual(arms_v2[40], 'xrand_op_1.0_m1')
        self.assertEqual(arms_v2[48], 'rrand_op_1.0_m1')

        f, sh = run_cell.arm_flags('x_bp5k_1.5_m1')
        self.assertFalse(sh)
        self.assertEqual(
            f,
            [
                '--operon-ec-prior', '--operon-ec-window', 'bp', '--operon-ec-window-bp', '5000',
                '--operon-ec-weight', '1.5', '--operon-ec-competition', 'exclusive',
                '--operon-ec-competition-margin', '1.0',
            ],
        )

        f, sh = run_cell.arm_flags('r_op_1.0_minf')
        self.assertFalse(sh)
        self.assertEqual(
            f,
            [
                '--operon-ec-prior', '--operon-ec-window', 'operon',
                '--operon-ec-weight', '1.0', '--operon-ec-competition', 'relative',
                '--operon-ec-competition-margin', 'Infinity',
            ],
        )

        f, sh = run_cell.arm_flags('xshuf_g3_0.5_m1')
        self.assertTrue(sh)
        self.assertIn('exclusive', f)
        self.assertIn('genes', f)

        f, sh = run_cell.arm_flags('rrand_bp5k_1.5_minf')
        self.assertFalse(sh)
        self.assertIn('relative', f)
        self.assertIn('Infinity', f)
        self.assertEqual(f[-2:], ['--operon-ec-anchor-control', 'random'])

        f, sh = run_cell.arm_flags('noopx')
        self.assertFalse(sh)
        self.assertEqual(
            f,
            [
                '--operon-ec-prior', '--operon-ec-weight', '0',
                '--operon-ec-competition', 'exclusive', '--operon-ec-competition-margin', '1.0',
            ],
        )

        f, sh = run_cell.arm_flags('noopr')
        self.assertFalse(sh)
        self.assertEqual(
            f,
            [
                '--operon-ec-prior', '--operon-ec-weight', '0',
                '--operon-ec-competition', 'relative', '--operon-ec-competition-margin', '1.0',
            ],
        )

        for arm in arms_v2:
            run_cell.arm_flags(arm)

        for bad in ('x_op_1.0', 'x_op_1.0_m2', 'z_op_1.0_m1', 'noopz'):
            with self.assertRaises(ValueError):
                run_cell.arm_flags(bad)

    def test_main_runs_arm_a_first(self):
        with tempfile.TemporaryDirectory(dir=str(TMP_DIR)) as d:
            dp = Path(d)
            tasks_tsv = dp / 'tasks.tsv'
            tasks_tsv.write_text('G1\tdiamond\tnoop\nG1\tdiamond\ta\nG2\tdiamond\tx_op_1.0_m1\nG2\tdiamond\ta\n')
            reg_json = dp / 'reg.json'
            reg_json.write_text(json.dumps({'label_universe': {}, 'negatives': []}))
            cs_json = dp / 'cs.json'
            cs_json.write_text(json.dumps({
                'by_key': {
                    'diamond:G1': {'published_claims': 100},
                    'diamond:G2': {'published_claims': 100},
                }
            }))
            jar = dp / 'fake.jar'
            jar.write_bytes(b'jar')
            order = []

            def fake_run_task(t, _args):
                order.append(t['arm'])
                return {'task': t, 'status': 'ok'}

            with mock.patch.object(run_cell, 'run_task', side_effect=fake_run_task):
                rc = run_cell.main([
                    '--tasks', str(tasks_tsv), '--registry', str(reg_json), '--claim-sets', str(cs_json),
                    '--observations', d, '--shuffled-dir', d, '--jar', str(jar), '--reference', d,
                    '--reaction-graph', d, '--reaction-aliases', d, '--out', d, '--baseline-dir', d,
                    '--work', d, '--mem-budget-g', '16', '--alloc-small-g', '16',
                ])
            self.assertEqual(rc, 0)
            self.assertEqual(order[:2], ['a', 'a'])
            self.assertEqual(set(order[2:]), {'noop', 'x_op_1.0_m1'})


class JobsV2Test(unittest.TestCase):
    def test_jobs_v2_coverage_dryrun_and_determinism(self):
        with tempfile.TemporaryDirectory(dir=str(TMP_DIR)) as d:
            dp = Path(d)
            v1_dir = dp / 'v1'
            v1_dir.mkdir()
            (v1_dir / 'a_0.tsv').write_text('G2\tdiamond\ta\nG1\tclean\ta\nG3\tdiamond\ta\n')
            (v1_dir / 'a_1.tsv').write_text('G1\tdiamond\ta\nG2\tclean\ta\n')

            out1 = dp / 'out1'
            out2 = dp / 'out2'
            rc1 = jobs_v2.main([
                '--cells-from', str(v1_dir), '--nodes', '3',
                '--dryrun-cell', 'G2:clean', '--out', str(out1),
            ])
            rc2 = jobs_v2.main([
                '--cells-from', str(v1_dir), '--nodes', '3',
                '--dryrun-cell', 'G2:clean', '--out', str(out2),
            ])
            self.assertEqual(rc1, 0)
            self.assertEqual(rc2, 0)

            expected_cells = [
                ('G1', 'clean'), ('G2', 'clean'),
                ('G1', 'diamond'), ('G2', 'diamond'), ('G3', 'diamond'),
            ]
            a_tasks = []
            for i in range(4):
                lines = (out1 / f'a_{i}.tsv').read_text().splitlines()
                for ln in lines:
                    g, cs, arm = ln.split('\t')
                    self.assertEqual(arm, 'a')
                    a_tasks.append((g, cs))
            self.assertEqual(sorted(a_tasks), sorted(expected_cells))
            self.assertEqual(
                (out1 / 'a_0.tsv').read_text().splitlines(),
                ['G1\tclean\ta', 'G3\tdiamond\ta'],
            )

            non_a = [arm for arm in run_cell.all_arms_v2() if arm != 'a']
            self.assertEqual(len(non_a), 55)
            p2_seen = []
            for i in range(3):
                p = out1 / f'p2_{i:02d}.tsv'
                self.assertEqual(p.read_text(), (out2 / f'p2_{i:02d}.tsv').read_text())
                for ln in p.read_text().splitlines():
                    g, cs, arm = ln.split('\t')
                    p2_seen.append((g, cs, arm))
            self.assertEqual(len(p2_seen), len(expected_cells) * 55)
            self.assertEqual(set(p2_seen), {(g, cs, arm) for g, cs in expected_cells for arm in non_a})

            self.assertEqual((out1 / 'dryrun_a.tsv').read_text(), 'G2\tclean\ta\n')
            dry_lines = (out1 / 'dryrun.tsv').read_text().splitlines()
            self.assertEqual(dry_lines[0], 'G2\tclean\ta')
            self.assertEqual([ln.split('\t')[2] for ln in dry_lines[1:]], list(jobs_v2.DRYRUN_ARMS))


class EvaluateV2Test(unittest.TestCase):
    def _base_reg(self):
        loci = {
            'L_dev': dict(
                locus_id='L_dev', genome='G_dev', protein_id='p_dev', ec='1.1.1.1',
                label_set='cohort_swissprot', scope='development', split='train', domain='bacteria', group='cohort',
            ),
            'L_seen': dict(
                locus_id='L_seen', genome='G_held', protein_id='p_seen', ec='2.2.2.2',
                label_set='price148', scope='seen', split='test', domain='bacteria', group='price',
            ),
        }
        return {'loci': loci, 'negatives': []}

    def test_choose_tie_break_and_fallback_per_fam(self):
        reg = self._base_reg()
        dev_base = view({'p_dev': {'1.1.1.1': 0.4}}, {'1.1.1.1': [['p_dev', 0.4]]})
        dev_imp = view({'p_dev': {'1.1.1.1': 0.7}}, {'1.1.1.1': [['p_dev', 0.7]]})
        seen_base = view({'p_seen': {'2.2.2.2': 0.3}}, {'2.2.2.2': [['p_seen', 0.3]]})
        seen_imp = view({'p_seen': {'2.2.2.2': 0.8}}, {'2.2.2.2': [['p_seen', 0.8]]})

        dev_arms = {'a': dev_base}
        held_arms = {'a': seen_base}
        for fam in ('x', 'r'):
            for w in evaluate_v2.WINDOW_ORDER:
                for k in evaluate_v2.WEIGHT_ORDER:
                    for m in evaluate_v2.MARGIN_ORDER:
                        arm = f'{fam}_{w}_{k}_m{m}'
                        # For x: tie on development between (op, 1.5, inf), (bp5k, 1.0, inf), (op, 1.0, inf), (op, 1.0, 1)
                        if fam == 'x' and (w, k, m) in (('op', '1.5', 'inf'), ('bp5k', '1.0', '1'), ('op', '1.0', 'inf'), ('op', '1.0', '1')):
                            dev_arms[arm] = dev_imp
                        else:
                            dev_arms[arm] = dev_base
                        # For r: development is all-zero; seen improves only on (bp5k, 1.5, inf) and (bp5k, 1.5, 1)
                        if fam == 'r' and (w, k) == ('bp5k', '1.5'):
                            held_arms[arm] = seen_imp
                        else:
                            held_arms[arm] = seen_base

        cells = {('G_dev', 'diamond'): dev_arms, ('G_held', 'diamond'): held_arms}
        ch = evaluate_v2.choose(cells, reg)
        self.assertEqual(ch['x']['basis'], 'development')
        self.assertEqual((ch['x']['window'], ch['x']['weight'], ch['x']['margin']), ('op', '1.0', '1'))
        self.assertEqual(ch['r']['basis'], 'seen_price148_fallback')
        self.assertEqual((ch['r']['window'], ch['r']['weight'], ch['r']['margin']), ('bp5k', '1.5', '1'))

    def test_heldout_refuses_without_choice(self):
        with tempfile.TemporaryDirectory(dir=str(TMP_DIR)) as d:
            dp = Path(d)
            reg_p = dp / 'reg.json'
            reg_p.write_text(json.dumps({'loci': {}, 'negatives': []}))
            rc = evaluate_v2.main([
                '--mode', 'heldout', '--cells', str(dp), '--registry', str(reg_p), '--out', str(dp / 'out'),
            ])
            self.assertEqual(rc, 2)

    def test_heldout_harm_forms_decisions_and_alpha(self):
        # 6 improved loci + 1 harmed locus that lost gene-for-EC:
        # k=6, n=7 -> sign_test_one_sided_p(6, 7) = 8 / 128 = 0.0625 (> 0.05 and > 0.025!)
        # Wait: let's check n=8, k=7 -> (8 + 1) / 256 = 9/256 = 0.03515625 (<= 0.05, but > 0.025!)
        # And n=9, k=8 -> (9 + 1) / 512 = 10/512 = 0.01953125 (<= 0.025!).
        loci = {}
        for i in range(1, 9):
            lid = f'L_imp_{i}'
            loci[lid] = dict(
                locus_id=lid, genome=f'G{i}', protein_id=f'p{i}', ec=f'1.1.1.{i}',
                label_set='fb_new', scope='heldout_primary', split='test', domain='bacteria', group='price',
            )
        # 1 harmed locus that loses gene-for-EC (rival protein p_rival overtakes p_harm for 1.1.1.99)
        loci['L_harm'] = dict(
            locus_id='L_harm', genome='G1', protein_id='p_harm', ec='1.1.1.99',
            label_set='fb_new', scope='heldout_primary', split='test', domain='bacteria', group='price',
        )
        reg = {'loci': loci, 'negatives': []}

        ch = {
            'schema': evaluate_v2.SCHEMA + '/choice',
            'x': {'basis': 'development', 'window': 'bp5k', 'weight': '1.5', 'margin': '1'},
            'r': {'basis': 'development', 'window': 'op', 'weight': '1.0', 'margin': 'inf'},
        }

        def build_cells(unconfirmed_x: int, r_improves_count: int):
            cells = {}
            for i in range(1, 9):
                g = f'G{i}'
                ec = f'1.1.1.{i}'
                base_ps = {f'p{i}': {ec: 0.3}}
                base_top = {ec: [[f'p{i}', 0.3]]}
                imp_ps = {f'p{i}': {ec: 0.8}}
                imp_top = {ec: [[f'p{i}', 0.8]]}
                if i == 1:
                    # On G1, p_harm starts at 0.4 (unique top protein for 1.1.1.99),
                    # and in x_bp5k_1.5_m1 / b_bp5k_1.5 rival p_rival rises to 0.45 so p_harm loses gene-for-EC!
                    base_ps['p_harm'] = {'1.1.1.99': 0.4}
                    base_top['1.1.1.99'] = [['p_harm', 0.4], ['p_rival', 0.2]]
                    imp_ps['p_harm'] = {'1.1.1.99': 0.4}
                    imp_top['1.1.1.99'] = [['p_rival', 0.45], ['p_harm', 0.4]]

                v_base = view(base_ps, base_top, sha=f'sha_a_{i}')
                unconf_list = [[f'p{i}', f'9.9.9.{u}', 0.6] for u in range(unconfirmed_x)] if i == 1 else []
                boosted_lab = [{'protein': 'p_harm', 'ec': 'EC:1.1.1.99'}] if i == 1 else []
                v_x = view(
                    imp_ps, imp_top, sha=f'sha_x_{i}',
                    vs_a={'changed_scores': 2, 'new_calls': 1, 'unconfirmed_new_calls_on_labelled_proteins': unconf_list},
                    boosted_labelled=boosted_lab,
                )
                v_b = view(
                    imp_ps, imp_top, sha=f'sha_b_{i}',
                    vs_a={'changed_scores': 5, 'new_calls': 3, 'unconfirmed_new_calls_on_labelled_proteins': [['p1', '8.8.8.8', 0.7]] if i == 1 else []},
                )
                # For r: only first `r_improves_count` genomes improve, plus L_harm harmed -> if 7 improve + 1 harmed,
                # p_improve = 9/256 = 0.03515625 (<= 0.05 but > 0.025!)
                r_ps = imp_ps if i <= r_improves_count else base_ps
                r_top = imp_top if i <= r_improves_count else base_top
                v_r = view(r_ps, r_top, sha=f'sha_r_{i}')

                arm_map = {arm: v_base for arm in run_cell.all_arms_v2()}
                arm_map['x_bp5k_1.5_m1'] = v_x
                arm_map['b_bp5k_1.5'] = v_b
                arm_map['r_op_1.0_minf'] = v_r
                cells[(g, 'diamond')] = arm_map
            return cells

        # Case 1: unconfirmed_x = 0 -> x gets 'default on (after a full regression run)';
        # r has 7 improved, 1 harmed -> p = 0.03515625 > 0.025 -> 'no detectable effect' under alpha=0.025 -> 'not kept'
        cells1 = build_cells(unconfirmed_x=0, r_improves_count=7)
        summary1, rows1, _ = evaluate_v2.evaluate_heldout(cells1, reg, ch)
        px = summary1['contrasts'][evaluate_v2.P_NAMES['x']]
        pr = summary1['contrasts'][evaluate_v2.P_NAMES['r']]
        vx = summary1['contrasts'][evaluate_v2.V_NAMES['x']]
        self.assertEqual(px['alpha'], 0.025)
        self.assertEqual(pr['alpha'], 0.025)
        self.assertEqual(vx['alpha'], 0.05)
        self.assertEqual(px['primary']['improved'], 8)
        self.assertEqual(px['primary']['harmed'], 1)
        self.assertEqual(px['primary']['net'], 7)
        self.assertEqual(
            px['harm_forms'],
            {'harmed': 1, 'lost_call': 0, 'lost_protein_top1': 0, 'lost_gene_for_ec': 1, 'boosted': 1},
        )
        self.assertEqual(vx['primary']['discordant'], 0)
        self.assertEqual(vx['cost_minus_round1']['changed_scores'], 8 * (2 - 5))
        self.assertEqual(vx['cost_minus_round1']['unconfirmed_new_calls_on_labelled_proteins'], -1)
        self.assertTrue(summary1['controls_pass']['x'])
        self.assertEqual(summary1['decision']['x'], evaluate_v2.DECISION_DEFAULT_ON)
        # Verify alpha=0.025 is enforced on P-r (p=0.03515625 is <= 0.05, but > 0.025)
        self.assertGreater(pr['primary']['p_improve'], 0.025)
        self.assertLessEqual(pr['primary']['p_improve'], 0.05)
        self.assertEqual(pr['verdict'], 'no detectable effect')
        self.assertEqual(summary1['decision']['r'], evaluate_v2.DECISION_NOT_KEPT)

        # Case 2: unconfirmed_x = 10 > net (7) -> decision['x'] is 'switch'
        cells2 = build_cells(unconfirmed_x=10, r_improves_count=7)
        with tempfile.TemporaryDirectory(dir=str(TMP_DIR)) as d:
            dp = Path(d)
            cells_dir = dp / 'cells'
            for (g, cs), arms in cells2.items():
                cdir = cells_dir / g / cs
                cdir.mkdir(parents=True, exist_ok=True)
                for arm, data in arms.items():
                    (cdir / f'{arm}.retained.json').write_text(json.dumps(data))
            reg_p = dp / 'reg.json'
            reg_p.write_text(json.dumps(reg))
            ch_p = dp / 'choice.json'
            ch_p.write_text(json.dumps(ch))
            out_dir = dp / 'out'
            rc = evaluate_v2.main([
                '--mode', 'heldout', '--cells', str(cells_dir), '--registry', str(reg_p),
                '--choice', str(ch_p), '--out', str(out_dir),
            ])
            self.assertEqual(rc, 0)
            sum2 = json.loads((out_dir / 'summary.json').read_text())
            self.assertEqual(sum2['decision']['x'], evaluate_v2.DECISION_SWITCH)
            self.assertTrue((out_dir / 'outcomes.tsv').is_file())
            self.assertTrue((out_dir / 'outcomes.tsv.gz').is_file())
            self.assertEqual(
                gzip.decompress((out_dir / 'outcomes.tsv.gz').read_bytes()),
                (out_dir / 'outcomes.tsv').read_bytes(),
            )
            self.assertTrue((out_dir / 'tables.md').is_file())


class ReproTest(unittest.TestCase):
    def _write_cell(self, root: Path, genome: str, cs: str, arm_shas: dict[str, str]):
        cdir = root / genome / cs
        cdir.mkdir(parents=True, exist_ok=True)
        for arm, s in arm_shas.items():
            (cdir / f'{arm}.retained.json').write_text(json.dumps({'output_sha256': s}))

    def test_repro_equal_differ_and_missing_v2(self):
        with tempfile.TemporaryDirectory(dir=str(TMP_DIR)) as d:
            dp = Path(d)
            v1 = dp / 'v1'
            v2 = dp / 'v2'
            shas = {arm: f'sha_{arm}' for arm in evaluate_v2.REPRO_ARMS}
            self._write_cell(v1, 'G1', 'diamond', shas)
            self._write_cell(v1, 'G2', 'diamond', shas)
            # v2 has only G1 (G2 missing in v2 -> reported, exit 0)
            self._write_cell(v2, 'G1', 'diamond', shas)

            out_ok = dp / 'out_ok'
            rc = evaluate_v2.main([
                '--mode', 'repro', '--cells', str(v2), '--v1-cells', str(v1), '--out', str(out_ok),
            ])
            self.assertEqual(rc, 0)
            rep = json.loads((out_ok / 'repro.json').read_text())
            self.assertTrue(rep['ok'])
            self.assertEqual(rep['totals']['equal'], len(evaluate_v2.REPRO_ARMS))
            self.assertEqual(rep['totals']['missing_v2'], len(evaluate_v2.REPRO_ARMS))
            self.assertEqual(rep['totals']['differ'], 0)

            # Now make one arm differ on G2 in v2 -> exit 1
            bad_shas = dict(shas, noop='sha_DIFFERENT')
            self._write_cell(v2, 'G2', 'diamond', bad_shas)
            out_bad = dp / 'out_bad'
            rc_bad = evaluate_v2.main([
                '--mode', 'repro', '--cells', str(v2), '--v1-cells', str(v1), '--out', str(out_bad),
            ])
            self.assertEqual(rc_bad, 1)
            rep_bad = json.loads((out_bad / 'repro.json').read_text())
            self.assertFalse(rep_bad['ok'])
            self.assertEqual(rep_bad['arms']['noop']['differ'], 1)


if __name__ == '__main__':
    unittest.main()
