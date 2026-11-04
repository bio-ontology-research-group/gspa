import json
import tempfile
import unittest
from pathlib import Path

from operon_ec_prior import design, evaluate, run_cell


def L(pid, contig, start, end, strand):
    return dict(protein_id=pid, contig=contig, start=start, end=end, strand=strand)


class NeighbourhoodTest(unittest.TestCase):
    rows = [L('a', 'c1', 100, 1000, '+'), L('b', 'c1', 1200, 2000, '+'),   # gap 200 -> same operon
            L('c', 'c1', 2301, 3000, '+'),                                  # gap 301 -> new operon
            L('d', 'c1', 3100, 4000, '-'),                                  # strand break
            L('e', 'c1', 4100, 5000, '-'), L('f', 'c2', 100, 900, '+')]

    def test_operon_rule(self):
        nb = design.neighbourhoods(self.rows, 'operon')
        self.assertEqual(nb['a'], {'b'})
        self.assertEqual(nb['c'], set())
        self.assertEqual(nb['d'], {'e'})
        self.assertEqual(nb['f'], set())

    def test_gene_and_bp_windows(self):
        nb = design.neighbourhoods(self.rows, 'genes', genes=1)
        self.assertEqual(nb['c'], {'b', 'd'})
        self.assertEqual(nb['f'], set())
        nb = design.neighbourhoods(self.rows, 'bp', bp=1500)
        self.assertEqual(nb['c'], {'b', 'd'})   # midpoints 1600, 2650, 3550
        self.assertNotIn('c', nb['c'])

    def test_shuffle_keeps_positions_and_operon_sizes(self):
        sh = design.shuffle_layout(self.rows, 7)
        self.assertEqual([(r['contig'], r['start'], r['strand']) for r in sh],
                         [(r['contig'], r['start'], r['strand']) for r in self.rows])
        self.assertEqual(sorted(r['protein_id'] for r in sh), sorted(r['protein_id'] for r in self.rows))
        size = lambda rr: sorted(len(v) for v in design.neighbourhoods(rr, 'operon').values())
        self.assertEqual(size(sh), size(self.rows))
        self.assertEqual(design.shuffle_layout(self.rows, 7), sh)


class ArmTest(unittest.TestCase):
    def test_arm_flags(self):
        self.assertEqual(run_cell.arm_flags('a'), ([], False))
        self.assertEqual(run_cell.arm_flags('ashuf'), ([], True))
        f, s = run_cell.arm_flags('bgap_g3_1.5')
        self.assertIn('--operon-ec-gap-only', f)
        self.assertIn('genes', f)
        self.assertFalse(s)
        f, s = run_cell.arm_flags('bshuf_op_0.5')
        self.assertTrue(s)
        f, _ = run_cell.arm_flags('brand_bp5k_1.0')
        self.assertEqual(f[-2:], ['--operon-ec-anchor-control', 'random'])
        self.assertEqual(len(run_cell.all_arms()), 39)
        with self.assertRaises(ValueError):
            run_cell.arm_flags('b_op_2.0')

    def test_batch_header_matches_runner(self):
        import v3_runner
        self.assertEqual(run_cell.BATCH_HEADER, v3_runner.BATCH_HEADER)

    def test_retain_diff(self):
        with tempfile.TemporaryDirectory(dir='/home/leechuck/tmp') as d:
            hdr = 'protein_id\ttype\tfunction_id\tposterior_prob\n'
            base = Path(d, 'a.tsv')
            base.write_text(hdr + 'p1\tEC\tEC:1.1.1.1\t0.4\np1\tEC\tEC:2.2.2.2\t0.45\np2\tEC\tEC:1.1.1.1\t0.3\n')
            new = Path(d, 'b.tsv')
            new.write_text(hdr + 'p1\tEC\tEC:1.1.1.1\t0.6\np1\tEC\tEC:2.2.2.2\t0.55\np2\tEC\tEC:1.1.1.1\t0.3\n')
            r = run_cell.retain(new, {'p1': ['1.1.1.1']}, set(), run_cell.load_scores(base))
            self.assertEqual(r['vs_a']['new_calls'], 2)
            self.assertEqual(r['vs_a']['changed_scores'], 2)
            self.assertEqual(r['vs_a']['unconfirmed_new_calls_on_labelled_proteins'], [['p1', '2.2.2.2', 0.55]])
            self.assertEqual(r['ec_top_proteins']['1.1.1.1'][0], ['p1', 0.6])


def view(scores, tops):
    return {'protein_scores': scores, 'ec_top_proteins': tops, 'output_sha256': 'x', 'vs_a': {}}


class EvaluateTest(unittest.TestCase):
    def reg(self):
        loci = {'L1': dict(locus_id='L1', genome='G', protein_id='p1', ec='1.1.1.1', label_set='cohort_swissprot',
                           scope='development', split='train', domain='archaea', group='cohort')}
        return {'loci': loci}

    def test_choose_prefers_net_then_small_weight(self):
        before = view({'p1': {'1.1.1.1': 0.4, '2.2.2.2': 0.45}}, {'1.1.1.1': [['p1', 0.4]]})
        after = view({'p1': {'1.1.1.1': 0.6, '2.2.2.2': 0.45}}, {'1.1.1.1': [['p1', 0.6]]})
        arms = {'a': before}
        for w in evaluate.WINDOW_ORDER:
            for k in evaluate.WEIGHT_ORDER:
                arms[f'b_{w}_{k}'] = after if (w, k) in (('g3', '1.0'), ('bp5k', '0.5')) else before
        ch = evaluate.choose({('G', 'diamond'): arms}, self.reg())
        self.assertEqual((ch['chosen_window'], ch['chosen_weight']), ('bp5k', '0.5'))
        self.assertEqual(ch['basis'], 'development')

    def test_choose_falls_back_to_seen_when_development_is_all_zero(self):
        reg = self.reg()
        reg['loci']['L2'] = dict(reg['loci']['L1'], locus_id='L2', protein_id='p2', ec='2.2.2.2', scope='seen', label_set='price148',
                                 group='price', split='test', domain='bacteria')
        tops = {'1.1.1.1': [['p1', 0.4]]}
        before = view({'p1': {'1.1.1.1': 0.4}, 'p2': {'2.2.2.2': 0.3}}, dict(tops, **{'2.2.2.2': [['p2', 0.3]]}))
        after = view({'p1': {'1.1.1.1': 0.4}, 'p2': {'2.2.2.2': 0.6}}, dict(tops, **{'2.2.2.2': [['p2', 0.6]]}))
        arms = {'a': before}
        for w in evaluate.WINDOW_ORDER:
            for k in evaluate.WEIGHT_ORDER:
                arms[f'b_{w}_{k}'] = after if (w, k) == ('g3', '1.5') else before
        ch = evaluate.choose({('G', 'diamond'): arms}, reg)
        self.assertEqual(ch['basis'], 'seen_price148_fallback')
        self.assertEqual((ch['chosen_window'], ch['chosen_weight']), ('g3', '1.5'))

    def test_heldout_refuses_without_choice(self):
        with tempfile.TemporaryDirectory(dir='/home/leechuck/tmp') as d:
            reg = Path(d, 'r.json')
            reg.write_text(json.dumps({'loci': {}, 'negatives': []}))
            rc = evaluate.main(['--cells', d, '--registry', str(reg), '--scope', 'heldout', '--out', str(Path(d, 'o'))])
            self.assertEqual(rc, 2)


if __name__ == '__main__':
    unittest.main()
