#!/usr/bin/env python3
"""Unit tests for `benchmark/v3/gapfix_regression`."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import shutil
import tempfile
import unittest
from pathlib import Path

from gapfix_regression import cohort, compare, evaluate, run_cell

SCRATCH_ROOT = Path('/home/leechuck/tmp/gapfix-agy')

TSV_HEADER = (
    'protein_id\ttype\tfunction_id\tgo_aspect\tposterior_prob\t'
    'likelihood_logodds\tfinal_logodds\tn_supporting\tpriors_fired\tconvergence_iter\n'
)


def _make_row(
    pid: str,
    ftype: str,
    fid: str,
    prob: str,
    aspect: str = '-',
) -> str:
    return f'{pid}\t{ftype}\t{fid}\t{aspect}\t{prob}\t0.0\t0.0\t1\tnone\t1\n'


class GapfixRegressionTest(unittest.TestCase):
    def setUp(self) -> None:
        SCRATCH_ROOT.mkdir(parents=True, exist_ok=True)
        self.tmpdir = Path(tempfile.mkdtemp(prefix='test_gapfix_', dir=str(SCRATCH_ROOT)))

    def tearDown(self) -> None:
        if self.tmpdir.exists():
            shutil.rmtree(self.tmpdir)

    def test_compare_pair_counts_duplicates_and_ec_top_ties(self) -> None:
        path_a = self.tmpdir / 'a.integrated.tsv'
        path_b = self.tmpdir / 'b.integrated.tsv'
        out_dir = self.tmpdir / 'pair_out'

        # Duplicate rows for (P1, EC, EC:1.1.1.1):
        # In A: 0.30 and 0.60 -> max is 0.60 (called in A, and tied with P2=0.60 for EC:1.1.1.1 top)
        # In B: 0.20 and 0.40 -> max is 0.40 (lost call in B; P2=0.80 becomes sole top for EC:1.1.1.1)
        # For (P2, EC, EC:2.2.2.2):
        # In A: 0.40 -> not called; in B: 0.75 -> gained call
        # For (P1, GO, GO:0005524):
        # In A: 0.45 -> not called; in B: 0.55 -> gained GO call
        # For (P3, GO, GO:0008152):
        # In A: 0.70 -> called; in B: 0.70 -> unchanged
        rows_a = [
            _make_row('P1', 'EC', 'EC:1.1.1.1', '0.30'),
            _make_row('P1', 'EC', 'EC:1.1.1.1', '0.60'),
            _make_row('P2', 'EC', 'EC:1.1.1.1', '0.60'),
            _make_row('P2', 'EC', 'EC:2.2.2.2', '0.40'),
            _make_row('P1', 'GO', 'GO:0005524', '0.45', aspect='F'),
            _make_row('P3', 'GO', 'GO:0008152', '0.70', aspect='P'),
        ]
        rows_b = [
            _make_row('P1', 'EC', 'EC:1.1.1.1', '0.20'),
            _make_row('P1', 'EC', 'EC:1.1.1.1', '0.40'),
            _make_row('P2', 'EC', 'EC:1.1.1.1', '0.80'),
            _make_row('P2', 'EC', 'EC:2.2.2.2', '0.75'),
            _make_row('P1', 'GO', 'GO:0005524', '0.55', aspect='F'),
            _make_row('P3', 'GO', 'GO:0008152', '0.70', aspect='P'),
        ]
        path_a.write_text(TSV_HEADER + ''.join(rows_a), encoding='utf-8')
        path_b.write_text(TSV_HEADER + ''.join(rows_b), encoding='utf-8')

        summary = compare.compare_pair(path_a, path_b, out_dir, {'P1', 'P3'})

        self.assertEqual(summary['rows'], 6)
        self.assertEqual(summary['rows_by_type'], {'EC': 4, 'GO': 2})
        self.assertEqual(summary['changed_rows'], 5)
        self.assertEqual(summary['changed_rows_by_type'], {'EC': 4, 'GO': 1})
        self.assertEqual(summary['changed_proteins'], 2)  # P1 and P2
        self.assertEqual(summary['score_up_by_type'], {'EC': 2, 'GO': 1})
        self.assertEqual(summary['score_down_by_type'], {'EC': 2, 'GO': 0})

        # Unique (protein, type, function) calls at >= 0.5 using max over duplicates:
        # EC in A: (P1, EC:1.1.1.1)=0.60, (P2, EC:1.1.1.1)=0.60 -> 2 calls
        # EC in B: (P2, EC:1.1.1.1)=0.80, (P2, EC:2.2.2.2)=0.75 -> 2 calls (1 gained: P2/2.2.2.2, 1 lost: P1/1.1.1.1)
        self.assertEqual(summary['calls_a_by_type'], {'EC': 2, 'GO': 1})
        self.assertEqual(summary['calls_b_by_type'], {'EC': 2, 'GO': 2})
        self.assertEqual(summary['gained_calls_by_type'], {'EC': 1, 'GO': 1})
        self.assertEqual(summary['lost_calls_by_type'], {'EC': 1, 'GO': 0})

        # Verify changed.tsv.gz has 5 data rows
        with gzip.open(out_dir / 'changed.tsv.gz', 'rt', encoding='utf-8') as fh:
            changed_list = list(csv.DictReader(fh, delimiter='\t'))
        self.assertEqual(len(changed_list), 5)

        # Verify labelled.tsv.gz has all 4 rows for P1 and P3 (including unchanged P3 row)
        with gzip.open(out_dir / 'labelled.tsv.gz', 'rt', encoding='utf-8') as fh:
            labelled_list = list(csv.DictReader(fh, delimiter='\t'))
        self.assertEqual(len(labelled_list), 4)
        self.assertEqual({r['protein_id'] for r in labelled_list}, {'P1', 'P3'})

        # Verify ec_top.tsv.gz ties and deduplication of duplicate protein rows
        with gzip.open(out_dir / 'ec_top.tsv.gz', 'rt', encoding='utf-8') as fh:
            ec_top_rows = {r['function_id']: r for r in csv.DictReader(fh, delimiter='\t')}
        self.assertEqual(ec_top_rows['EC:1.1.1.1']['max_a'], '0.60')
        self.assertEqual(ec_top_rows['EC:1.1.1.1']['n_top_a'], '2')
        self.assertEqual(ec_top_rows['EC:1.1.1.1']['top_a'], 'P1|P2')
        self.assertEqual(ec_top_rows['EC:1.1.1.1']['max_b'], '0.80')
        self.assertEqual(ec_top_rows['EC:1.1.1.1']['n_top_b'], '1')
        self.assertEqual(ec_top_rows['EC:1.1.1.1']['top_b'], 'P2')

    def test_compare_pair_ec_top_cap_500(self) -> None:
        path_a = self.tmpdir / 'cap_a.tsv'
        path_b = self.tmpdir / 'cap_b.tsv'
        out_dir = self.tmpdir / 'cap_out'

        rows_a = [_make_row(f'P{i:04d}', 'EC', 'EC:3.1.1.1', '0.90') for i in range(510)]
        rows_b = [_make_row(f'P{i:04d}', 'EC', 'EC:3.1.1.1', '0.90') for i in range(510)]
        path_a.write_text(TSV_HEADER + ''.join(rows_a), encoding='utf-8')
        path_b.write_text(TSV_HEADER + ''.join(rows_b), encoding='utf-8')

        compare.compare_pair(path_a, path_b, out_dir, set())
        with gzip.open(out_dir / 'ec_top.tsv.gz', 'rt', encoding='utf-8') as fh:
            row = next(csv.DictReader(fh, delimiter='\t'))
        self.assertEqual(int(row['n_top_a']), 510)
        self.assertEqual(len(row['top_a'].split('|')), 500)

    def test_compare_pair_row_order_mismatch_raises(self) -> None:
        path_a = self.tmpdir / 'ord_a.tsv'
        path_b = self.tmpdir / 'ord_b.tsv'
        path_a.write_text(
            TSV_HEADER
            + _make_row('P1', 'EC', 'EC:1.1.1.1', '0.50')
            + _make_row('P2', 'EC', 'EC:1.1.1.1', '0.50'),
            encoding='utf-8',
        )
        path_b.write_text(
            TSV_HEADER
            + _make_row('P2', 'EC', 'EC:1.1.1.1', '0.50')
            + _make_row('P1', 'EC', 'EC:1.1.1.1', '0.50'),
            encoding='utf-8',
        )
        with self.assertRaises(ValueError):
            compare.compare_pair(path_a, path_b, self.tmpdir / 'ord_out', set())

    def test_ledger_equal_ignores_elapsed_and_normalizes_prefixes(self) -> None:
        dir_a = self.tmpdir / 'run_a'
        dir_b = self.tmpdir / 'run_b'
        dir_a.mkdir()
        dir_b.mkdir()
        stages_a = dir_a / 'g1.integrated.tsv.stages.json'
        stages_b = dir_b / 'g1.integrated.tsv.stages.json'

        doc_a = {
            'genome_id': 'G1',
            'out_path': f'{dir_a}/g1.integrated.tsv',
            'started': '2026-11-04T10:00:00Z',
            'finished': '2026-11-04T10:01:00Z',
            'elapsed_seconds': 60.1,
            'elapsed_ms': 60100,
            'seconds': 60.1,
            'total_wall_seconds': 60.2,
            'stages': [
                {
                    'name': 'gap_derivation',
                    'gaps_count': 42,
                    'elapsed_seconds': 1.23,
                    'stage_seconds': 1.20,
                    'artifact': f'{dir_a}/g1.integrated.tsv.gaps.jsonl',
                }
            ],
        }
        doc_b = {
            'genome_id': 'G1',
            'out_path': f'{dir_b}/g1.integrated.tsv',
            'started': '2026-11-04T11:00:00Z',
            'finished': '2026-11-04T11:02:00Z',
            'elapsed_seconds': 120.9,
            'elapsed_ms': 120900,
            'seconds': 120.9,
            'total_wall_seconds': 121.0,
            'stages': [
                {
                    'name': 'gap_derivation',
                    'gaps_count': 42,
                    'elapsed_seconds': 9.87,
                    'stage_seconds': 9.80,
                    'artifact': f'{dir_b}/g1.integrated.tsv.gaps.jsonl',
                }
            ],
        }
        stages_a.write_text(json.dumps(doc_a), encoding='utf-8')
        stages_b.write_text(json.dumps(doc_b), encoding='utf-8')

        self.assertTrue(compare.ledger_equal(stages_a, stages_b, str(dir_a), str(dir_b)))

        # Changing a non-timing scalar must make ledger_equal return False
        doc_b['stages'][0]['gaps_count'] = 43
        stages_b.write_text(json.dumps(doc_b), encoding='utf-8')
        self.assertFalse(compare.ledger_equal(stages_a, stages_b, str(dir_a), str(dir_b)))

    def test_run_cell_command_differs_only_by_flag(self) -> None:
        layout_dir = self.tmpdir / 'layout'
        layout_dir.mkdir()
        (layout_dir / 'report.json').write_text(
            json.dumps({'assemblies': {'GCF_000001.1': {'taxid': 12345}}}),
            encoding='utf-8',
        )
        (layout_dir / 'GCF_000001.1.layout.tsv').write_text(
            'protein_id\tcontig\tstart\tend\tstrand\n',
            encoding='utf-8',
        )

        cell = {
            'index': 0,
            'assembly': 'GCF_000001.1',
            'predictor': 'clean',
            'part': str(self.tmpdir / 'part0'),
            'claims': 100,
        }
        mock_args = argparse.Namespace(
            source='context',
            layout=layout_dir,
            reference=self.tmpdir / 'ref',
            jar=self.tmpdir / 'gspa-3.1.0-dev.jar',
            inputs=self.tmpdir / 'inputs',
            orthogroups=self.tmpdir / 'orthogroups.tsv',
            pathway_groups=self.tmpdir / 'pathway-groups.tsv',
            reaction_graph=self.tmpdir / 'seed_reactions.tsv',
            reaction_aliases=self.tmpdir / 'aliases.tsv',
            model=self.tmpdir / 'model_logistic.json',
            model_gbdt=self.tmpdir / 'model_gbdt.json',
            layout_metadata=None,
            heap='24g',
            feature_export=False,
            scratch=self.tmpdir / 'scratch',
        )

        work_dir = self.tmpdir / 'cmd_work'
        scr_dir = self.tmpdir / 'cmd_scratch'
        cmd_off, out_off, _ = run_cell.command(mock_args, cell, 'off', work_dir, scr_dir)
        cmd_on, out_on, _ = run_cell.command(mock_args, cell, 'on', work_dir, scr_dir)
        self.assertEqual(out_off, out_on)
        self.assertNotIn('--gap-prior-ec-namespace-fix', cmd_off)
        self.assertEqual(cmd_off + ['--gap-prior-ec-namespace-fix'], cmd_on)

        # Contract source: off vs on and learned_off vs learned_on
        mock_args.source = 'contract'
        c_off, _, _ = run_cell.command(mock_args, cell, 'off', work_dir, scr_dir)
        c_on, _, _ = run_cell.command(mock_args, cell, 'on', work_dir, scr_dir)
        self.assertEqual(c_off + ['--gap-prior-ec-namespace-fix'], c_on)

        cl_off, _, _ = run_cell.command(mock_args, cell, 'learned_off', work_dir, scr_dir)
        cl_on, _, _ = run_cell.command(mock_args, cell, 'learned_on', work_dir, scr_dir)
        self.assertIn('--learned-model', cl_off)
        self.assertNotIn('--gap-prior-ec-namespace-fix', cl_off)
        self.assertEqual(cl_off + ['--gap-prior-ec-namespace-fix'], cl_on)

        # G0 explicit gaps replacement
        cmd_gaps = run_cell.command_with_explicit_gaps(cmd_on, '/path/to/derived.gaps.jsonl')
        self.assertNotIn('--pathway-observations', cmd_gaps)
        self.assertIn('--gaps', cmd_gaps)
        self.assertEqual(cmd_gaps[cmd_gaps.index('--gaps') + 1], '/path/to/derived.gaps.jsonl')

    def test_cohort_batch_inputs_adds_workflow_key_only_for_on(self) -> None:
        ref_dir = self.tmpdir / 'ref_files'
        ref_dir.mkdir()
        go_owl = ref_dir / 'go.owl'
        ec2go = ref_dir / 'ec2go.txt'
        cache_dir = ref_dir / 'reasoner-cache'
        cache_dir.mkdir()
        go_owl.write_text('owl', encoding='utf-8')
        ec2go.write_text('ec2go', encoding='utf-8')

        base_cfg_path = self.tmpdir / 'direct.json'
        base_cfg_path.write_text(
            json.dumps({
                'goOwlFile': str(go_owl),
                'ec2goFile': str(ec2go),
                'reasonerCacheDir': str(cache_dir),
                'lite': False,
                'provenanceFile': 'enabled',
                'suggestionsOut': 'enabled',
                'featureExportDir': '/old/features',
            }),
            encoding='utf-8',
        )

        claims_dir = self.tmpdir / 'claims'
        gaps_dir = self.tmpdir / 'gaps'
        layout_dir = self.tmpdir / 'layout'
        claims_dir.mkdir()
        gaps_dir.mkdir()
        layout_dir.mkdir()

        g = 'GCA_000012525.1'
        (claims_dir / f'{g}.claims.jsonl').write_text('{}\n', encoding='utf-8')
        (gaps_dir / f'{g}.gaps.jsonl').write_text('{}\n', encoding='utf-8')
        layout_file = layout_dir / f'{g}.layout.tsv'
        layout_file.write_text('protein_id\tcontig\tstart\tend\tstrand\n', encoding='utf-8')

        cohort_man = self.tmpdir / 'batch_manifest.tsv'
        cohort_man.write_text(
            'genome_id\tclaims_path\tout_path\ttaxon\tessential_profile\tgenome_layout_path\n'
            f'{g}\t-\t-\tNCBITaxon_1140\tbacteria\t{layout_file}\n',
            encoding='utf-8',
        )

        for arm in ('rel', 'off', 'on'):
            arm_out = self.tmpdir / f'batch_{arm}'
            cohort.build_batch_inputs(
                base_config_path=base_cfg_path,
                cohort_manifest_path=cohort_man,
                claims_dir=claims_dir,
                claims_pattern='{g}.claims.jsonl',
                gaps_dir=gaps_dir,
                arm=arm,
                out_dir=arm_out,
            )
            wf = json.loads((arm_out / 'workflow.json').read_text(encoding='utf-8'))
            self.assertEqual(wf['featureExportDir'], str(arm_out / 'out' / 'features'))
            if arm == 'on':
                self.assertIs(wf.get('gapPriorEcNamespaceFix'), True)
            else:
                self.assertNotIn('gapPriorEcNamespaceFix', wf)

            with (arm_out / 'manifest.tsv').open(encoding='utf-8') as fh:
                m_rows = list(csv.DictReader(fh, delimiter='\t'))
            self.assertEqual(len(m_rows), 1)
            self.assertEqual(m_rows[0]['claims_path'], str(claims_dir / f'{g}.claims.jsonl'))
            self.assertEqual(m_rows[0]['gaps_path'], str(gaps_dir / f'{g}.gaps.jsonl'))
            self.assertEqual(m_rows[0]['out_path'], str(arm_out / 'out' / f'{g}.integrated.tsv'))
            self.assertEqual(m_rows[0]['genome_layout_path'], str(layout_file))

        # Refuses when a referenced file is missing
        (gaps_dir / f'{g}.gaps.jsonl').unlink()
        with self.assertRaises(FileNotFoundError):
            cohort.build_batch_inputs(
                base_config_path=base_cfg_path,
                cohort_manifest_path=cohort_man,
                claims_dir=claims_dir,
                claims_pattern='{g}.claims.jsonl',
                gaps_dir=gaps_dir,
                arm='on',
                out_dir=self.tmpdir / 'batch_missing',
            )

    def test_sign_test_values(self) -> None:
        # 47 improved vs 2 harmed (n=49, k=47): p = (comb(49,47)+comb(49,48)+comb(49,49))/2^49 ≈ 2.178e-12
        p_47_2 = evaluate.sign_test_one_sided_p(47, 49)
        self.assertAlmostEqual(p_47_2, (1176 + 49 + 1) / (2 ** 49), places=20)
        self.assertTrue(2.1e-12 <= p_47_2 <= 2.3e-12)

        # 4 improved vs 0 harmed (n=4, k=4): p = 1/16 = 0.0625
        self.assertEqual(evaluate.sign_test_one_sided_p(4, 4), 0.0625)

        # Harm test for 2 out of 49 is > 0.99
        self.assertAlmostEqual(evaluate.sign_test_one_sided_p(2, 49), 1.0 - (1 + 49) / (2 ** 49), places=15)
        self.assertEqual(evaluate.sign_test_one_sided_p(0, 0), 1.0)

    def test_evaluate_indicators_mixed_missing_and_unconfirmed_calls(self) -> None:
        # Construct pair artifacts directly and test all indicator edge cases:
        # 1. P_imp / 1.1.1.1: gains call (0.4 -> 0.8), top1 (False -> True), topgene (False -> True) -> improved
        # 2. P_harm / 2.2.2.2: loses call (0.7 -> 0.3), loses top1 (True -> False) -> harmed
        # 3. P_mix / 3.3.3.3: gains call (0.45 -> 0.55) AND loses topgene (True -> False) -> mixed, counts as harmed
        # 4. P_miss / 4.4.4.4: missing row in both A and B -> scores 0.0, call=False, top1=False, topgene=False -> unchanged
        # 5. P_cap / 5.5.5.5: n_top_b = 505, not in capped top_b -> topgene_b=False, capped_overflow_b=True
        artifacts = {
            'ec_scores_a': {
                'P_imp': {'1.1.1.1': 0.40, '9.9.9.9': 0.60},
                'P_harm': {'2.2.2.2': 0.70, '8.8.8.8': 0.40},
                'P_mix': {'3.3.3.3': 0.45},
                'P_cap': {'5.5.5.5': 0.80},
            },
            'ec_scores_b': {
                'P_imp': {'1.1.1.1': 0.80, '9.9.9.9': 0.60, '7.7.7.7': 0.75},
                'P_harm': {'2.2.2.2': 0.30, '8.8.8.8': 0.65},
                'P_mix': {'3.3.3.3': 0.55},
                'P_cap': {'5.5.5.5': 0.80},
            },
            'go_scores_a': {},
            'go_scores_b': {},
            'ec_top': {
                '1.1.1.1': {
                    'max_a': 0.60, 'n_top_a': 1, 'top_a': {'P_other'},
                    'max_b': 0.80, 'n_top_b': 1, 'top_b': {'P_imp'},
                },
                '2.2.2.2': {
                    'max_a': 0.70, 'n_top_a': 1, 'top_a': {'P_harm'},
                    'max_b': 0.50, 'n_top_b': 1, 'top_b': {'P_other'},
                },
                '3.3.3.3': {
                    'max_a': 0.45, 'n_top_a': 1, 'top_a': {'P_mix'},
                    'max_b': 0.90, 'n_top_b': 1, 'top_b': {'P_other'},
                },
                '4.4.4.4': {
                    'max_a': 0.0, 'n_top_a': 1, 'top_a': {'P_miss'},
                    'max_b': 0.0, 'n_top_b': 1, 'top_b': {'P_miss'},
                },
                '5.5.5.5': {
                    'max_a': 0.80, 'n_top_a': 1, 'top_a': {'P_cap'},
                    'max_b': 0.80, 'n_top_b': 505, 'top_b': {f'PX_{i}' for i in range(500)},
                },
            },
            'pair_json': {},
        }

        r_imp = evaluate.evaluate_labelled_pair(artifacts, 'price148', 'price', 'clean', 'G1', 'P_imp', '1.1.1.1')
        self.assertEqual(r_imp['outcome'], 'improved')
        self.assertEqual(r_imp['call_delta'], 'gained')
        self.assertEqual(r_imp['top1_delta'], 'gained')
        self.assertEqual(r_imp['topgene_delta'], 'gained')

        r_harm = evaluate.evaluate_labelled_pair(artifacts, 'price148', 'price', 'clean', 'G1', 'P_harm', '2.2.2.2')
        self.assertEqual(r_harm['outcome'], 'harmed')
        self.assertEqual(r_harm['raw_outcome'], 'harmed')
        self.assertEqual(r_harm['call_delta'], 'lost')
        self.assertEqual(r_harm['top1_delta'], 'lost')

        r_mix = evaluate.evaluate_labelled_pair(artifacts, 'price148', 'price', 'clean', 'G1', 'P_mix', '3.3.3.3')
        self.assertEqual(r_mix['call_delta'], 'gained')
        self.assertEqual(r_mix['topgene_delta'], 'lost')
        self.assertEqual(r_mix['raw_outcome'], 'mixed')
        self.assertEqual(r_mix['outcome'], 'harmed')

        r_miss = evaluate.evaluate_labelled_pair(artifacts, 'price148', 'price', 'clean', 'G1', 'P_miss', '4.4.4.4')
        self.assertEqual(r_miss['score_a'], 0.0)
        self.assertEqual(r_miss['score_b'], 0.0)
        self.assertFalse(r_miss['call_a'])
        self.assertFalse(r_miss['top1_a'])
        self.assertFalse(r_miss['topgene_a'])
        self.assertEqual(r_miss['outcome'], 'unchanged')

        r_cap = evaluate.evaluate_labelled_pair(artifacts, 'price148', 'price', 'clean', 'G1', 'P_cap', '5.5.5.5')
        self.assertTrue(r_cap['topgene_a'])
        self.assertFalse(r_cap['topgene_b'])
        self.assertTrue(r_cap['capped_overflow_b'])

        # Unconfirmed call counting on labelled proteins:
        # Suppose P_imp has pooled labels {'1.1.1.1', '9.9.9.9'} (e.g. 9.9.9.9 from Swiss-Prot).
        # In B, P_imp gained calls on 1.1.1.1 (0.4 -> 0.8) and 7.7.7.7 (0.0 -> 0.75).
        # 1.1.1.1 is a true label of P_imp, so only 7.7.7.7 is an unconfirmed EC call created!
        # For P_harm (true label 2.2.2.2), 8.8.8.8 went from 0.40 -> 0.65 -> also unconfirmed call created.
        pooled_labels = {
            'P_imp': {'1.1.1.1', '9.9.9.9'},
            'P_harm': {'2.2.2.2'},
        }
        unconf = evaluate.count_unconfirmed_ec_calls(
            artifacts['ec_scores_a'],
            artifacts['ec_scores_b'],
            pooled_labels,
        )
        self.assertEqual(
            [(u['protein_id'], u['ec']) for u in unconf],
            [('P_harm', '8.8.8.8'), ('P_imp', '7.7.7.7')],
        )

    def test_end_to_end_evaluate_writes_tables_and_summary(self) -> None:
        cells_dir = self.tmpdir / 'cells'
        cohort_dir = self.tmpdir / 'cohort'
        eval_out = self.tmpdir / 'eval_out'

        # Create synthetic label files
        p148 = self.tmpdir / 'price149.tsv'
        p148.write_text(
            'price_entry\thost_assembly\tproteome_protein_id\tground_truth_ecs\n'
            'E1\tG_PRICE\tP1\t1.1.1.1\n'
            'NP_384885\tGCA_000006965.1\tNC_003047.1\t2.7.7.7\n',  # replicon row excluded
            encoding='utf-8',
        )
        p_sp = self.tmpdir / 'price_sp.tsv'
        p_sp.write_text(
            'genome_id\tprotein_id\tfunction_id\ttier\n'
            'G_PRICE\tP1\tEC:1.2.3.4\texperimental\n',
            encoding='utf-8',
        )
        c_lab = self.tmpdir / 'cohort_labels.tsv'
        c_lab.write_text(
            'genome_id\tprotein_id\tfunction_id\ttier\n'
            'G_COHORT\tCP1\tEC:4.1.2.13\texperimental\n'
            'G_COHORT\tCP1\tGO:0004332\texperimental\n',
            encoding='utf-8',
        )

        # Write pooled protein_ids via evaluate.py --write-protein-ids
        pids_json = self.tmpdir / 'protein_ids.json'
        rc_pids = evaluate.main([
            '--write-protein-ids',
            '--price148-manifest', str(p148),
            '--price-swissprot', str(p_sp),
            '--cohort-labels', str(c_lab),
            '--out', str(pids_json),
        ])
        self.assertEqual(rc_pids, 0)
        pids_map = json.loads(pids_json.read_text(encoding='utf-8'))
        self.assertEqual(pids_map, {'G_COHORT': ['CP1'], 'G_PRICE': ['P1']})

        # Synthetic Price cell (context-0, clean on G_PRICE)
        c0_dir = cells_dir / 'context-0'
        c0_dir.mkdir(parents=True)
        pa = self.tmpdir / 'price_a.tsv'
        pb = self.tmpdir / 'price_b.tsv'
        pa.write_text(
            TSV_HEADER
            + _make_row('P1', 'EC', 'EC:1.1.1.1', '0.35')
            + _make_row('P1', 'EC', 'EC:1.2.3.4', '0.60')
            + _make_row('P1', 'EC', 'EC:9.9.9.9', '0.20'),
            encoding='utf-8',
        )
        pb.write_text(
            TSV_HEADER
            + _make_row('P1', 'EC', 'EC:1.1.1.1', '0.85')
            + _make_row('P1', 'EC', 'EC:1.2.3.4', '0.60')
            + _make_row('P1', 'EC', 'EC:9.9.9.9', '0.70'),
            encoding='utf-8',
        )
        pair_sum = compare.compare_pair(pa, pb, c0_dir / 'pair-off-on', {'P1'})
        (c0_dir / 'receipt.json').write_text(
            json.dumps({
                'schema': run_cell.SCHEMA,
                'source': 'context',
                'index': 0,
                'status': 'complete',
                'cell': {'index': 0, 'assembly': 'G_PRICE', 'predictor': 'clean', 'claims': 3},
                'arms': {
                    'off': {
                        'returncode': 0,
                        'candidate_universe_preserved': True,
                        'release_identical': True,
                        'wall_seconds': 10.0,
                        'max_rss_kb': 100000,
                    },
                    'on': {
                        'returncode': 0,
                        'candidate_universe_preserved': True,
                        'wall_seconds': 10.5,
                        'max_rss_kb': 100200,
                    },
                },
                'pairs': {'pair-off-on': pair_sum},
                'release_identical': {'off': True},
            }),
            encoding='utf-8',
        )

        # Synthetic Cohort claim set (homology on G_COHORT)
        ch_dir = cohort_dir / 'homology'
        ch_dir.mkdir(parents=True)
        ca = self.tmpdir / 'cohort_a.tsv'
        cb = self.tmpdir / 'cohort_b.tsv'
        ca.write_text(
            TSV_HEADER
            + _make_row('CP1', 'EC', 'EC:4.1.2.13', '0.40')
            + _make_row('CP1', 'GO', 'GO:0004332', '0.40', aspect='F'),
            encoding='utf-8',
        )
        cb.write_text(
            TSV_HEADER
            + _make_row('CP1', 'EC', 'EC:4.1.2.13', '0.90')
            + _make_row('CP1', 'GO', 'GO:0004332', '0.85', aspect='F'),
            encoding='utf-8',
        )
        cp_sum = compare.compare_pair(ca, cb, ch_dir / 'G_COHORT' / 'pair-off-on', {'CP1'})
        (ch_dir / 'cohort_compare.json').write_text(
            json.dumps({
                'schema': cohort.COMPARE_SCHEMA,
                'genomes_count': 1,
                'rel_off_identical': True,
                'resources': {
                    'rel': {'wall_seconds': 20.0, 'max_rss_kb': 200000},
                    'off': {'wall_seconds': 20.0, 'max_rss_kb': 200000},
                    'on': {'wall_seconds': 21.0, 'max_rss_kb': 201000},
                },
                'genomes': {
                    'G_COHORT': {
                        'genome_id': 'G_COHORT',
                        'rel_off_identical': True,
                        'pair_off_on': cp_sum,
                    }
                },
            }),
            encoding='utf-8',
        )

        summary = evaluate.evaluate(
            cells_dir=cells_dir,
            cohort_dir=cohort_dir,
            price148_manifest=p148,
            price_swissprot=p_sp,
            cohort_labels=c_lab,
            out_dir=eval_out,
        )

        self.assertTrue((eval_out / 'summary.json').is_file())
        self.assertTrue((eval_out / 'tables.md').is_file())
        self.assertTrue((eval_out / 'outcomes.tsv').is_file())
        self.assertTrue(summary['m1_all_identical'])
        self.assertEqual(summary['overall']['n_pairs'], 3)
        self.assertEqual(summary['overall']['improved'], 2)  # P1/1.1.1.1 and CP1/4.1.2.13
        self.assertEqual(summary['overall']['harmed'], 1)    # P1/1.2.3.4 lost top1 (0.60 was max, then 0.85 beat it)
        self.assertEqual(summary['unconfirmed_by_claim_set']['clean'], 1)  # P1/9.9.9.9 (1.2.3.4 excluded)
        self.assertEqual(len(summary['cohort_go_changed_pairs']), 1)
        self.assertEqual(summary['cohort_go_changed_pairs'][0]['call_delta'], 'gained')

    def test_cohort_compare_and_run_cell_helpers(self) -> None:
        rel_dir = self.tmpdir / 'rel' / 'out'
        off_dir = self.tmpdir / 'off' / 'out'
        on_dir = self.tmpdir / 'on' / 'out'
        for d in (rel_dir, off_dir, on_dir):
            (d / 'features' / 'G1').mkdir(parents=True)

        g = 'G1'
        tsv_rel_off = TSV_HEADER + _make_row('P1', 'EC', 'EC:1.1.1.1', '0.40')
        tsv_on = TSV_HEADER + _make_row('P1', 'EC', 'EC:1.1.1.1', '0.80')

        (rel_dir / f'{g}.integrated.tsv').write_text(tsv_rel_off, encoding='utf-8')
        (off_dir / f'{g}.integrated.tsv').write_text(tsv_rel_off, encoding='utf-8')
        (on_dir / f'{g}.integrated.tsv').write_text(tsv_on, encoding='utf-8')

        for suffix in ('.cohort.json', '.learned.json', '.provenance.json', '.quality.json', '.rescues.tsv', '.suggestions.tsv'):
            (rel_dir / f'{g}.integrated.tsv{suffix}').write_text('{"ok":true}\n', encoding='utf-8')
            (off_dir / f'{g}.integrated.tsv{suffix}').write_text('{"ok":true}\n', encoding='utf-8')

        (rel_dir / 'features' / g / 'rows.tsv').write_text('col1\n1\n', encoding='utf-8')
        (off_dir / 'features' / g / 'rows.tsv').write_text('col1\n1\n', encoding='utf-8')

        (rel_dir / f'{g}.integrated.tsv.stages.json').write_text(
            json.dumps({'out': str(rel_dir), 'elapsed_seconds': 1.2, 'gaps': 5}),
            encoding='utf-8',
        )
        (off_dir / f'{g}.integrated.tsv.stages.json').write_text(
            json.dumps({'out': str(off_dir), 'elapsed_seconds': 3.4, 'gaps': 5}),
            encoding='utf-8',
        )

        cmp_out = self.tmpdir / 'cohort_cmp'
        rep = cohort.compare_cohort(
            self.tmpdir / 'rel',
            self.tmpdir / 'off',
            self.tmpdir / 'on',
            [g],
            None,
            cmp_out,
        )
        self.assertTrue(rep['rel_off_identical'])
        self.assertEqual(rep['genomes'][g]['pair_off_on']['gained_calls_by_type']['EC'], 1)

        # Test parse_time_v and _prepare_cell_dir resume behavior
        metrics = run_cell.parse_time_v(
            '\tElapsed (wall clock) time (h:mm:ss or m:ss): 1:05.50\n'
            '\tMaximum resident set size (kbytes): 512000\n'
        )
        self.assertEqual(metrics, {'wall_seconds': 65.5, 'max_rss_kb': 512000})

        cdir = self.tmpdir / 'cells_resume' / 'context-0'
        run_cell._prepare_cell_dir(cdir, resume=False)
        with self.assertRaises(FileExistsError):
            run_cell._prepare_cell_dir(cdir, resume=False)
        (cdir / 'receipt.json').write_text(json.dumps({'status': 'failed'}), encoding='utf-8')
        run_cell._prepare_cell_dir(cdir, resume=True)
        self.assertTrue(cdir.is_dir())
        backups = list((self.tmpdir / 'cells_resume').glob('context-0.failed-*'))
        self.assertEqual(len(backups), 1)


if __name__ == '__main__':
    unittest.main()
