#!/usr/bin/env python3
"""Unit tests for `benchmark/v3/stage1_conflict_ranking`."""
from __future__ import annotations

import argparse
import copy
import gzip
import json
import os
import shutil
import tempfile
import unittest
from pathlib import Path

from stage1_conflict_ranking import acting_recompute, cohort, evaluate, routes_check, run_cell

SCRATCH_ROOT = Path(os.environ.get('TMPDIR', '/home/leechuck/tmp/gspa-v3-agy/stage1-rawscore/tmp'))


class Stage1ConflictRankingTest(unittest.TestCase):
    def setUp(self) -> None:
        SCRATCH_ROOT.mkdir(parents=True, exist_ok=True)
        self.tmpdir = Path(tempfile.mkdtemp(prefix='test_s1c_', dir=str(SCRATCH_ROOT)))

    def tearDown(self) -> None:
        if self.tmpdir.exists():
            shutil.rmtree(self.tmpdir)

    def test_run_cell_arm_commands_context_contract_ec6(self) -> None:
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
        cand_jar = self.tmpdir / 'gspa-3.1.0-dev.jar'
        base_jar = self.tmpdir / 'gspa-3.1.0-base.jar'

        mock_args = argparse.Namespace(
            source='context',
            layout=layout_dir,
            reference=self.tmpdir / 'ref',
            jar=cand_jar,
            base_jar=base_jar,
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

        for source, expected_folder in (('context', '0'), ('contract', 'contract-0'), ('ec6', 'ec6-0')):
            mock_args.source = source
            self.assertEqual(run_cell.SOURCE_ARMS[source], ('rel', 'off', 'on'))
            self.assertEqual(run_cell.cell_folder_name(source, 0), expected_folder)
            cmd_rel, out_rel, _ = run_cell.command(mock_args, cell, 'rel', work_dir, scr_dir)
            cmd_off, out_off, _ = run_cell.command(mock_args, cell, 'off', work_dir, scr_dir)
            cmd_on, out_on, _ = run_cell.command(mock_args, cell, 'on', work_dir, scr_dir)

            self.assertEqual(out_rel, out_off)
            self.assertEqual(out_off, out_on)

            jar_idx_rel = cmd_rel.index('-jar') + 1
            jar_idx_off = cmd_off.index('-jar') + 1
            jar_idx_on = cmd_on.index('-jar') + 1
            self.assertEqual(cmd_rel[jar_idx_rel], str(base_jar))
            self.assertEqual(cmd_off[jar_idx_off], str(cand_jar))
            self.assertEqual(cmd_on[jar_idx_on], str(cand_jar))

            cmd_rel_with_cand = list(cmd_rel)
            cmd_rel_with_cand[jar_idx_rel] = str(cand_jar)
            self.assertEqual(cmd_rel_with_cand, cmd_off)

            for tok in run_cell.STAGE1_CONFLICT_FLAGS:
                if tok.startswith('--'):
                    self.assertNotIn(tok, cmd_rel)
                    self.assertNotIn(tok, cmd_off)
            self.assertEqual(cmd_off + run_cell.STAGE1_CONFLICT_FLAGS, cmd_on)

        mock_args.base_jar = None
        with self.assertRaises(ValueError):
            run_cell.command(mock_args, cell, 'rel', work_dir, scr_dir)

    def test_count_unique_candidates_and_build_ec6_plan(self) -> None:
        parts_root = self.tmpdir / 'parts'
        layout_dir = self.tmpdir / 'layout'
        layout_dir.mkdir()
        (layout_dir / 'GCA_000001.1.layout.tsv').write_text(
            'protein_id\tcontig\tstart\tend\tstrand\nP1\tC1\t1\t100\t+\n',
            encoding='utf-8',
        )
        for p in run_cell.DEFAULT_PREDICTORS:
            pdir = parts_root / p / 'GCA_000001.1'
            pdir.mkdir(parents=True)
            rows = [
                {'protein_id': 'P1', 'function_id': 'EC:1.1.1.1', 'raw_score': 0.90, 'type': 'EC'},
                {'protein_id': 'P1', 'function_id': 'EC:2.2.2.2', 'raw_score': 0.10, 'type': 'EC'},
            ]
            claims_file = pdir / 'claims.jsonl'
            claims_file.write_text(
                ''.join(json.dumps(r) + '\n' for r in rows),
                encoding='utf-8',
            )
            (pdir / 'part.json').write_text(
                json.dumps({
                    'claims': {
                        'claims': 2,
                        'sha256': run_cell.sha256_file(claims_file),
                    }
                }),
                encoding='utf-8',
            )

        out_dir = self.tmpdir / 'ec6_out'
        plan_doc = run_cell.build_ec6_plan(
            parts_root=parts_root,
            layout_dir=layout_dir,
            out_dir=out_dir,
            min_raw=0.05,
        )
        self.assertEqual(len(plan_doc['cells']), 1)
        cell0 = plan_doc['cells'][0]
        self.assertEqual(cell0['assembly'], 'GCA_000001.1')
        self.assertEqual(cell0['predictor'], 'ec6')
        self.assertEqual(cell0['claims'], 12)  # 6 predictors * 2 claims
        self.assertEqual(cell0['unique_candidates'], 2)  # 2 distinct (protein_id, function_id) keys

    def test_cohort_batch_inputs_workflow_keys(self) -> None:
        ref_dir = self.tmpdir / 'ref_files'
        ref_dir.mkdir()
        go_owl = ref_dir / 'go.owl'
        ec2go = ref_dir / 'ec2go.txt'
        cache_dir = ref_dir / 'reasoner-cache'
        cache_dir.mkdir()
        go_owl.write_text('owl', encoding='utf-8')
        ec2go.write_text('ec2go', encoding='utf-8')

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

        base_cfg_path = self.tmpdir / 'direct.json'
        base_cfg_path.write_text(
            json.dumps({
                'goOwlFile': str(go_owl),
                'ec2goFile': str(ec2go),
                'reasonerCacheDir': str(cache_dir),
                'lite': False,
                'gapPriorContextMode': 'organism',
            }),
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
                layout_dir=layout_dir,
            )
            wf = json.loads((arm_out / 'workflow.json').read_text(encoding='utf-8'))
            if arm == 'on':
                for k, v in cohort.STAGE1_CONFLICT_WORKFLOW_KEYS.items():
                    self.assertEqual(wf.get(k), v)
            else:
                for k in cohort.STAGE1_CONFLICT_WORKFLOW_KEYS:
                    self.assertNotIn(k, wf)

    def test_routes_check_workflow_config(self) -> None:
        opts = {
            '--go-owl': '/ref/go.owl',
            '--ec2go': '/ref/ec2go.txt',
            '--pathways': '/ref/pathways.tsv',
            '--modules': '/ref/modules.tsv',
            '--reasoner-cache': '/ref/cache',
            '--reaction-graph': '/ref/reactions.tsv',
            '--reaction-ec-aliases': '/ref/aliases.tsv',
            '--pathway-observations': '/ref/obs.jsonl',
        }
        man = {
            'genome_id': 'G1',
            'claims_path': '/ref/claims.jsonl',
            'taxon': 'NCBITaxon_123',
            'genome_layout_path': '/ref/layout.tsv',
        }
        wf = routes_check.build_r3_workflow_config(opts, man, self.tmpdir / 'r3')
        for k, v in cohort.STAGE1_CONFLICT_WORKFLOW_KEYS.items():
            self.assertEqual(wf.get(k), v)

    def test_acting_recompute_on_synthetic_bundle(self) -> None:
        cells_dir = self.tmpdir / 'cells'
        cell_dir = cells_dir / 'ec6-0'
        pair_dir = cell_dir / 'pair-off-on'
        pair_dir.mkdir(parents=True)

        (cell_dir / 'receipt.json').write_text(
            json.dumps({
                'source': 'ec6',
                'cell': {'index': 0, 'assembly': 'GCA_000006765.1', 'predictor': 'ec6'},
            }),
            encoding='utf-8',
        )
        (pair_dir / 'pair.json').write_text(json.dumps({'rows': 2}), encoding='utf-8')
        with gzip.open(pair_dir / 'labelled.tsv.gz', 'wt', encoding='utf-8') as fh:
            fh.write('protein_id\ttype\tfunction_id\tgo_aspect\tscore_a\tscore_b\n')
            fh.write('P1\tEC\tEC:1.1.1.1\t-\t0.45\t0.45\n')
            fh.write('P1\tEC\tEC:2.2.2.2\t-\t0.56\t0.05\n')

        pub_json = self.tmpdir / 'public.json'
        pub_json.write_text(
            json.dumps({
                'cases': [
                    {
                        'anomaly_id': 'A1',
                        'split': 'test',
                        'tier': 'A',
                        'locus': {
                            'candidates': [
                                {
                                    'function_id': 'EC:1.1.1.1',
                                    'max_raw_score': 0.90,
                                    'current_posterior': 0.45,
                                    'current_stage1_rank': 2,
                                },
                                {
                                    'function_id': 'EC:2.2.2.2',
                                    'max_raw_score': 0.10,
                                    'current_posterior': 0.56,
                                    'current_stage1_rank': 1,
                                },
                            ]
                        },
                    }
                ]
            }),
            encoding='utf-8',
        )
        truth_json = self.tmpdir / 'truth.json'
        truth_json.write_text(
            json.dumps({
                'entries': {
                    'A1': {
                        'split': 'test',
                        'tier': 'A',
                        'role': 'labelled',
                        'genome_id': 'GCA_000006765.1',
                        'protein_id': 'P1',
                        'truth_sources': ['fb_new'],
                        'positives': ['EC:1.1.1.1'],
                    }
                }
            }),
            encoding='utf-8',
        )

        res = acting_recompute.recompute_acting_agent(
            public_json=pub_json,
            truth_json=truth_json,
            cells_dir=cells_dir,
            out_dir=self.tmpdir / 'acting_out',
        )
        all_test = res['all_test']
        self.assertEqual(all_test['n_cases'], 1)
        self.assertEqual(all_test['raw_seq_correct'], 1)
        self.assertEqual(all_test['stage1_off_correct'], 0)
        self.assertEqual(all_test['stage1_on_correct'], 1)
        self.assertEqual(res['discordant_79_summary']['raw_wins_69']['on_correct'], 1)

    def test_decision_function_cases(self) -> None:
        self.assertIn('Decision rule (frozen)', evaluate.DECISION_RULE)

        good_slice = {
            'n_pairs': 20,
            'improved': 12,
            'harmed': 1,
            'discordant': 13,
            'p_improve': evaluate.sign_test_one_sided_p(12, 13),
            'p_harm': evaluate.sign_test_one_sided_p(1, 13),
        }
        base_summary = {
            'identity_checks': {
                'price_context_all_rel_equals_off': True,
                'price_contract_all_rel_equals_off': True,
                'price_ec6_all_rel_equals_off': True,
                'cohort_all_rel_equals_off': True,
            },
            'm1_all_identical': True,
            'off_equals_rel': True,
            'route_parity': {'checked': True, 'all_ok': True},
            'failures': [],
            'overall': dict(good_slice),
            'independent': dict(good_slice),
            'test_all': dict(good_slice),
            'test_independent': dict(good_slice),
            'by_claim_set': {'ec6': dict(good_slice), 'clean': dict(good_slice), 'diamond': dict(good_slice)},
            'by_label_set': {'price148': dict(good_slice), 'fb_new': dict(good_slice)},
            'by_group': {'price': dict(good_slice), 'cohort': dict(good_slice)},
            'cohort_go_summary': [
                {'claim_set': 'cohort_homology', 'call_gained': 0, 'call_lost': 0, 'top1_gained': 0, 'top1_lost': 0}
            ],
            'experimental_negatives': {'gained_call': 0, 'all_clear': True},
            'unconfirmed_ec_calls_created': [{'protein_id': 'P1', 'ec': '9.9.9.9'}],
            'runtime_memory': {
                'price_median_wall_ratio': 1.01,
                'price_median_rss_ratio': 1.00,
            },
        }

        d_on = evaluate.decide(base_summary)
        self.assertEqual(d_on, 'default on')
        self.assertEqual(d_on['recommendation'], 'default on')
        self.assertTrue(all(d_on['conditions'].values()))

        # Switch when held-out test_all does not pass sign test
        test_bad = copy.deepcopy(base_summary)
        test_bad['test_all'] = {
            'n_pairs': 10,
            'improved': 2,
            'harmed': 2,
            'discordant': 4,
            'p_improve': evaluate.sign_test_one_sided_p(2, 4),
            'p_harm': evaluate.sign_test_one_sided_p(2, 4),
        }
        d_test = evaluate.decide(test_bad)
        self.assertEqual(d_test, 'switch')
        self.assertFalse(d_test['conditions']['3_overall_improved_gt_harmed_p_le_0_05'])

        # Not ready when price_ec6 M1 fails
        ec6_m1_bad = copy.deepcopy(base_summary)
        ec6_m1_bad['identity_checks']['price_ec6_all_rel_equals_off'] = False
        d_m1 = evaluate.decide(ec6_m1_bad)
        self.assertEqual(d_m1, 'not ready')
        self.assertFalse(d_m1['conditions']['1_m1_off_equals_rel'])


if __name__ == '__main__':
    unittest.main()
