#!/usr/bin/env python3
"""Unit tests for `benchmark/v3/operon_regression`."""
from __future__ import annotations

import argparse
import copy
import csv
import json
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from operon_regression import cohort, compare, evaluate, goboost_identity, routes_check, run_cell

SCRATCH_ROOT = Path(os.environ.get('TMPDIR', '/home/leechuck/tmp/gspa-v3-agy/operon-regression-goboost/tmp'))
REPO_ROOT = Path(__file__).resolve().parents[3]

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


class OperonRegressionTest(unittest.TestCase):
    def setUp(self) -> None:
        SCRATCH_ROOT.mkdir(parents=True, exist_ok=True)
        self.tmpdir = Path(tempfile.mkdtemp(prefix='test_opreg_', dir=str(SCRATCH_ROOT)))

    def tearDown(self) -> None:
        if self.tmpdir.exists():
            shutil.rmtree(self.tmpdir)

    def test_run_cell_arm_commands_rel_off_on_and_no_gapfix_flag(self) -> None:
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

        for source in ('context', 'contract'):
            mock_args.source = source
            self.assertEqual(run_cell.SOURCE_ARMS[source], ('rel', 'off', 'on'))
            cmd_rel, out_rel, _ = run_cell.command(mock_args, cell, 'rel', work_dir, scr_dir)
            cmd_off, out_off, _ = run_cell.command(mock_args, cell, 'off', work_dir, scr_dir)
            cmd_on, out_on, _ = run_cell.command(mock_args, cell, 'on', work_dir, scr_dir)

            self.assertEqual(out_rel, out_off)
            self.assertEqual(out_off, out_on)

            # rel uses base_jar; off and on use candidate jar
            jar_idx_rel = cmd_rel.index('-jar') + 1
            jar_idx_off = cmd_off.index('-jar') + 1
            jar_idx_on = cmd_on.index('-jar') + 1
            self.assertEqual(cmd_rel[jar_idx_rel], str(base_jar))
            self.assertEqual(cmd_off[jar_idx_off], str(cand_jar))
            self.assertEqual(cmd_on[jar_idx_on], str(cand_jar))

            # Aside from the jar path, rel and off commands are identical
            cmd_rel_with_cand = list(cmd_rel)
            cmd_rel_with_cand[jar_idx_rel] = str(cand_jar)
            self.assertEqual(cmd_rel_with_cand, cmd_off)

            # No arm passes --gap-prior-ec-namespace-fix
            for cmd in (cmd_rel, cmd_off, cmd_on):
                self.assertNotIn('--gap-prior-ec-namespace-fix', cmd)

            # off has no operon flag; on appends exactly OPERON_FLAGS
            for tok in run_cell.OPERON_FLAGS:
                if tok.startswith('--'):
                    self.assertNotIn(tok, cmd_rel)
                    self.assertNotIn(tok, cmd_off)
            self.assertEqual(cmd_off + run_cell.OPERON_FLAGS, cmd_on)

        # Missing base_jar for rel raises ValueError
        mock_args.base_jar = None
        with self.assertRaises(ValueError):
            run_cell.command(mock_args, cell, 'rel', work_dir, scr_dir)

    def test_cohort_batch_inputs_workflow_keys_and_gap_keys_untouched(self) -> None:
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

        # 1. Base config without gapPriorEcNamespaceFix -> never added by any arm
        base_cfg_path = self.tmpdir / 'direct.json'
        base_cfg_path.write_text(
            json.dumps({
                'goOwlFile': str(go_owl),
                'ec2goFile': str(ec2go),
                'reasonerCacheDir': str(cache_dir),
                'lite': False,
                'gapPriorContextMode': 'organism',
                'provenanceFile': 'enabled',
                'suggestionsOut': 'enabled',
                'featureExportDir': '/old/features',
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
            )
            wf = json.loads((arm_out / 'workflow.json').read_text(encoding='utf-8'))
            self.assertEqual(wf['featureExportDir'], str(arm_out / 'out' / 'features'))
            self.assertEqual(wf['gapPriorContextMode'], 'organism')
            self.assertNotIn('gapPriorEcNamespaceFix', wf)

            if arm == 'on':
                for k, v in cohort.OPERON_WORKFLOW_KEYS.items():
                    self.assertEqual(wf.get(k), v)
            else:
                for k in cohort.OPERON_WORKFLOW_KEYS:
                    self.assertNotIn(k, wf)

        # 2. If base_config already has gapPriorEcNamespaceFix, it is left untouched (never popped)
        base_cfg_with_gap = self.tmpdir / 'direct_with_gap.json'
        base_cfg_with_gap.write_text(
            json.dumps({
                'goOwlFile': str(go_owl),
                'ec2goFile': str(ec2go),
                'reasonerCacheDir': str(cache_dir),
                'gapPriorEcNamespaceFix': True,
            }),
            encoding='utf-8',
        )
        for arm in ('rel', 'off', 'on'):
            arm_out = self.tmpdir / f'batch_keep_gap_{arm}'
            cohort.build_batch_inputs(
                base_config_path=base_cfg_with_gap,
                cohort_manifest_path=cohort_man,
                claims_dir=claims_dir,
                claims_pattern='{g}.claims.jsonl',
                gaps_dir=gaps_dir,
                arm=arm,
                out_dir=arm_out,
            )
            wf = json.loads((arm_out / 'workflow.json').read_text(encoding='utf-8'))
            self.assertIs(wf.get('gapPriorEcNamespaceFix'), True)

    def test_fb_new_loading_and_protein_id_pooling(self) -> None:
        # Test against real operon registry in repository (643 fb_new loci, 1 experimental negative)
        self.assertTrue(evaluate.DEFAULT_OPERON_REGISTRY.is_file())
        real_fb_new = evaluate.load_fb_new_labels(evaluate.DEFAULT_OPERON_REGISTRY)
        self.assertEqual(len(real_fb_new), 643)
        self.assertTrue(all(ls == 'fb_new' for ls, _, _, _ in real_fb_new))

        real_negs = evaluate.load_experimental_negatives(evaluate.DEFAULT_OPERON_REGISTRY)
        self.assertEqual(len(real_negs), 1)
        self.assertEqual(real_negs[0]['protein_id'], 'AAK40712.1')
        self.assertEqual(real_negs[0]['function_id'], 'GO:0004829')

        # Test synthetic registry + gap-fix label pooling
        p148 = self.tmpdir / 'price149.tsv'
        p148.write_text(
            'price_entry\thost_assembly\tproteome_protein_id\tground_truth_ecs\n'
            'E1\tG_PRICE\tP_P148\t1.1.1.1\n',
            encoding='utf-8',
        )
        p_sp = self.tmpdir / 'price_sp.tsv'
        p_sp.write_text(
            'genome_id\tprotein_id\tfunction_id\ttier\n'
            'G_PRICE\tP_SP\tEC:1.2.3.4\texperimental\n',
            encoding='utf-8',
        )
        c_lab = self.tmpdir / 'cohort_labels.tsv'
        c_lab.write_text(
            'genome_id\tprotein_id\tfunction_id\ttier\n'
            'G_COHORT\tCP1\tEC:4.1.2.13\texperimental\n',
            encoding='utf-8',
        )
        reg = self.tmpdir / 'loci.json'
        reg.write_text(
            json.dumps({
                'loci': {
                    'loc1': {
                        'locus_id': 'loc1',
                        'genome': 'G_PRICE',
                        'protein_id': 'P_FB_NEW',
                        'ec': '2.7.2.4',
                        'label_set': 'fb_new',
                        'group': 'price',
                    },
                    'loc_incomplete': {
                        'locus_id': 'loc_incomplete',
                        'genome': 'G_PRICE',
                        'protein_id': 'P_FB_PARTIAL',
                        'ec': '2.7.2.-',
                        'label_set': 'fb_new',
                        'group': 'price',
                    },
                    'loc_other': {
                        'locus_id': 'loc_other',
                        'genome': 'G_PRICE',
                        'protein_id': 'P_OTHER',
                        'ec': '3.1.1.1',
                        'label_set': 'price148',
                        'group': 'price',
                    },
                },
                'negatives': [
                    {
                        'genome': 'G_PRICE',
                        'protein_id': 'P_NEG',
                        'function_id': 'GO:0004829',
                        'evidence': 'IDA',
                        'reference': 'PMID:15240874',
                    }
                ],
            }),
            encoding='utf-8',
        )

        fb_rows = evaluate.load_fb_new_labels(reg)
        self.assertEqual(fb_rows, [('fb_new', 'G_PRICE', 'P_FB_NEW', '2.7.2.4')])

        pids_json = self.tmpdir / 'protein_ids.json'
        rc = evaluate.main([
            '--write-protein-ids',
            '--price148-manifest', str(p148),
            '--price-swissprot', str(p_sp),
            '--cohort-labels', str(c_lab),
            '--operon-registry', str(reg),
            '--out', str(pids_json),
        ])
        self.assertEqual(rc, 0)
        pids_map = json.loads(pids_json.read_text(encoding='utf-8'))
        self.assertEqual(
            pids_map,
            {
                'G_COHORT': ['CP1'],
                'G_PRICE': ['P_FB_NEW', 'P_NEG', 'P_P148', 'P_SP'],
            },
        )

    def test_decision_function_cases(self) -> None:
        self.assertIn('Decision rule (frozen)', evaluate.DECISION_RULE)

        good_slice = {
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
                'cohort_all_rel_equals_off': True,
            },
            'm1_all_identical': True,
            'off_equals_rel': True,
            'route_parity': {'checked': True, 'all_ok': True},
            'failures': [],
            'overall': dict(good_slice),
            'independent': dict(good_slice),
            'by_claim_set': {'clean': dict(good_slice), 'diamond': dict(good_slice)},
            'by_label_set': {'price148': dict(good_slice), 'fb_new': dict(good_slice)},
            'by_group': {'price': dict(good_slice), 'cohort': dict(good_slice)},
            'cohort_go_summary': [
                {'claim_set': 'cohort_homology', 'call_gained': 0, 'call_lost': 0, 'top1_gained': 0, 'top1_lost': 0}
            ],
            'experimental_negatives': {'gained_call': 0, 'all_clear': True},
            'unconfirmed_ec_calls_created': [{'protein_id': 'P1', 'ec': '9.9.9.9'}],  # 1 <= 12 - 1 = 11
            'runtime_memory': {
                'price_median_wall_ratio': 1.04,
                'price_median_rss_ratio': 1.01,
            },
        }

        # 1. Default on (conditions 1-7 all pass)
        d_on = evaluate.decide(base_summary)
        self.assertEqual(d_on, 'default on')
        self.assertEqual(d_on['recommendation'], 'default on')
        self.assertTrue(all(d_on['conditions'].values()))

        # 2. Switch on runtime (> 1.20x)
        rt_bad = copy.deepcopy(base_summary)
        rt_bad['runtime_memory']['price_median_wall_ratio'] = 1.25
        d_rt = evaluate.decide(rt_bad)
        self.assertEqual(d_rt, 'switch')
        self.assertEqual(d_rt['recommendation'], 'switch')
        self.assertFalse(d_rt['conditions']['7_price_median_wall_and_rss_ratio_le_1_20'])

        # 3. Switch on harm (e.g. significant harm p_harm <= 0.05 in independent pool or a claim set)
        harm_bad = copy.deepcopy(base_summary)
        harm_bad['independent'] = {
            'improved': 1,
            'harmed': 10,
            'discordant': 11,
            'p_improve': evaluate.sign_test_one_sided_p(1, 11),
            'p_harm': evaluate.sign_test_one_sided_p(10, 11),
        }
        d_harm = evaluate.decide(harm_bad)
        self.assertEqual(d_harm, 'switch')
        self.assertEqual(d_harm['recommendation'], 'switch')
        self.assertFalse(d_harm['conditions']['4_no_significant_harm_p_le_0_05'])

        # 4. Switch when an experimental negative gains a call
        neg_bad = copy.deepcopy(base_summary)
        neg_bad['experimental_negatives']['gained_call'] = 1
        d_neg = evaluate.decide(neg_bad)
        self.assertEqual(d_neg, 'switch')
        self.assertFalse(d_neg['conditions']['5_no_go_net_loss_and_no_negative_gained_call'])

        # 5. Blocked / not ready when off != rel (Condition 1 fails)
        rel_bad = copy.deepcopy(base_summary)
        rel_bad['m1_all_identical'] = False
        rel_bad['off_equals_rel'] = False
        d_rel = evaluate.decide(rel_bad)
        self.assertEqual(d_rel, 'not ready')
        self.assertEqual(d_rel, 'blocked')
        self.assertEqual(d_rel['recommendation'], 'not ready')
        self.assertFalse(d_rel['conditions']['1_m1_off_equals_rel'])

        # 6. Empty summary -> 'not ready', all conditions fail on missing evidence
        d_empty = evaluate.decide({})
        self.assertEqual(d_empty, 'not ready')
        self.assertEqual(d_empty['recommendation'], 'not ready')
        self.assertFalse(any(d_empty['conditions'].values()))

        # 7. Condition 1 fails ('not ready') if any of Price context, Price contract, or cohort M1 is missing
        for missing_key in (
            'price_context_all_rel_equals_off',
            'price_contract_all_rel_equals_off',
            'cohort_all_rel_equals_off',
        ):
            m1_missing = copy.deepcopy(base_summary)
            del m1_missing['identity_checks'][missing_key]
            d_m1_miss = evaluate.decide(m1_missing)
            self.assertEqual(d_m1_miss, 'not ready')
            self.assertFalse(d_m1_miss['conditions']['1_m1_off_equals_rel'])

        # 8. Condition 2 fails ('not ready') if route parity is missing or unchecked
        routes_missing = copy.deepcopy(base_summary)
        del routes_missing['route_parity']
        d_routes_miss = evaluate.decide(routes_missing)
        self.assertEqual(d_routes_miss, 'not ready')
        self.assertFalse(d_routes_miss['conditions']['2_m6_routes_and_no_failures'])

        routes_unchecked = copy.deepcopy(base_summary)
        routes_unchecked['route_parity'] = {'checked': False, 'all_ok': None, 'path': None}
        d_routes_unchk = evaluate.decide(routes_unchecked)
        self.assertEqual(d_routes_unchk, 'not ready')
        self.assertFalse(d_routes_unchk['conditions']['2_m6_routes_and_no_failures'])

        # 9. M1 + routes present, but overall missing -> 'switch', with reason naming 'overall'
        no_overall = copy.deepcopy(base_summary)
        del no_overall['overall']
        d_no_overall = evaluate.decide(no_overall)
        self.assertEqual(d_no_overall, 'switch')
        self.assertEqual(d_no_overall['recommendation'], 'switch')
        self.assertTrue(d_no_overall['conditions']['1_m1_off_equals_rel'])
        self.assertTrue(d_no_overall['conditions']['2_m6_routes_and_no_failures'])
        self.assertFalse(d_no_overall['conditions']['3_overall_improved_gt_harmed_p_le_0_05'])
        self.assertTrue(any('overall' in r for r in d_no_overall['reasons']))

        only_m1_and_routes = {
            'identity_checks': {
                'price_context_all_rel_equals_off': True,
                'price_contract_all_rel_equals_off': True,
                'cohort_all_rel_equals_off': True,
            },
            'route_parity': {'checked': True, 'all_ok': True},
        }
        d_only_m1_routes = evaluate.decide(only_m1_and_routes)
        self.assertEqual(d_only_m1_routes, 'switch')
        self.assertTrue(d_only_m1_routes['conditions']['1_m1_off_equals_rel'])
        self.assertTrue(d_only_m1_routes['conditions']['2_m6_routes_and_no_failures'])
        for cond_key in (
            '3_overall_improved_gt_harmed_p_le_0_05',
            '4_no_significant_harm_p_le_0_05',
            '5_no_go_net_loss_and_no_negative_gained_call',
            '6_unconfirmed_calls_le_net_improved',
            '7_price_median_wall_and_rss_ratio_le_1_20',
        ):
            self.assertFalse(d_only_m1_routes['conditions'][cond_key])

        # 10. Each of Conditions 4-7 fails ('switch') when its required input is missing, naming the missing input
        for field_name, cond_key in (
            ('independent', '4_no_significant_harm_p_le_0_05'),
            ('by_claim_set', '4_no_significant_harm_p_le_0_05'),
            ('by_label_set', '4_no_significant_harm_p_le_0_05'),
            ('by_group', '4_no_significant_harm_p_le_0_05'),
            ('cohort_go_summary', '5_no_go_net_loss_and_no_negative_gained_call'),
            ('experimental_negatives', '5_no_go_net_loss_and_no_negative_gained_call'),
            ('unconfirmed_ec_calls_created', '6_unconfirmed_calls_le_net_improved'),
            ('runtime_memory', '7_price_median_wall_and_rss_ratio_le_1_20'),
        ):
            sub_s = copy.deepcopy(base_summary)
            del sub_s[field_name]
            d_sub = evaluate.decide(sub_s)
            self.assertEqual(d_sub, 'switch', msg=f'expected switch when missing {field_name}')
            self.assertFalse(d_sub['conditions'][cond_key], msg=f'expected {cond_key}=False when missing {field_name}')
            self.assertTrue(
                any(field_name in r for r in d_sub['reasons']),
                msg=f'expected reason naming {field_name!r}, got {d_sub["reasons"]}',
            )

    def test_timing_cell_without_rel_off_equals_rel_none_and_excluded_from_m1(self) -> None:
        layout_dir = self.tmpdir / 'layout'
        layout_dir.mkdir()
        (layout_dir / 'report.json').write_text(
            json.dumps({'assemblies': {'G_PRICE': {'taxid': 12345}}}),
            encoding='utf-8',
        )
        (layout_dir / 'G_PRICE.layout.tsv').write_text(
            'protein_id\tcontig\tstart\tend\tstrand\n',
            encoding='utf-8',
        )
        plan_file = self.tmpdir / 'plan.json'
        plan_file.write_text(
            json.dumps({
                'layout': str(layout_dir),
                'cells': [
                    {
                        'index': 0,
                        'assembly': 'G_PRICE',
                        'predictor': 'clean',
                        'part': str(self.tmpdir / 'part0'),
                        'claims': 2,
                    }
                ],
            }),
            encoding='utf-8',
        )
        cand_jar = self.tmpdir / 'cand.jar'
        base_jar = self.tmpdir / 'base.jar'
        cand_jar.write_text('cand', encoding='utf-8')
        base_jar.write_text('base', encoding='utf-8')

        # 3.0.x release receipt with a legacy hash that does NOT match the gap-fix default 'off' output
        rel_3_0_receipt = self.tmpdir / 'release_3_0_receipt.json'
        rel_3_0_receipt.write_text(
            json.dumps({
                'arms': {
                    'gaps': {
                        'output_sha256': '0000000000000000000000000000000000000000000000000000000000000000',
                    }
                }
            }),
            encoding='utf-8',
        )

        tsv_off = (
            TSV_HEADER
            + _make_row('P1', 'EC', 'EC:1.1.1.1', '0.40')
            + _make_row('P2', 'EC', 'EC:1.1.1.2', '0.40')
        )
        tsv_on = (
            TSV_HEADER
            + _make_row('P1', 'EC', 'EC:1.1.1.1', '0.85')
            + _make_row('P2', 'EC', 'EC:1.1.1.2', '0.40')
        )

        def fake_subprocess_run(cmd, stdout=None, stderr=None, timeout=None):
            man_idx = cmd.index('--batch-manifest') + 1
            arm_dir = Path(cmd[man_idx]).parent
            out_path = arm_dir / 'G_PRICE.integrated.tsv'
            is_on = '--operon-ec-prior' in cmd
            out_path.write_text(tsv_on if is_on else tsv_off, encoding='utf-8')
            (Path(str(out_path) + '.stages.json')).write_text(
                json.dumps({'elapsed_seconds': 1.0}),
                encoding='utf-8',
            )
            (Path(str(out_path) + '.gaps.jsonl')).write_text('{}\n', encoding='utf-8')
            (arm_dir / 'resources.txt').write_text(
                '\tElapsed (wall clock) time (h:mm:ss or m:ss): 0:10.00\n'
                '\tMaximum resident set size (kbytes): 100000\n',
                encoding='utf-8',
            )
            if is_on:
                (Path(str(out_path) + '.operon-ec-prior.json')).write_text(
                    json.dumps({'enabled': True, 'boosted': [{'protein_id': 'P1', 'ec': '1.1.1.1'}]}),
                    encoding='utf-8',
                )
            return subprocess.CompletedProcess(cmd, 0)

        timing_out = self.tmpdir / 'timing_cells'
        args_timing = argparse.Namespace(
            source='context',
            plan=plan_file,
            index=0,
            arms=['off', 'on'],
            layout=layout_dir,
            reference=self.tmpdir / 'ref',
            jar=cand_jar,
            base_jar=None,
            inputs=self.tmpdir / 'inputs',
            orthogroups=self.tmpdir / 'orthogroups.tsv',
            pathway_groups=self.tmpdir / 'pathway-groups.tsv',
            reaction_graph=self.tmpdir / 'seed_reactions.tsv',
            reaction_aliases=self.tmpdir / 'aliases.tsv',
            model=self.tmpdir / 'model_logistic.json',
            model_gbdt=self.tmpdir / 'model_gbdt.json',
            layout_metadata=None,
            manifest=None,
            release_receipt=rel_3_0_receipt,
            protein_ids=None,
            heap='24g',
            timeout=60,
            scratch=self.tmpdir / 'scratch_timing',
            out=timing_out,
            feature_export=False,
            resume=False,
        )

        with mock.patch('operon_regression.run_cell.subprocess.run', side_effect=fake_subprocess_run):
            rc = run_cell.run_cell(args_timing)
        self.assertEqual(rc, 0)

        rec = json.loads((timing_out / 'context-0' / 'receipt.json').read_text(encoding='utf-8'))
        self.assertEqual(rec['status'], 'complete')
        self.assertIsNone(rec['off_equals_rel'])
        self.assertIsNone(rec['arms']['off']['off_equals_rel'])
        self.assertIsNone(rec['arms']['off']['release_identical'])
        self.assertIsNone(rec['release_identical'].get('off'))
        # Archived 3.0.x comparison is recorded only as informational release_3_0_identical
        self.assertIs(rec['release_3_0_identical'], False)
        self.assertIs(rec['arms']['off']['release_3_0_identical'], False)

        # Timing cell discovered by evaluate never enters M1
        t_entries, t_failures = evaluate._discover_price_cells(timing_out)
        self.assertEqual(len(t_failures), 0)
        self.assertEqual(len(t_entries), 1)
        self.assertTrue(t_entries[0]['is_timing'])
        self.assertIsNone(t_entries[0]['release_identical'])

        t_rt = evaluate._summarize_entry_ratios(t_entries, t_failures)
        self.assertEqual(t_rt['cells'], 1)
        self.assertEqual(t_rt['m1_checked'], 0)
        self.assertEqual(t_rt['m1_identical'], 0)
        self.assertEqual(t_rt['m1_mismatched'], 0)
        self.assertEqual(t_rt['m1_unchecked'], 0)

        # Evaluating a directory with only timing cells must NOT satisfy M1 -> 'not ready'
        eval_timing_only = evaluate.evaluate(
            cells_dir=timing_out,
            cohort_dir=None,
            price148_manifest=None,
            price_swissprot=None,
            cohort_labels=None,
            out_dir=self.tmpdir / 'eval_timing_only',
            operon_registry=None,
        )
        self.assertIsNone(eval_timing_only['identity_checks']['price_context_all_rel_equals_off'])
        self.assertFalse(eval_timing_only['m1_all_identical'])
        self.assertEqual(eval_timing_only['decision'], 'not ready')
        self.assertFalse(eval_timing_only['decision']['conditions']['1_m1_off_equals_rel'])

        # Main cell with rel + off + on: off_equals_rel is True even when 3.0.x release_receipt differs
        main_out = self.tmpdir / 'main_cells'
        args_main = copy.deepcopy(args_timing)
        args_main.arms = ['rel', 'off', 'on']
        args_main.base_jar = base_jar
        args_main.out = main_out
        args_main.scratch = self.tmpdir / 'scratch_main'
        with mock.patch('operon_regression.run_cell.subprocess.run', side_effect=fake_subprocess_run):
            rc_main = run_cell.run_cell(args_main)
        self.assertEqual(rc_main, 0)
        rec_main = json.loads((main_out / 'context-0' / 'receipt.json').read_text(encoding='utf-8'))
        self.assertEqual(rec_main['status'], 'complete')
        self.assertIs(rec_main['off_equals_rel'], True)
        self.assertIs(rec_main['release_3_0_identical'], False)

    def test_synthetic_receipt_off_equals_rel_and_cohort_compare(self) -> None:
        # Test slim_operon_report keeps only scalars + count of boosted records
        op_file = self.tmpdir / 'test.operon-ec-prior.json'
        op_file.write_text(
            json.dumps({
                'enabled': True,
                'window_mode': 'bp',
                'window_bp': 5000,
                'weight': 1.5,
                'competition': 'exclusive',
                'competition_margin': 'Infinity',
                'eligible_proteins': 10,
                'queries_with_neighbor_match': 3,
                'boosted_pairs': 2,
                'boosted': [
                    {'protein_id': 'P1', 'ec': '1.1.1.1'},
                    {'protein_id': 'P2', 'ec': '2.2.2.2'},
                ],
            }),
            encoding='utf-8',
        )
        slim = run_cell.slim_operon_report(op_file)
        self.assertIsNotNone(slim)
        assert slim is not None
        self.assertNotIn('boosted', slim)
        self.assertEqual(slim['boosted_count'], 2)
        self.assertEqual(slim['competition_margin'], 'Infinity')

        # Test cohort.compare_cohort records rel_off_identical, off_equals_rel, and slimmed operon report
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
        shutil.copyfile(op_file, on_dir / f'{g}.integrated.tsv.operon-ec-prior.json')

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
        self.assertTrue(rep['off_equals_rel'])
        self.assertEqual(rep['genomes'][g]['operon_ec_prior']['boosted_count'], 2)
        self.assertTrue((cmp_out / g / 'operon-ec-prior.json').is_file())

    def test_end_to_end_evaluate_with_fb_new_exclusion_negatives_and_decision(self) -> None:
        cells_dir = self.tmpdir / 'cells'
        cohort_dir = self.tmpdir / 'cohort'
        eval_out = self.tmpdir / 'eval_out'

        # Create synthetic label files: 4 independent Price labels, 2 fb_new Price labels, 1 Cohort EC + 1 Cohort GO label
        p148 = self.tmpdir / 'price149.tsv'
        p148.write_text(
            'price_entry\thost_assembly\tproteome_protein_id\tground_truth_ecs\n'
            'E1\tG_PRICE\tP1\t1.1.1.1\n'
            'E2\tG_PRICE\tP2\t1.1.1.2\n'
            'E3\tG_PRICE\tP3\t1.1.1.3\n',
            encoding='utf-8',
        )
        p_sp = self.tmpdir / 'price_sp.tsv'
        p_sp.write_text(
            'genome_id\tprotein_id\tfunction_id\ttier\n'
            'G_PRICE\tP4\tEC:1.2.3.4\texperimental\n',
            encoding='utf-8',
        )
        c_lab = self.tmpdir / 'cohort_labels.tsv'
        c_lab.write_text(
            'genome_id\tprotein_id\tfunction_id\ttier\n'
            'G_COHORT\tCP1\tEC:4.1.2.13\texperimental\n'
            'G_COHORT\tCP1\tGO:0004332\texperimental\n',
            encoding='utf-8',
        )
        reg = self.tmpdir / 'loci.json'
        reg.write_text(
            json.dumps({
                'loci': {
                    'fb1': {
                        'locus_id': 'fb1',
                        'genome': 'G_PRICE',
                        'protein_id': 'P_FB1',
                        'ec': '2.7.2.4',
                        'label_set': 'fb_new',
                        'group': 'price',
                    },
                    'fb2': {
                        'locus_id': 'fb2',
                        'genome': 'G_PRICE',
                        'protein_id': 'P_FB2',
                        'ec': '2.7.2.8',
                        'label_set': 'fb_new',
                        'group': 'price',
                    },
                },
                'negatives': [
                    {
                        'genome': 'G_PRICE',
                        'protein_id': 'P_NEG',
                        'function_id': 'GO:0004829',
                        'evidence': 'IDA',
                        'reference': 'PMID:15240874',
                    }
                ],
            }),
            encoding='utf-8',
        )

        # Synthetic Price cell (context-0, clean on G_PRICE): all 4 independent + 2 fb_new improve; negative stays at 0.10
        c0_dir = cells_dir / 'context-0'
        c0_dir.mkdir(parents=True)
        pa = self.tmpdir / 'price_a.tsv'
        pb = self.tmpdir / 'price_b.tsv'
        pa.write_text(
            TSV_HEADER
            + _make_row('P1', 'EC', 'EC:1.1.1.1', '0.35')
            + _make_row('P2', 'EC', 'EC:1.1.1.2', '0.35')
            + _make_row('P3', 'EC', 'EC:1.1.1.3', '0.35')
            + _make_row('P4', 'EC', 'EC:1.2.3.4', '0.35')
            + _make_row('P_FB1', 'EC', 'EC:2.7.2.4', '0.30')
            + _make_row('P_FB2', 'EC', 'EC:2.7.2.8', '0.30')
            + _make_row('P_NEG', 'GO', 'GO:0004829', '0.10', aspect='F'),
            encoding='utf-8',
        )
        pb.write_text(
            TSV_HEADER
            + _make_row('P1', 'EC', 'EC:1.1.1.1', '0.85')
            + _make_row('P2', 'EC', 'EC:1.1.1.2', '0.85')
            + _make_row('P3', 'EC', 'EC:1.1.1.3', '0.85')
            + _make_row('P4', 'EC', 'EC:1.2.3.4', '0.85')
            + _make_row('P_FB1', 'EC', 'EC:2.7.2.4', '0.80')
            + _make_row('P_FB2', 'EC', 'EC:2.7.2.8', '0.80')
            + _make_row('P_NEG', 'GO', 'GO:0004829', '0.10', aspect='F'),
            encoding='utf-8',
        )
        pair_sum = compare.compare_pair(
            pa, pb, c0_dir / 'pair-off-on', {'P1', 'P2', 'P3', 'P4', 'P_FB1', 'P_FB2', 'P_NEG'}
        )
        (c0_dir / 'receipt.json').write_text(
            json.dumps({
                'schema': run_cell.SCHEMA,
                'source': 'context',
                'index': 0,
                'status': 'complete',
                'off_equals_rel': True,
                'cell': {'index': 0, 'assembly': 'G_PRICE', 'predictor': 'clean', 'claims': 7},
                'arms': {
                    'rel': {
                        'returncode': 0,
                        'candidate_universe_preserved': True,
                        'wall_seconds': 10.0,
                        'max_rss_kb': 100000,
                    },
                    'off': {
                        'returncode': 0,
                        'candidate_universe_preserved': True,
                        'off_equals_rel': True,
                        'release_identical': True,
                        'wall_seconds': 10.0,
                        'max_rss_kb': 100000,
                    },
                    'on': {
                        'returncode': 0,
                        'candidate_universe_preserved': True,
                        'wall_seconds': 10.5,
                        'max_rss_kb': 102000,
                    },
                },
                'pairs': {'pair-off-on': pair_sum},
                'release_identical': {'off': True},
            }),
            encoding='utf-8',
        )

        # Synthetic Price contract cell (contract-0, diamond on G_PRICE)
        con0_dir = cells_dir / 'contract-0'
        con0_dir.mkdir(parents=True)
        pair_sum_con = compare.compare_pair(
            pa, pb, con0_dir / 'pair-off-on', {'P1', 'P2', 'P3', 'P4', 'P_FB1', 'P_FB2', 'P_NEG'}
        )
        (con0_dir / 'receipt.json').write_text(
            json.dumps({
                'schema': run_cell.SCHEMA,
                'source': 'contract',
                'index': 0,
                'status': 'complete',
                'off_equals_rel': True,
                'cell': {'index': 0, 'assembly': 'G_PRICE', 'predictor': 'diamond', 'claims': 7},
                'arms': {
                    'rel': {
                        'returncode': 0,
                        'candidate_universe_preserved': True,
                        'wall_seconds': 10.0,
                        'max_rss_kb': 100000,
                    },
                    'off': {
                        'returncode': 0,
                        'candidate_universe_preserved': True,
                        'off_equals_rel': True,
                        'release_identical': True,
                        'wall_seconds': 10.0,
                        'max_rss_kb': 100000,
                    },
                    'on': {
                        'returncode': 0,
                        'candidate_universe_preserved': True,
                        'wall_seconds': 10.5,
                        'max_rss_kb': 102000,
                    },
                },
                'pairs': {'pair-off-on': pair_sum_con},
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
            + _make_row('CP1', 'GO', 'GO:0004332', '0.70', aspect='F'),
            encoding='utf-8',
        )
        cb.write_text(
            TSV_HEADER
            + _make_row('CP1', 'EC', 'EC:4.1.2.13', '0.90')
            + _make_row('CP1', 'GO', 'GO:0004332', '0.70', aspect='F'),
            encoding='utf-8',
        )
        cp_sum = compare.compare_pair(ca, cb, ch_dir / 'G_COHORT' / 'pair-off-on', {'CP1'})
        (ch_dir / 'cohort_compare.json').write_text(
            json.dumps({
                'schema': cohort.COMPARE_SCHEMA,
                'genomes_count': 1,
                'rel_off_identical': True,
                'off_equals_rel': True,
                'resources': {
                    'rel': {'wall_seconds': 20.0, 'max_rss_kb': 200000},
                    'off': {'wall_seconds': 20.0, 'max_rss_kb': 200000},
                    'on': {'wall_seconds': 21.0, 'max_rss_kb': 204000},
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

        routes_json = self.tmpdir / 'routes.json'
        routes_json.write_text(json.dumps({'all_ok': True}), encoding='utf-8')

        summary = evaluate.evaluate(
            cells_dir=cells_dir,
            cohort_dir=cohort_dir,
            price148_manifest=p148,
            price_swissprot=p_sp,
            cohort_labels=c_lab,
            out_dir=eval_out,
            operon_registry=reg,
            routes_path=routes_json,
        )

        # Overall has 13 EC pairs (2 Price claim sets * (3 price148 + 1 price_swissprot + 2 fb_new) + 1 cohort_swissprot), all 13 improved
        self.assertEqual(summary['overall']['n_pairs'], 13)
        self.assertEqual(summary['overall']['improved'], 13)
        self.assertEqual(summary['overall']['harmed'], 0)

        # Independent pool excludes fb_new -> 9 pairs (2 * (3 price148 + 1 price_swissprot) + 1 cohort_swissprot)
        self.assertEqual(summary['independent']['n_pairs'], 9)
        self.assertEqual(summary['independent']['improved'], 9)

        # fb_new is its own label_set slice with 4 pairs (2 Price claim sets * 2 fb_new)
        self.assertEqual(summary['by_label_set']['fb_new']['n_pairs'], 4)
        self.assertEqual(summary['by_label_set']['fb_new']['improved'], 4)

        # Experimental negative check: 2 evaluated (clean + diamond), 0 gained calls
        self.assertEqual(summary['experimental_negatives']['n_evaluated'], 2)
        self.assertEqual(summary['experimental_negatives']['gained_call'], 0)
        self.assertTrue(summary['experimental_negatives']['all_clear'])

        # Runtime ratios: Price 10.5 / 10.0 = 1.05, RSS 102000 / 100000 = 1.02
        self.assertAlmostEqual(summary['runtime_memory']['price_median_wall_ratio'], 1.05, places=4)
        self.assertAlmostEqual(summary['runtime_memory']['price_median_rss_ratio'], 1.02, places=4)

        # M1 identity checks present and True for all three (context, contract, cohort)
        self.assertIs(summary['identity_checks']['price_context_all_rel_equals_off'], True)
        self.assertIs(summary['identity_checks']['price_contract_all_rel_equals_off'], True)
        self.assertIs(summary['identity_checks']['cohort_all_rel_equals_off'], True)
        self.assertTrue(summary['m1_all_identical'])

        # 13 improved vs 0 harmed -> p_improve <= 0.05 -> decision is 'default on'
        self.assertEqual(summary['decision'], 'default on')
        self.assertTrue((eval_out / 'summary.json').is_file())
        self.assertTrue((eval_out / 'tables.md').is_file())
        self.assertTrue((eval_out / 'experimental_negatives.tsv').is_file())
        self.assertTrue((eval_out / 'runtime_and_m1.tsv').is_file())

        # Without routes_path, Condition 2 fails -> 'not ready'
        summary_no_routes = evaluate.evaluate(
            cells_dir=cells_dir,
            cohort_dir=cohort_dir,
            price148_manifest=p148,
            price_swissprot=p_sp,
            cohort_labels=c_lab,
            out_dir=self.tmpdir / 'eval_out_no_routes',
            operon_registry=reg,
            routes_path=None,
        )
        self.assertEqual(summary_no_routes['decision'], 'not ready')
        self.assertFalse(summary_no_routes['decision']['conditions']['2_m6_routes_and_no_failures'])

    def test_routes_r3_config_and_shaheen_scripts(self) -> None:
        opts = {
            '--go-owl': '/ref/go.owl',
            '--ec2go': '/ref/ec2go.txt',
            '--pathways': '/ref/pathways.tsv',
            '--modules': '/ref/modules.tsv',
            '--reasoner-cache': '/ref/cache',
            '--reaction-graph': '/ref/rxn.tsv',
            '--reaction-ec-aliases': '/ref/aliases.tsv',
            '--pathway-observations': '/obs/G1.json',
        }
        man = {
            'genome_id': 'G1',
            'claims_path': '/claims/G1.claims.jsonl',
            'taxon': 'NCBITaxon_1140',
            'genome_layout_path': '/layout/G1.layout.tsv',
        }
        cfg = routes_check.build_r3_workflow_config(opts, man, self.tmpdir / 'R3')
        self.assertNotIn('gapPriorEcNamespaceFix', cfg)
        for k, v in cohort.OPERON_WORKFLOW_KEYS.items():
            self.assertEqual(cfg[k], v)

        # Verify Shaheen scripts adhere to spec
        sbatch_main = (REPO_ROOT / 'benchmark/v3/shaheen/operon-regression.sbatch').read_text(encoding='utf-8')
        sbatch_routes = (REPO_ROOT / 'benchmark/v3/shaheen/operon-regression-routes.sbatch').read_text(encoding='utf-8')
        submit_sh = (REPO_ROOT / 'benchmark/v3/shaheen/operon-regression-submit.sh').read_text(encoding='utf-8')

        self.assertIn(
            '#SBATCH --output=/scratch/project/k10018/gspa-v3/out/operon-regression-v1/slurm/%x-%j.log',
            sbatch_main,
        )
        self.assertIn('#SBATCH --job-name=gspa-opreg', sbatch_main)
        self.assertIn('#SBATCH --exclude=nid00022,nid00497,nid01033', sbatch_main)
        self.assertIn('EXPECT_BASE_JAR_SHA256', sbatch_main)
        self.assertIn('MODE" = "goboost-identity"', sbatch_main)
        self.assertIn('/scratch/project/k10018/gspa-v3/out/gapfix-go-boost-v1/main/cells', sbatch_main)
        self.assertIn('$OUT_ROOT/evaluation/goboost-identity', sbatch_main)
        self.assertNotIn('gapfix-regression', sbatch_main.lower())
        self.assertNotIn('gapfix', sbatch_routes.lower())
        self.assertNotIn('gapfix', submit_sh.lower())
        self.assertIn('goboost-identity', submit_sh)
        self.assertIn('ssh -o BatchMode=yes', submit_sh)
        self.assertIn('gspa-opreg-', submit_sh)

    def test_goboost_identity_synthetic_receipt_trees(self) -> None:
        operon_cells = self.tmpdir / 'operon_cells'
        goboost_cells = self.tmpdir / 'goboost_cells'

        sha_85 = 'a' * 64
        sha_5 = 'b' * 64
        sha_2 = 'c' * 64
        sha_diff = 'd' * 64

        def _write_receipt(root: Path, cell_name: str, payload: dict) -> None:
            cdir = root / cell_name
            cdir.mkdir(parents=True, exist_ok=True)
            (cdir / 'receipt.json').write_text(json.dumps(payload), encoding='utf-8')

        # 1. Equal cells present in both trees:
        #    - context-85 (predictor 'clean')
        #    - contract-5 (predictor 'swissprot_diamond_baseline' -> claim_set 'diamond')
        #    - context-2 (no predictor/claim_set in receipt -> claim_set '')
        _write_receipt(
            operon_cells,
            'context-85',
            {
                'cell': {'index': 85, 'assembly': 'G1', 'predictor': 'clean'},
                'arms': {
                    'off': {'output_sha256': sha_85},
                    'rel': {'output_sha256': sha_85},
                },
            },
        )
        _write_receipt(
            goboost_cells,
            'context-85',
            {
                'cell': {'index': 85, 'assembly': 'G1', 'predictor': 'clean'},
                'arms': {'on': {'output_sha256': sha_85}},
            },
        )

        _write_receipt(
            operon_cells,
            'contract-5',
            {
                'cell': {'index': 5, 'assembly': 'G2', 'predictor': 'swissprot_diamond_baseline'},
                'arms': {
                    'off': {'output_sha256': sha_5},
                    'rel': {'output_sha256': sha_5},
                },
            },
        )
        _write_receipt(
            goboost_cells,
            'contract-5',
            {
                'cell': {'index': 5, 'assembly': 'G2', 'predictor': 'swissprot_diamond_baseline'},
                'arms': {'on': {'output_sha256': sha_5}},
            },
        )

        _write_receipt(
            operon_cells,
            'context-2',
            {
                'arms': {
                    'off': {'output_sha256': sha_2},
                    'rel': {'output_sha256': sha_2},
                },
            },
        )
        _write_receipt(
            goboost_cells,
            'context-2',
            {
                'arms': {'on': {'output_sha256': sha_2}},
            },
        )

        # 2. Missing cells:
        #    - context-99 present in operon only (missing_in_goboost)
        #    - contract-12 and contract-13 present in goboost only (missing_in_operon)
        _write_receipt(
            operon_cells,
            'context-99',
            {'arms': {'off': {'output_sha256': sha_85}, 'rel': {'output_sha256': sha_85}}},
        )
        _write_receipt(
            goboost_cells,
            'contract-12',
            {'arms': {'on': {'output_sha256': sha_5}}},
        )
        _write_receipt(
            goboost_cells,
            'contract-13',
            {'arms': {'on': {'output_sha256': sha_5}}},
        )

        # Run when all compared cells are equal -> exit 0
        out_eq = self.tmpdir / 'goboost_out_eq'
        rc_eq = goboost_identity.main([
            '--cells', str(operon_cells),
            '--goboost-cells', str(goboost_cells),
            '--out', str(out_eq),
        ])
        self.assertEqual(rc_eq, 0)
        json_eq = json.loads((out_eq / 'identity.json').read_text(encoding='utf-8'))
        self.assertEqual(json_eq['cells_compared'], 3)
        self.assertEqual(json_eq['off_equal'], 3)
        self.assertEqual(json_eq['rel_equal'], 3)
        self.assertEqual(json_eq['missing_in_goboost'], 1)
        self.assertEqual(json_eq['missing_in_operon'], 2)
        self.assertTrue(json_eq['all_equal'])

        with (out_eq / 'identity.tsv').open(encoding='utf-8') as fh:
            tsv_eq = list(csv.DictReader(fh, delimiter='\t'))
        self.assertEqual([r['cell'] for r in tsv_eq], ['context-2', 'context-85', 'contract-5'])
        self.assertEqual([r['claim_set'] for r in tsv_eq], ['', 'clean', 'diamond'])
        self.assertTrue(all(r['off_equal'] == 'True' and r['rel_equal'] == 'True' for r in tsv_eq))

        # 3. Differing cell added (context-10: off matches, rel differs) -> exit 1
        _write_receipt(
            operon_cells,
            'context-10',
            {
                'cell': {'index': 10, 'assembly': 'G3', 'predictor': 'topec'},
                'arms': {
                    'off': {'output_sha256': sha_85},
                    'rel': {'output_sha256': sha_diff},
                },
            },
        )
        _write_receipt(
            goboost_cells,
            'context-10',
            {
                'cell': {'index': 10, 'assembly': 'G3', 'predictor': 'topec'},
                'arms': {'on': {'output_sha256': sha_85}},
            },
        )

        out_diff = self.tmpdir / 'goboost_out_diff'
        rc_diff = goboost_identity.main([
            '--cells', str(operon_cells),
            '--goboost-cells', str(goboost_cells),
            '--out', str(out_diff),
        ])
        self.assertEqual(rc_diff, 1)
        json_diff = json.loads((out_diff / 'identity.json').read_text(encoding='utf-8'))
        self.assertEqual(json_diff['cells_compared'], 4)
        self.assertEqual(json_diff['off_equal'], 4)
        self.assertEqual(json_diff['rel_equal'], 3)
        self.assertEqual(json_diff['missing_in_goboost'], 1)
        self.assertEqual(json_diff['missing_in_operon'], 2)
        self.assertFalse(json_diff['all_equal'])
        self.assertEqual(json_diff['mismatched_cells'], ['context-10'])

        with (out_diff / 'identity.tsv').open(encoding='utf-8') as fh:
            tsv_diff = {r['cell']: r for r in csv.DictReader(fh, delimiter='\t')}
        self.assertEqual(tsv_diff['context-10']['claim_set'], 'topec')
        self.assertEqual(tsv_diff['context-10']['off_equal'], 'True')
        self.assertEqual(tsv_diff['context-10']['rel_equal'], 'False')
        self.assertEqual(tsv_diff['context-10']['off_sha256'], sha_85)
        self.assertEqual(tsv_diff['context-10']['rel_sha256'], sha_diff)
        self.assertEqual(tsv_diff['context-10']['goboost_on_sha256'], sha_85)


if __name__ == '__main__':
    unittest.main()
