#!/usr/bin/env python3
"""Run (genome, claim set, arm) tasks of the operon EC prior benchmark and retain what the evaluator needs.

Plans: benchmark/v3/results/operon-ec-prior-v1/PLAN.md (round 1) and
benchmark/v3/results/operon-ec-prior-v2/PLAN.md (round 2, competition-aware boost). Nothing here reads a truth
label's correctness; the registry is used only to decide which proteins' and ECs' scores to keep.

Arms (all on the 3.1.0-dev engine of branch agent/operon-ec-prior, unmasked pathway observations, default priors,
gap-prior EC-namespace repair on):
  a                    baseline (EC branch off)
  noop                 EC branch on with weight 0
  noopx / noopr        EC branch on with weight 0, competition exclusive / relative, margin 1.0 (round 2)
  b_<win>_<k>          EC branch on, window <win> in {op, g3, bp5k}, weight <k> in {0.5, 1.0, 1.5}
  bgap_<win>_<k>       as b, restricted to gap ECs (x alphaGapCtx)
  ashuf                baseline on the shuffled layout
  bshuf_<win>_<k>      b on the shuffled layout
  brand_<win>_<k>      b with anchors taken from a random unrelated neighbourhood (engine control mode)
  <fam>_<win>_<k>_m<m> round-2/3 competition arms: fam in {x, r, xshuf, rshuf, xrand, rrand}, win in {op, g3, bp5k},
                       k in {0.5, 1.0, 1.5}, m in {0.25, 0.5, 1, 2, 4, inf} (finite margins != 1 at bp5k_1.5)

Per task: one engine run; the integrated TSV is streamed once to retain labelled-protein EC scores, the top-3
proteins of every labelled EC, call counts, and the difference to arm `a` (changed EC scores, new and lost calls
genome-wide, new calls on labelled proteins for ECs outside their labels). Arm `a` keeps its TSV (needed for the
differences); other arms' TSVs are deleted after retention.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

# Same columns as v3_runner.BATCH_HEADER (copied so the cluster code slice needs no v3_runner dependencies;
# equality is asserted in benchmark/v3/tests/test_operon_ec_prior.py).
BATCH_HEADER = ['genome_id', 'claims_path', 'out_path', 'taxon', 'essential_profile', 'operons_path', 'gaps_path',
                'max_iter', 'enforce_stage2', 'enforce_mode', 'enable_priors', 'genome_layout_path', 'orthogroups_path',
                'cluster_consensus_path', 'fba_medium', 'fba_gram']

SCHEMA = 'gspa.operon-ec-prior-task/1'
WINDOWS = {'op': ['--operon-ec-window', 'operon'],
           'g3': ['--operon-ec-window', 'genes', '--operon-ec-window-genes', '3'],
           'bp5k': ['--operon-ec-window', 'bp', '--operon-ec-window-bp', '5000']}
WEIGHTS = ('0.5', '1.0', '1.5')
MARGIN_FLAGS = {
    '0.25': '0.25',
    '0.5': '0.5',
    '1': '1.0',
    '2': '2.0',
    '4': '4.0',
    'inf': 'Infinity',
}
ARM_RE = re.compile(r'^(b|bgap|bshuf|brand)_(op|g3|bp5k)_(0\.5|1\.0|1\.5)$')
ARM_V2_RE = re.compile(r'^(x|r|xshuf|rshuf|xrand|rrand)_(op|g3|bp5k)_(0\.5|1\.0|1\.5)_m(0\.25|0\.5|1|2|4|inf)$')


def all_arms() -> list[str]:
    arms = ['a', 'noop', 'ashuf']
    for fam in ('b', 'bgap', 'bshuf', 'brand'):
        for w in WINDOWS:
            for k in WEIGHTS:
                arms.append(f'{fam}_{w}_{k}')
    return arms


def all_arms_v2() -> list[str]:
    arms = ['a', 'ashuf', 'noop', 'noopx', 'noopr', 'b_bp5k_1.5', 'bshuf_bp5k_1.5', 'brand_bp5k_1.5']
    for fam in ('x', 'r', 'xshuf', 'rshuf', 'xrand', 'rrand'):
        for w in ('op', 'bp5k'):
            for k in ('1.0', '1.5'):
                for m in ('1', 'inf'):
                    arms.append(f'{fam}_{w}_{k}_m{m}')
    return arms


def arm_flags(arm: str) -> tuple[list[str], bool]:
    """Engine flags beyond the baseline, and whether the shuffled layout is used."""
    if arm == 'a':
        return [], False
    if arm == 'ashuf':
        return [], True
    if arm == 'noop':
        return ['--operon-ec-prior', '--operon-ec-weight', '0'], False
    if arm == 'noopx':
        return ['--operon-ec-prior', '--operon-ec-weight', '0',
                '--operon-ec-competition', 'exclusive', '--operon-ec-competition-margin', '1.0'], False
    if arm == 'noopr':
        return ['--operon-ec-prior', '--operon-ec-weight', '0',
                '--operon-ec-competition', 'relative', '--operon-ec-competition-margin', '1.0'], False
    m2 = ARM_V2_RE.match(arm)
    if m2:
        fam, w, k, mg = m2.groups()
        if mg not in ('1', 'inf') and (w, k) != ('bp5k', '1.5'):
            raise ValueError(f'unknown arm {arm}')
        comp = 'exclusive' if fam.startswith('x') else 'relative'
        margin = MARGIN_FLAGS[mg]
        flags = ['--operon-ec-prior', *WINDOWS[w], '--operon-ec-weight', k,
                 '--operon-ec-competition', comp, '--operon-ec-competition-margin', margin]
        if fam.endswith('rand'):
            flags += ['--operon-ec-anchor-control', 'random']
        return flags, fam.endswith('shuf')
    m = ARM_RE.match(arm)
    if not m:
        raise ValueError(f'unknown arm {arm}')
    fam, w, k = m.groups()
    flags = ['--operon-ec-prior', *WINDOWS[w], '--operon-ec-weight', k]
    if fam == 'bgap':
        flags.append('--operon-ec-gap-only')
    if fam == 'brand':
        flags += ['--operon-ec-anchor-control', 'random']
    return flags, fam == 'bshuf'


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def load_scores(path: Path) -> dict[tuple[str, str, str], float]:
    out = {}
    with Path(path).open() as fh:
        header = fh.readline().rstrip('\n').split('\t')
        ix = [header.index(k) for k in ('protein_id', 'type', 'function_id', 'posterior_prob')]
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < len(header):
                continue
            out[(f[ix[0]], f[ix[1]], f[ix[2]])] = float(f[ix[3]])
    return out


def retain(output: Path, universe: dict[str, list[str]], neg: set[tuple[str, str]],
           base: dict | None) -> dict:
    labelled_ecs = {e for v in universe.values() for e in v}
    protein_scores = {p: {} for p in universe}
    top3 = {e: [] for e in labelled_ecs}
    ge05 = dict.fromkeys(labelled_ecs, 0)
    neg_scores = {}
    rows = rows_ge05 = ec_rows_ge05 = 0
    changed = new_calls = lost_calls = new_ec_calls = lost_ec_calls = 0
    unconfirmed_new = []
    seen = set()
    with output.open() as fh:
        header = fh.readline().rstrip('\n').split('\t')
        ix = [header.index(k) for k in ('protein_id', 'type', 'function_id', 'posterior_prob')]
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < len(header):
                continue
            pid, typ, fid, prob = f[ix[0]], f[ix[1]], f[ix[2]], float(f[ix[3]])
            rows += 1
            if prob >= 0.5:
                rows_ge05 += 1
            if (pid, fid) in neg:
                neg_scores[f'{pid}|{fid}'] = prob
            if base is not None:
                key = (pid, typ, fid)
                seen.add(key)
                b = base.get(key)
                if b is None or abs(b - prob) > 1e-12:
                    changed += 1
                bcall = b is not None and b >= 0.5
                if prob >= 0.5 and not bcall:
                    new_calls += 1
                    if typ == 'EC':
                        new_ec_calls += 1
                        ec = fid.removeprefix('EC:')
                        if pid in universe and ec not in universe[pid]:
                            unconfirmed_new.append([pid, ec, prob])
                elif prob < 0.5 and bcall:
                    lost_calls += 1
                    if typ == 'EC':
                        lost_ec_calls += 1
            if typ != 'EC':
                continue
            if prob >= 0.5:
                ec_rows_ge05 += 1
            ec = fid.removeprefix('EC:')
            if pid in protein_scores:
                protein_scores[pid][ec] = prob
            if ec in top3:
                if prob >= 0.5:
                    ge05[ec] += 1
                t = top3[ec]
                item = (-prob, pid, prob)
                if len(t) < 3:
                    t.append(item)
                    t.sort()
                elif item < t[-1]:
                    t[-1] = item
                    t.sort()
    missing = 0 if base is None else sum(1 for k in base if k not in seen)
    return {
        'rows': rows, 'rows_ge_05': rows_ge05, 'ec_rows_ge_05': ec_rows_ge05,
        'protein_scores': protein_scores,
        'ec_top_proteins': {e: [[p, s] for _n, p, s in t] for e, t in sorted(top3.items())},
        'ec_proteins_ge_05': ge05,
        'negative_scores': neg_scores,
        'vs_a': None if base is None else {
            'changed_scores': changed, 'new_calls': new_calls, 'lost_calls': lost_calls,
            'new_ec_calls': new_ec_calls, 'lost_ec_calls': lost_ec_calls, 'rows_missing': missing,
            'unconfirmed_new_calls_on_labelled_proteins': sorted(unconfirmed_new)},
    }


def report_summary(path: Path, universe: dict) -> dict | None:
    if not path.is_file():
        return None
    rep = json.loads(path.read_text())
    boosted = rep.get('boosted') or []
    out = {k: v for k, v in rep.items() if not isinstance(v, (list, dict))}
    out['boosted_on_labelled_proteins'] = [b for b in boosted if b.get('protein') in universe]
    out['n_boosted_listed'] = len(boosted)
    out['n_boosted_proteins'] = len({b.get('protein') for b in boosted})
    return out


def run_task(t: dict, args) -> dict:
    reg = REG
    genome, cs, arm = t['genome'], t['claim_set'], t['arm']
    entry = CLAIMSETS['by_key'][f'{cs}:{genome}']
    universe = reg['label_universe'].get(genome, {})
    neg = {(n['protein_id'], n['function_id']) for n in reg['negatives'] if n['genome'] == genome}
    cell_out = Path(args.out) / genome / cs
    cell_out.mkdir(parents=True, exist_ok=True)
    final = cell_out / f'{arm}.retained.json'
    if final.is_file() and not args.force:
        return {'task': t, 'status': 'exists'}
    flags, shuffled = arm_flags(arm)
    layout = Path(args.shuffled_dir) / f'{genome}.layout.tsv' if shuffled else Path(entry['layout_tsv'])
    work = Path(args.work) / genome / cs / arm
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    keep_dir = Path(args.baseline_dir) / genome / cs
    output = (keep_dir if arm == 'a' else work) / f'{genome}.integrated.tsv'
    output.parent.mkdir(parents=True, exist_ok=True)
    manifest = work / 'manifest.tsv'
    with manifest.open('w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=BATCH_HEADER, delimiter='\t')
        w.writeheader()
        row = dict.fromkeys(BATCH_HEADER, '-')
        row.update(genome_id=genome, claims_path=entry['claims_path'], out_path=str(output),
                   taxon=entry.get('taxon') or '', essential_profile=entry.get('essential_profile') or 'bacteria',
                   genome_layout_path=str(layout))
        w.writerow(row)
    ref = Path(args.reference)
    heap = args.heap_large if int(entry['published_claims']) > args.small_max_claims else args.heap_small
    obs = Path(args.observations) / f'unmasked-{genome}.json'
    cmd = ['/usr/bin/time', '-v', '-o', str(work / 'resources.txt'),
           'java', f'-Xmx{heap}', f'-XX:ActiveProcessorCount={args.java_cpus}', f'-Djava.io.tmpdir={work}',
           '-jar', args.jar, 'integrate', '--batch-manifest', str(manifest), '--batch-threads', '1',
           '--go-owl', str(ref / 'go.owl'), '--ec2go', str(ref / 'ec2go.txt'),
           '--pathways', str(ref / 'kegg_pathways.tsv'), '--modules', str(ref / 'kegg_modules.tsv'),
           '--reasoner-cache', str(ref / 'reasoner-cache'), '--batch-stats-out', str(work / 'batch_stats.tsv'),
           '--pathway-observations', str(obs), '--rlc-suggester', '--suggestions-out', str(work / 'suggestions.tsv'),
           '--reaction-graph', args.reaction_graph, '--reaction-ec-aliases', args.reaction_aliases,
           '--gap-prior-ec-namespace-fix', *flags]
    t0 = time.time()
    with (work / 'engine.log').open('w') as log:
        rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, timeout=args.timeout).returncode
    secs = round(time.time() - t0, 1)
    if rc != 0 or not output.is_file():
        tail = (work / 'engine.log').read_text()[-3000:]
        (cell_out / f'{arm}.failed.txt').write_text(f'rc={rc}\n{" ".join(cmd)}\n{tail}\n')
        return {'task': t, 'status': 'failed', 'rc': rc}
    base_path = Path(args.baseline_dir) / genome / cs / f'{genome}.integrated.tsv'
    base = None
    if arm != 'a':
        if not base_path.is_file():
            raise FileNotFoundError(f'baseline missing for {genome}/{cs}: {base_path}')
        base = load_scores(base_path)
    ret = retain(output, universe, neg, base)
    ret.update(schema=SCHEMA, genome=genome, claim_set=cs, arm=arm, flags=flags,
               layout=str(layout), layout_sha256=sha(layout), output_sha256=sha(output), seconds=secs,
               jar_sha256=JAR_SHA, published_claims=entry['published_claims'],
               operon_ec_report=report_summary(Path(str(output) + '.operon-ec-prior.json'), universe))
    gaps = Path(str(output) + '.gaps.jsonl')
    if arm == 'a' and gaps.is_file():
        shutil.copy(gaps, cell_out / 'a.gaps.jsonl')
    res = (work / 'resources.txt')
    if res.is_file():
        m = re.search(r'Maximum resident set size \(kbytes\): (\d+)', res.read_text())
        ret['max_rss_kb'] = int(m.group(1)) if m else None
    tmp = final.with_suffix('.tmp')
    tmp.write_text(json.dumps(ret, sort_keys=True) + '\n')
    tmp.replace(final)
    shutil.rmtree(work, ignore_errors=True)
    return {'task': t, 'status': 'ok', 'seconds': secs}


REG: dict = {}
CLAIMSETS: dict = {}
JAR_SHA = ''


def main(argv=None) -> int:
    global REG, CLAIMSETS, JAR_SHA
    ap = argparse.ArgumentParser()
    ap.add_argument('--tasks', type=Path, required=True, help='TSV genome<TAB>claim_set<TAB>arm')
    ap.add_argument('--registry', type=Path, required=True)
    ap.add_argument('--claim-sets', type=Path, required=True)
    ap.add_argument('--observations', required=True)
    ap.add_argument('--shuffled-dir', required=True)
    ap.add_argument('--jar', required=True)
    ap.add_argument('--reference', required=True)
    ap.add_argument('--reaction-graph', required=True)
    ap.add_argument('--reaction-aliases', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--baseline-dir', required=True)
    ap.add_argument('--work', required=True)
    ap.add_argument('--mem-budget-g', type=int, default=340)
    ap.add_argument('--small-max-claims', type=int, default=200000)
    ap.add_argument('--heap-small', default='12g')
    ap.add_argument('--heap-large', default='20g')
    ap.add_argument('--alloc-small-g', type=int, default=16)
    ap.add_argument('--alloc-large-g', type=int, default=26)
    ap.add_argument('--java-cpus', type=int, default=8)
    ap.add_argument('--timeout', type=int, default=7200)
    ap.add_argument('--force', action='store_true')
    args = ap.parse_args(argv)
    REG = json.loads(args.registry.read_text())
    CLAIMSETS = json.loads(args.claim_sets.read_text())
    JAR_SHA = sha(Path(args.jar))
    tasks = []
    with args.tasks.open() as fh:
        for line in fh:
            if line.strip():
                g, cs, arm = line.split()
                tasks.append({'genome': g, 'claim_set': cs, 'arm': arm})
    cond = threading.Condition()
    used = [0]

    def alloc(t):
        n = int(CLAIMSETS['by_key'][f"{t['claim_set']}:{t['genome']}"]['published_claims'])
        return args.alloc_large_g if n > args.small_max_claims else args.alloc_small_g

    def guarded(t):
        need = alloc(t)
        with cond:
            cond.wait_for(lambda: used[0] + need <= args.mem_budget_g)
            used[0] += need
        try:
            return run_task(t, args)
        except Exception as e:  # noqa: BLE001
            return {'task': t, 'status': 'error', 'error': repr(e)}
        finally:
            with cond:
                used[0] -= need
                cond.notify_all()

    max_workers = max(1, args.mem_budget_g // args.alloc_small_g)
    fails = 0
    a_tasks = [t for t in tasks if t['arm'] == 'a']
    other_tasks = [t for t in tasks if t['arm'] != 'a']
    with cf.ThreadPoolExecutor(max_workers=max_workers) as ex:
        for batch in (a_tasks, other_tasks):
            for res in ex.map(guarded, batch):
                print(json.dumps(res), flush=True)
                if res['status'] not in ('ok', 'exists'):
                    fails += 1
    print(f'done tasks={len(tasks)} failures={fails}', flush=True)
    return 1 if fails else 0


if __name__ == '__main__':
    raise SystemExit(main())
