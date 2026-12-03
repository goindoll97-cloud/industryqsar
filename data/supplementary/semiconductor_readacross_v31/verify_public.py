"""Independently check the public manuscript data with Python standard library only."""
import argparse
import base64
import csv
import hashlib
import json
import math
import statistics
import zlib
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOCKS = {
    'S06_rank_records.zlib.b64': '3c48f5ab09dbfc9992034f981566cafca9966c8bfb5f24ecb047035b83a5a693',
    'S07_pair_auc.zlib.b64': '8907be66c1ac539bb849919328914962fdb27733cc433839a3b9e9b90e15e4ab',
}

def load_packet(name):
    raw = zlib.decompress(base64.b64decode((HERE / name).read_text().strip(), validate=True))
    if hashlib.sha256(raw).hexdigest() != LOCKS[name]:
        raise ValueError('Packet checksum mismatch: ' + name)
    return json.loads(raw)

def read_csv(name):
    with (HERE / name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def check(a, b, key):
    if not math.isclose(float(a), float(b), rel_tol=0, abs_tol=1e-12):
        raise ValueError(f'{key}: {a} != {b}')

def rank_groups(sequence, band):
    groups = []
    for c in sequence:
        d = int(c)
        if not 0 <= d <= 7:
            raise ValueError('Invalid rank digit')
        if not d & 4:
            groups.append([0, 0])
        if not groups:
            raise ValueError('Tie before first observation')
        high = bool(d & 2)
        if band == 'all' or high == (band == 'AD_ge_0.4'):
            groups[-1][0 if d & 1 else 1] += 1
    return [g for g in groups if sum(g)]

def metrics(groups):
    p = sum(g[0] for g in groups)
    n = sum(g[1] for g in groups)
    if min(p, n) == 0:
        return None
    below = n
    concordance2 = 0
    for a, b in groups:
        below -= b
        concordance2 += a * (2 * below + b)
    def ap(gg, positive_index, total):
        tp = count = 0
        s = 0.0
        for g in gg:
            tp += g[positive_index]
            count += sum(g)
            s += (g[positive_index] / total) * (tp / count)
        return s
    return {'P': p, 'N': n, 'n': p+n, 'AUC': concordance2/(2*p*n),
            'AP': ap(groups, 0, p), 'AP_N': ap(reversed(groups), 1, n)}

def audit():
    packet = load_packet('S06_rank_records.zlib.b64')
    if packet['schema'] != 'rank-ordinal-v1' or len(packet['records']) != 239:
        raise ValueError('Unexpected rank packet')
    bands = ('all', 'AD_lt_0.4', 'AD_ge_0.4')
    cv = defaultdict(list)
    fixed = {}
    full = []
    for row in packet['records']:
        tag = row[0]
        if tag == 'cv30':
            _, seed, fold, fraction, method, seq = row
        else:
            _, stage, method, seq = row
        for band in bands:
            m = metrics(rank_groups(seq, band))
            if m is None:
                continue
            if tag == 'cv30':
                cv[method, fraction, band].append(m)
                full.append({'dataset':tag,'seed':seed,'fold':fold,'fraction':fraction,'stage':'','method':method,'band':band,**m})
            else:
                fixed[tag, method, stage, band] = m
                full.append({'dataset':tag,'seed':'','fold':'','fraction':'','stage':stage,'method':method,'band':band,**m})
    for r in read_csv('S01_rank_results.csv'):
        key = r['method'], r['fraction'], r['band']
        rr = cv[key]
        w = [m['P']*m['N'] for m in rr]
        check(len(rr), r['folds_both_classes'], key)
        check(sum(w), r['within_fold_pairs'], key)
        check(sum(m['AUC']*a for m,a in zip(rr,w))/sum(w), r['pair_weighted_AUC'], key)
        check(statistics.mean(m['AP_N'] for m in rr), r['mean_AP_N_same_folds'], key)
    for r in read_csv('S08_fixed_results.csv'):
        key = ('fixed31' if r['method'].startswith('C_') else 'fixed30', r['method'], r['stage'], 'all')
        for k in ('P','N','n','AUC','AP','AP_N'):
            check(fixed[key][k], r[k], (key,k))
    pair = load_packet('S07_pair_auc.zlib.b64')
    if pair['schema'] != 'pair-auc-v1' or len(pair['contexts']) != 252:
        raise ValueError('Unexpected pair packet')
    for r in read_csv('S03_negative_pair_results.csv'):
        b = pair['bands'][r['band']]
        i = pair['methods'].index(r['method'])
        w, a = b['pair_weights'], b['twice_concordance'][i]
        check(len(a), r['valid_contexts'], r['method'])
        check(sum(w), r['within_fold_pairs'], r['method'])
        check(sum(a)/(2*sum(w)), r['pair_weighted_AUC'], r['method'])
        check(sum(b['AP_N_sum_by_fold'][i])/len(a), r['mean_AP_N'], r['method'])
    ref = {(r['fraction'],r['band']):r for r in read_csv('S02_generic_controls.csv')}
    for r in read_csv('S09_generic_draws.csv'):
        key = r['fraction'], r['band']
        values = sorted(int(x)/(2*int(r['weights'])) for x in r['twice_delta_concordance_draw_0_to_31'].split(';'))
        q = .95*(len(values)-1); j = math.floor(q)
        for a,k in [(len(values),'draws'),(min(values),'generic_delta_min'),(statistics.median(values),'generic_delta_median'),(values[j]+(q-j)*(values[j+1]-values[j]),'generic_delta_q95'),(max(values),'generic_delta_max')]:
            check(a,ref[key][k],(key,k))
        check(sum(v>=float(ref[key]['R3_delta'])-1e-12 for v in values),ref[key]['generic_ge_R3'],key)
        a = cv['R3_motif_analog',*key]; b = cv['R2_multiview_analog',*key]
        w = [m['P']*m['N'] for m in a]
        check(sum((m['AUC']-n['AUC'])*z for m,n,z in zip(a,b,w))/sum(w),ref[key]['R3_delta'],key)
    for r in read_csv('S04_selective_counts.csv'):
        ints = {k:int(v) for k,v in r.items() if k not in ('method','policy')}
        x=ints
        if not (x['P']+x['N']==x['n'] and x['accepted_P']+x['accepted_N']==x['accepted']<=x['domain_n']<=x['n']):
            raise ValueError('Invalid selective counts')
    print('PUBLIC AUDIT OK: 239 rank contexts; 252 minority pairs per method/band; 9 x 32 generic draw results. Selective counts arithmetic only.')
    return full

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--csv',type=Path,help='Optional new output CSV of recomputed valid rank metrics')
    a=p.parse_args(); rows=audit()
    if a.csv:
        with a.csv.open('x',encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)
        print('Wrote',a.csv)
if __name__=='__main__': main()
