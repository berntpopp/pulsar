#!/usr/bin/env python3
"""H9A (#343) offline sweep of the whole-genome unphased-singleton gate and the RNA_EDIT relabel.

Input: a `pulsar smoke h9` run directory built with the #343 instrumentation (PULSAR_EXP_KEEP=1 marks
would-be-dropped singletons R2=-1 instead of GQ=0, see results/H9A_singleton_gate_and_rna_edit.md).
Joins HG002_pulsar_phased.vcf with hap.py's per-record TP/FP decisions (HG002_happy.vcf.gz) and
re-applies each gate offline; tune on odd autosomes, hold out even ones + X.
The #343 runs pooled an HG004 file (GM24385) into the HG002 reads, see results/giab_ont_labels.md.
Usage: python3 -I h9a_singleton_gate_sweep.py <run>/results/raw > sweep.tsv
"""
import gzip, math, sys
RUN = sys.argv[1]
def binom_p(k, n):
    if n == 0: return 1.0
    k = min(k, n); km = min(k, n - k)
    if 2 * km == n: return 1.0
    lp = -n * math.log(2); t = math.exp(lp)
    for x in range(km):
        lp += math.log((n - x) / (x + 1)); t += math.exp(lp)
    return min(1.0, 2 * t)
def happy(path):
    q, truth = {}, {}
    for l in gzip.open(path, 'rt'):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t')
        fmt = f[8].split(':'); t = dict(zip(fmt, f[9].split(':'))); qq = dict(zip(fmt, f[10].split(':')))
        if t['BD'] in ('TP', 'FN'):
            truth.setdefault(f[0], {'SNP': 0, 'INDEL': 0})[t['BVT'] if t['BVT'] in ('SNP','INDEL') else 'INDEL'] += 1
        if qq['BD'] in ('TP', 'FP', 'UNK'):
            q[(f[0], int(f[1]), f[3], f[4])] = qq['BD']
    return q, truth
def rows(path, q):
    out = []
    for l in open(path):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t')
        info = dict(kv.split('=') for kv in f[7].split(';'))
        fmt = dict(zip(f[8].split(':'), f[9].split(':')))
        rc, ac = map(int, fmt['AD'].split(','))
        key = (f[0], int(f[1]), f[3], f[4])
        lab = q.get(key)
        if lab is None:  # hap.py may split/realign; fall back to position match
            lab = next((v for k, v in q.items() if k[0] == f[0] and k[1] == int(f[1])), None)
        out.append(dict(chrom=f[0], pos=int(f[1]), ref=f[3], alt=f[4], filt=f[6], vc=info['VC'],
                        r2=float(info.get('R2', 0)), ps=fmt['PS'] != '.', dp=int(fmt['DP']), rc=rc, ac=ac,
                        gq=int(fmt['GQ']), lab=lab, indel=len(f[3]) != len(f[4])))
    return out

q, truth = happy(RUN + '/HG002_happy.vcf.gz')
R = [r for r in rows(RUN + '/HG002_pulsar_phased.vcf', q) if not r['indel']]
ODD = {f'chr{i}' for i in range(1, 23, 2)}
def chset(name): return (lambda c: c in ODD) if name == 'odd' else (lambda c: c not in ODD) if name == 'even' else (lambda c: True)
def gate(r, D, A, G):
    return r['dp'] >= D and r['ac'] >= A and binom_p(r['ac'], r['dp']) >= 0.6 and r['gq'] >= G and (r['ref'], r['alt']) != ('A', 'T')
def keep(r, D, A, G, edit_off):
    single = not r['ps'] and r['vc'] == 'GERMLINE_HET'
    if r['vc'] == 'GERMLINE_HET' and r['r2'] == -1.0: return gate(r, D, A, G)
    if r['vc'].startswith('RNA_EDIT'):
        return edit_off is not None and r['vc'] in edit_off and gate(r, D, A, G)
    if single: return gate(r, D, A, G)  # currently-kept hc singletons (raise-gate case)
    return True
def ev(D, A, G, edit_off, cs):
    f = chset(cs); tp = fp = 0
    for r in R:
        if f(r['chrom']) and keep(r, D, A, G, edit_off):
            tp += r['lab'] == 'TP'; fp += r['lab'] == 'FP'
    tot = sum(v['SNP'] for c, v in truth.items() if f(c))
    p = tp / max(tp + fp, 1); rc = tp / tot; f1 = 2 * p * rc / max(p + rc, 1e-9)
    return tp, fp, tot, p, rc, f1
print('setting\tchroms\tTP\tFP\tTRUTH\tprec\trecall\tF1')
grid = [(38, 12, 99)] + [(d, a, g) for g in (99, 0) for d, a in ((60,20),(50,16),(45,14),(30,10),(25,8),(20,6),(15,5),(10,4),(4,2))]
for eo_name, eo in (('edit_on', None), ('ctou_off', {'RNA_EDIT_CTOU'}), ('all_edit_off', {'RNA_EDIT_CTOU', 'RNA_EDIT_ATOI'})):
    for D, A, G in grid:
        for cs in ('odd', 'even', 'all'):
            tp, fp, tot, p, rc, f1 = ev(D, A, G, eo, cs)
            print(f'{eo_name} D>={D},A>={A},GQ>={G}\t{cs}\t{tp}\t{fp}\t{tot}\t{p:.3f}\t{rc:.4f}\t{f1:.4f}')
