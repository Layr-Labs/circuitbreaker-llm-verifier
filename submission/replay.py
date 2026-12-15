"""Single-pass replay of the Grid 12 cut and both entropy ledgers."""
from time import perf_counter_ns
start = perf_counter_ns()
import json, runpy, sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

ROOT = Path('/snapshot/files')
if not ROOT.is_dir():
    ROOT = Path(__file__).resolve().parent
SHA = 'c3875c5f83a2e2d99e97c24882c29db223ed75a3ad8b11b5c6085f87880cde92'
LOCK = '2d3568bd6378c75c95067aa99fca1cd12654f75e3c964b5c728cd0de3a862312'
KEYS = 'T V_up mu_lo mu_hi abs_e_up neg_g_up R_up tail_mass_up eD_up gF2_up squares_up d_mu C_up fair_up c_cert L_plus_d'.split()
VALUES = '-3557999/10000000 14940502107/125000000000 249999566699/500000000000 500000866193/1000000000000 150327/20000000000 591677/250000000000 680243/1000000000000 1329/125000000000 998947/500000000000 1359001/1000000000000 148091/1000000000000 433301/500000000000 23907681987/200000000000 119539276537/1000000000000 59769638269/500000000000 3126598405060180686287/597696382690000000000'.split()

def check(ok, name):
    if not ok:
        raise ValueError(name)

def rational(s):
    check(type(s) is str and 0 < len(s) <= 256, 'rational')
    x = F(s)
    check(str(x) == s, 'canonical')
    return x

def run(req):
    check(type(req) is dict and req.keys() == {'phase'}, 'request')
    phase = req['phase']
    check(type(phase) is str and phase=='all', 'phase')
    files = 'bound.json cut_cert.py gain.py graph.md proof.md submission.json witness.b85'
    hashes = [sha256((ROOT/name).read_bytes()).digest() for name in files.split()]
    check(hashes[-1].hex() == SHA and sha256(b''.join(hashes)).hexdigest() == LOCK, 'files')
    expected = dict(zip(KEYS,VALUES,strict=True),phase=phase,sha256=SHA)
    T,v,lo,hi,e,g,r,tail,x,y,z,d,c,fair,cap,score = map(rational,VALUES)
    check(T == F(-3557999,10000000) and 0<=lo<=hi<=1 and 0<=v<=3 and
          0<=2*r<=1 and all(0<=a<=1 for a in (e,g,tail,x,y/2,z/3)), 'ranges')
    check(c == v + 3*(x + y + z) + 6*r - F(153, 8)*tail, 'joint exterior')
    check(d == max(F(1,2) - lo, hi - F(1,2)), 'bias')
    check(fair == max(c + d, 6*d), 'fair')
    check(0 < fair < cap == F(fair*10**12 // 1 + 1, 10**12), 'cap')
    check(0<c<=fair and 0<=d<=F(1,2) and cap==F(59769638269,500000000000), 'endpoints')
    inc = F(483556923,10**10)
    check(score == 1 + 1/(2*cap) + F(483556923, 10**10), 'score')
    b = json.loads((ROOT/'bound.json').read_bytes(),object_pairs_hook=unique)
    ratio = dict(numerator=str(score.numerator),denominator=str(score.denominator))
    zero = dict(numerator='0',denominator='1')
    pair = dict(coefficient=ratio,exponent=dict(numerator='1',denominator='1'))
    lead = dict(kind='polynomial_log',log_exponent=zero,loglog_exponent=zero,**pair)
    check(b==dict(version='circuitbreaker-expression-v2',
          convention='uniform-np-full-b2-actual-length-all-lengths-v1',
          family='The fixed total norm-one predicate in proof.md §A.',
          theorem='The fixed family satisfies the eventual full-B2 bound.',
          projection=dict(kind='finite',**pair),
          guarantee=dict(kind='eventual_lower_bound',leading=lead,
              remainder=dict(kind='explicit',terms=[]))), 'bound')
    ledger = runpy.run_path(str(ROOT/'gain.py'))['semantic']
    rows = []
    for i,count in enumerate((5693,11)):
        a = ledger(i,cap*10**20)
        check(type(a) is dict and type(a['checks']) is int and a==dict(checks=count,
              saving='1450670769/10000000000',local_reserve='1/100000000',
              semantic_increment=str(inc),coefficient=str(score)), 'ledger')
        rows.append(a)
    out = runpy.run_path(str(ROOT/'cut_cert.py'))['run'](dict(phase=phase))
    check(type(out) is dict and json.dumps(out,sort_keys=True)==json.dumps(expected,sort_keys=True)
          and out==expected, 'certificate')
    return dict(cut=out,semantic=rows,complete=True)

def unique(pairs):
    check(len(pairs)==len(dict(pairs)), 'duplicate')
    return dict(pairs)

if __name__=='__main__':
    if len(sys.argv)==1:
        req = json.load(sys.stdin,object_pairs_hook=unique)
    else:
        check(len(sys.argv)==3 and sys.argv[1]=='--phase', 'arguments')
        req = dict(phase=sys.argv[2])
    print(json.dumps(run(req),sort_keys=True))
    if len(sys.argv)>1 and sys.platform=='linux':
        import resource
        print('peak_rss_kib',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,file=sys.stderr)
        secs,ns = divmod(perf_counter_ns()-start,10**9)
        print('wall_seconds',f'{secs}.{ns:09d}',file=sys.stderr)
