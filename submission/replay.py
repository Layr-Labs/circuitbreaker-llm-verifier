import json, runpy, sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

ROOT = Path('/snapshot/files')
if not ROOT.is_dir():
    ROOT = Path(__file__).resolve().parent
SHA = '453ad336c6d071c4d5c21f7eebad7a198d9ab71d49772d3969670e11ab773343'
LOCK = '7a999ed9ab91363cd7b91935e3d906392bd59053bd36bccb9318824c448add6a'
KEYS = 'T V_up mu_lo mu_hi abs_e_up neg_g_up R_up tail_mass_up eD_up gF2_up squares_up d_mu C_up fair_up c_cert b_cert L_plus_d'.split()
FIRST='748942144733797925064928526984305 2638416496732490291530933378108078 2387755512758624199067672685 27515145335007044427917259220 14248243832442494645190954859 323921785187014000931209320 9861700759271589153263851328 3354187582612921090523897330 53157516827416134251296028'.split()
VALUES = '-3558029/10000000 119523648053/1000000000000 12499986547/25000000000 500000515123/1000000000000 4869157/1000000000000 2269593/1000000000000 25659/250000000000 1329/125000000000 7771/5000000000 617077/1000000000000 40763/1000000000000 13453/25000000000 29882674163/250000000000 29882808693/250000000000 119530696653/1000000000000 538121/1000000000000 2084367178647543381931/398435655510000000000'.split()

def check(ok, name):
    if not ok:
        raise ValueError(name)

def rational(s):
    check(type(s) is str and 0 < len(s) <= 256, 'rational')
    x = F(s)
    check(str(x) == s, 'canonical')
    return x

def run(req):
    check(type(req) is dict and {'phase'} <= req.keys() <= {'phase','requires_subtotal'}, 'request')
    phase = req['phase']
    check(type(phase) is str and phase in ('first','second'), 'phase')
    check((phase=='second') == ('requires_subtotal' in req), 'subtotal binding')
    if phase=='second':
        check(req['requires_subtotal'] == FIRST, 'requires_subtotal')
    files = 'bound.json cut_cert.py gain.py graph.md proof.md submission.json witness.b85'
    hashes = [sha256((ROOT/name).read_bytes()).digest() for name in files.split()]
    check(hashes[-1].hex() == SHA and sha256(b''.join(hashes)).hexdigest() == LOCK, 'files')
    expected = dict(zip(KEYS,VALUES,strict=True),phase='all',sha256=SHA)
    T,v,lo,hi,e,g,r,tail,x,y,z,d,c,fair,cap,bias,score = map(rational,VALUES)
    check(T == F(-3558029,10000000) and 0<=lo<=hi<=1 and 0<=v<=3 and
          0<=2*r<=1 and all(0<=a<=1 for a in (e,g,tail,x,y/2,z/3)), 'ranges')
    check(c == v + 3*(x + y + z) + 6*r - F(153, 8)*tail, 'joint exterior')
    check(d == max(F(1,2) - lo, hi - F(1,2)), 'bias')
    check(fair == max(c + d, 6*d), 'fair')
    check(0 < c < cap == F(c*10**12 // 1 + 1, 10**12), 'cap')
    check(0 <= d < bias == F(d*10**12 // 1 + 1, 10**12), 'bias cap')
    check(cap==F(119530696653,1000000000000) and bias==F(538121,1000000000000), 'endpoints')
    inc = F(483557381,10**10)
    check(score == 1 + (F(1,2)-bias)/cap + F(483557381, 10**10), 'score')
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
    for i,count in enumerate((5772,11)):
        a = ledger(i,cap*10**20,bias*10**20)
        check(type(a) is dict and type(a['checks']) is int and a==dict(checks=count,
              saving='1450672143/10000000000',local_reserve='1/10000000000',
              semantic_increment=str(inc),coefficient=str(score)), 'ledger')
        rows.append(a)
    cc = runpy.run_path(str(ROOT/'cut_cert.py'))
    out = cc['run'](dict(phase=phase))
    check(type(out) is dict and out.get('sha256')==SHA and out.get('phase')==phase
          and out.get('rows')==([-84,70] if phase=='first' else [70,264])
          and type(out.get('subtotal')) is list and len(out['subtotal'])==9
          and all(type(x) is str and str(int(x))==x for x in out['subtotal']), 'subtotal')
    if phase=='first':
        check(out['subtotal']==FIRST, 'first subtotal')
        return dict(phase=phase,subtotal=out['subtotal'],semantic=rows,complete=False,
                    followup=dict(phase='second',requires_subtotal=out['subtotal']))
    total = [int(a)+int(b) for a,b in zip(FIRST,out['subtotal'],strict=True)]
    cut = cc['finish'](total)
    check(json.dumps(cut,sort_keys=True)==json.dumps(expected,sort_keys=True)
          and cut==expected, 'certificate')
    return dict(phase=phase,subtotal=out['subtotal'],cut=cut,semantic=rows,complete=True)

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
