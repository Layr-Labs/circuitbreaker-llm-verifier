"""Two complementary replays or independent range checks. See proof.md."""
import json, runpy, sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

ROOT = Path('/snapshot/files')
if not ROOT.is_dir():
    ROOT = Path(__file__).resolve().parent
SHA = '7e1e27d19ebad9992388e909bd9e3fb1dd775c7067a26ecbf2b99531102048c5'
LOCK = 'afd6a5678d790b8b65cd708c97577114a8e8cdb48ec23b329509b66e4fff762f'
KEYS = 'T V_up mu_lo mu_hi abs_e_up neg_g_up R_up tail_mass_up eD_up gF2_up squares_up d_mu C_up fair_up c_cert b_cert L_plus_d'.split()
VALUES = '-3556061/10000000 119527879659/1000000000000 499918299529/1000000000000 499919143369/1000000000000 14442689/1000000000000 496259/250000000000 117813/1000000000000 1329/125000000000 3995479/1000000000000 63731/125000000000 38003/1000000000000 81700471/1000000000000 11954201319/100000000000 119623713661/1000000000000 119460708191/1000000000000 44837/100000000000 18761407363015092168689/3583821245730000000000'.split()

def check(ok, name):
    if not ok:
        raise ValueError(name)

EDGES=[-84,-10,2,9,17,25,35,45,57,70,84,101,120,139,155,174,194,221,264]
N=18
H=8
TAGS='914522a9a8edc103ce08af0f14ee67e8 a923e6ac1fef84f9f003fc42c66abc9d 19095671647d4f3a34e97a674804e726 fd604128e25432d9da95a8f17ac17920 ab37ea3609e4a5564008738ec7ccb368 3faf67d5f6298fa744f50ce458296e5c 28f9b730108768b4beefc53a9a2eb52c 950da6dde1b834e6ff0e5ba087968bef 163252849de1653b05515cfdf6fcd309 54ab4f1e38233e2ef6e987102f55af50 414e65e1d745dcfbb824622942b01f46 6e7035e3d7faa50ee37ded705bbc434a 8cf4b3f88db1c178c807d785e2e9ba8d 09c2f6eabac2ab328dc90da114c7db49 40276d5035e63f8129819ead96794388 673eaeca175e01b5fc358920f510113f 75f81345e9a4bcba5616a479dd6e7bd3 04a564fbee3bd9522fe6cfbb388d7a30'.split()
SUB=[[708226390651101745433502813254062,2240001495989970212854728463060061,1610681769706905556767588976,84425529512730513176359998458,12458080431492399503686340932,490140987680205138221291520,25347625745436727795148262513,2752294598098935858671111305,36804316844177198557809372],[62914181318698095052755389668096,985251947990512054849654201136128,1059910092424349980349975296,8683689045779724526265802752,279896393247939365835293184,235638515001654400959221760,360831772642431936646478720,399828740753402396595196416,2592734414274573339764992]]
def tag(i,p):
    match(p,part(i,p['sums']))
    match(sha256(','.join(p['sums']).encode()).hexdigest()[:32],TAGS[i])
CUT=['cut%02d'%i for i in range(N)]
LED=['ledger0','ledger1']
def match(a,b):
    check(json.dumps(a,sort_keys=True)==json.dumps(b,sort_keys=True),'checkpoint')

def part(i,v):
    return dict(phase=CUT[i],rows=EDGES[i:i+2],sums=list(map(str,v)))

def replay(phase,received=None):
    files='bound.json cut_cert.py gain.py graph.md proof.md submission.json witness.b85'
    hashes=[sha256((ROOT/name).read_bytes()).digest() for name in files.split()]
    check(hashes[-1].hex()==SHA and sha256(b''.join(hashes)).hexdigest()==LOCK,'files')
    check(len(EDGES)==N+1 and EDGES[0]==-84 and EDGES[-1]==264 and
          all(l<h for l,h in zip(EDGES,EDGES[1:])),'partition')
    check(phase in CUT+LED+['first','second','combine'],'phase')
    ns=runpy.run_path(str(ROOT/'cut_cert.py'))
    parts=[None]*N
    if phase in CUT:
        i=CUT.index(phase)
        indices=range(i,i+1)
    elif phase=='first':indices=range(H)
    elif phase=='second':indices=range(H,N)
    else:indices=[]
    if indices:
        it=ns['groups'](EDGES[i:i+2] for i in indices)
        for i,v in zip(indices,it,strict=True):
            parts[i]=part(i,v)
            tag(i,parts[i])
        if phase in CUT:return parts[i]
    total=lambda a:[sum(map(int,col)) for col in zip(*(p['sums'] for p in a),strict=True)]
    if received is not None:
        check(type(received) is list and len(received)==N+2,'count')
        for i,p in enumerate(received[:N]):tag(i,p)
        parts=received[:N]
    if received is not None or phase=='first':match(total(parts[:H]),SUB[0])
    if received is not None or phase=='second':match(total(parts[H:]),SUB[1])
    expected=dict(zip(KEYS,VALUES,strict=True),sha256=SHA)
    cap,bias,score=map(F,VALUES[-3:])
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
    ledger=runpy.run_path(str(ROOT/'gain.py'))['semantic']
    def verify(i):
        a=ledger(i,cap*10**20,bias*10**20)
        match(a,dict(checks=(7081,200)[i],saving='1486677679/10000000000',
            local_reserve='1/10000000000',semantic_increment='1486677679/30000000000',
            coefficient=str(score)))
        return dict(phase=LED[i],**a)
    if phase in LED:return verify(LED.index(phase))
    led=[verify(0),verify(1)]
    if received is not None:
        match(received[N:],led)
        led=received[N:]
    for a in led:
        check(score==1+(F(1,2)-bias)/cap+F(a['saving'])/3,'joint')
    res=dict(phase=phase,semantic=led,integrated=[CUT[i] for i in indices])
    if indices:
        ran=[parts[i] for i in indices]
        res.update(ranges=ran,subtotal=list(map(str,total(ran))))
    if phase=='first':
        u,q=ns['flip'](ns['state']((ROOT/'witness.b85').read_bytes()))
        check(u==21372662280030478711 and q>F(81305,10**9),'flip')
        res.update(flip_sum=str(u),mass_lower=str(q),verified_rows=[-84,EDGES[H]],remaining={'phase':'second'})
    else:
        halves=[total(g) if g[0] else a for g,a in zip((parts[:H],parts[H:]),SUB)]
        sums=list(map(sum,zip(*halves)))
        out=ns['finish'](sums)
        match(out,expected)
        T,v,lo,hi,e,g,r,tail,x,y,z,d,c,fair=map(F,VALUES[:-3])
        check(0<=lo<=hi<=1 and 0<=v<=3 and 0<=2*r<=1 and
              all(0<=a<=1 for a in (e,g,tail,x,y/2,z/3)),'ranges')
        check(c==v+3*(x+y+z)+6*r-F(153,8)*tail,'exterior')
        check(d==max(F(1,2)-lo,hi-F(1,2)) and fair==max(c+d,6*d),'bias')
        p=F(81305,10**9)
        check(0<cap==c+F(1,10**12)-p,'cap')
        check(bias==max(hi+p-F(1,2),F(1,2)-lo-p)+F(1,10**12),'bias cap')
        res.update(cut=out,combined_sums=list(map(str,sums)),from_outputs=received is not None)
        if phase=='second':
            res.update(verified_rows=[EDGES[H],264],requires='first',
                       requires_subtotal=list(map(str,SUB[0])))
        elif received is None:res.update(requires='both ranges and flip')
    return res

def unique(pairs):
    check(len(pairs)==len(dict(pairs)), 'duplicate')
    return dict(pairs)

if __name__=='__main__':
    args=sys.argv[1:]
    if not args:
        req=json.load(sys.stdin,object_pairs_hook=unique)
        check(type(req) is dict and req.keys()=={'phase'},'request')
        result=replay(req['phase'])
    elif args==['--collect']:
        result=replay('combine',json.load(sys.stdin,object_pairs_hook=unique))
    else:
        check(len(args)==2 and args[0]=='--phase','usage')
        result=replay(args[1])
    print(json.dumps(result,sort_keys=True,separators=(',',':')))
