import json, runpy, sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT = Path('/snapshot/files')
if not ROOT.is_dir():
    ROOT = Path(__file__).resolve().parent
SHA = '65f3a9131d515aca1bc5f5916ce4d52b40153288574df0d464e92842292dcdb1'
LOCK = '83d69e2a07a1a858ab34b642792ac42e6f65837dd7c890ac20c583a5fecd772d'
KEYS = 'T V_up mu_lo mu_hi abs_e_up neg_g_up R_up tail_mass_up eD_up gF2_up squares_up d_mu C_up fair_up c_cert b_cert L_plus_d'.split()
VALUES = '-7116061/20000000 119523415341/1000000000000 49999969307/100000000000 500000336027/1000000000000 1957671/500000000000 1004581/1000000000000 12273/200000000000 2623/1000000000000 1279113/1000000000000 502133/1000000000000 51/4000000000 336027/1000000000000 956232922833/8000000000000 956235611049/8000000000000 23905823071/200000000000 84007/250000000000 750529288079501299667/143434938426000000000'.split()
def check(ok, name):
    if not ok:
        raise ValueError(name)
EDGES=[-96, 0, 4, 14, 30, 50, 78, 113, 147, 194, 276]
EXPECTED=[
 [45388930626937309588403598148800,45393181186149155961634478152991,95313998726746826424234689,5916945503635406186218901744,5208917957190415096430011009,275698028839157988227103600,3511437397924871386235087923,2660497004985809190600440318,22745077876625874167527433],
 [35665592284491013087793135846962,56874998055381211987899696566062,124087229798515213840616148,11043576277699081801143331428,858820732023214866432769884,49997918033462789408604600,3795319594399614233864780612,87777526775082814658175956,2044599559244813952446626],
 [130147830980556881050009683564624,259969549695851351083094254238768,254154404109951213945347360,2381451515423301460766829376,101986834892553419173290240,98313250469522225448960,473282484554763634847729680,38151333947915328116549952,81719365769352540897440],
 [244181784087402644364558868061568,681767088946719691960837795177600,248597854089686102776404480,1041547411028816357640535168,12058082800903494178513664,1224329860846669647191040,196192096239436221370945280,19418246734433855312990336,6392518511551277107584],
 [212754720297032178697336188140032,924760078873499794548655874836608,320589655745487386465394176,625494350482009540699257600,28111114761002598655413248,691468036741656351129600,123641331245428320474175488,44000355915694336589787776,1525297504597937208960],
 [92193860434912866094149841394176,847450629871275398202201751119104,467746489180310160299398400,788016122595243417346877440,40074487865671616522029568,1962246525448597084569600,86496412095044729421437696,24788738327039911280033280,15869612610169310354944],
 [10544250204200207997221479748096,351821839026857796357758439248640,363867898730926524668330496,1479967610143265699433863680,102928580880959075105035264,8479099038628299789619200,37226532355240402390776576,137271171332237439979330560,60956863932197308470784],
 [232456368747528208174232603392,53080686334262357425122221361152,115086271893986335275051008,1431665576230729370971531264,67953515879088295598196992,21355425352006010000409600,7891801851084431478911232,116683238663311748824312320,616087963320310498711808],
 [2480931081792136452265992960,4608706503519710126820124901120,49138647650816115924470016,522442241894062784476436480,31254362084136544810828032,19053375623366598123171840,3339217783833724323268864,54037799010201256959746048,941967176296627032033280],
 [18970479322243241014726656,51191202884502206386436698112,22759694840022569355513856,12012018230925254077267968,12076936023419306350612480,8875045083881139333857280,518408302656892438360064,23068384721631880406114304,4972693710354270303117312],
]
N=len(EXPECTED)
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
    check(len(EDGES)==N+1 and EDGES[0]==-96 and EDGES[-1]==276 and
          all(l<h for l,h in zip(EDGES,EDGES[1:])),'partition')
    check(phase in CUT+LED+['first','second','combine'],'phase')
    ns=runpy.run_path(str(ROOT/'cut_cert.py'))
    parts=[part(i,v) for i,v in enumerate(EXPECTED)]
    if phase in CUT:
        i=CUT.index(phase)
        indices=range(i,i+1)
    elif phase=='first':indices=range(N//2)
    elif phase=='second':indices=range(N//2,N)
    else:indices=[]
    if indices:
        it=ns['groups'](EDGES[i:i+2] for i in indices)
        for i,v in zip(indices,it,strict=True):
            match(v,EXPECTED[i])
            parts[i]=part(i,v)
        if phase in CUT:return parts[i]
    total=lambda a:[sum(map(int,col)) for col in zip(*(p['sums'] for p in a),strict=True)]
    if received is not None:
        check(type(received) is list and len(received)==N+2,'count')
        match(received[:N],parts)
        parts=received[:N]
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
        match(a,dict(checks=(7092,199)[i],saving='296779277/2000000000',
            local_reserve='1/10000000000',semantic_increment='296779277/6000000000',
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
        res.update(verified_rows=[-96,EDGES[N//2]],remaining={'phase':'second'})
    else:
        sums=total(parts)
        out=ns['finish'](sums)
        match(out,expected)
        T,v,lo,hi,e,g,r,tail,x,y,z,d,c,fair=map(F,VALUES[:-3])
        check(0<=lo<=hi<=1 and 0<=v<=3 and 0<=2*r<=1 and
              all(0<=a<=1 for a in (e,g,tail,x,y/2,z/3)),'ranges')
        check(c==v+3*(x+y+z)+6*r-F(153,8)*tail,'exterior')
        check(d==max(F(1,2)-lo,hi-F(1,2)) and fair==max(c+d,6*d),'bias')
        check(0<c<cap==F(c*10**12//1+1,10**12),'cap')
        check(0<=d<bias==F(d*10**12//1+1,10**12),'bias cap')
        res.update(cut=out,combined_sums=list(map(str,sums)),from_outputs=received is not None)
        if phase=='second':
            res.update(verified_rows=[EDGES[N//2],276],requires='first',
                       requires_subtotal=list(map(str,total(parts[:N//2]))))
        elif received is None:res.update(requires='all cut checkpoints')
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
