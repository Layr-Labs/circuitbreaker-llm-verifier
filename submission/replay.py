"""Two complementary replays. See proof.md."""
import json, runpy, sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT = Path('/snapshot/files')
if not ROOT.is_dir():
    ROOT = Path(__file__).resolve().parent
SHA = '51dbaa79c88a817290f33101a648541d3bafcc95e0fee08d4f9146584ea02b3b'
LOCK = '07342796d87f121b33e9148db77411f878df490e579f6b97ce9127b81cb8b152'
KEYS = 'T V_up mu_lo mu_hi abs_e_up neg_g_up R_up tail_mass_up eD_up gF2_up squares_up d_mu C_up fair_up c_cert b_cert L_plus_d'.split()
VALUES = '-7116061/20000000 119523415423/1000000000000 249999838141/500000000000 500000320077/1000000000000 3954767/1000000000000 1091/625000000 37053/500000000000 2623/1000000000000 80331/62500000000 518297/1000000000000 2607/200000000000 161859/500000000000 38249363129/320000000000 956236667969/8000000000000 119529259779/1000000000000 323719/1000000000000 1250882474552518933261/239058519558000000000'.split()
def check(ok, name):
    if not ok:
        raise ValueError(name)
EDGES=[-96, -40, 0, 20, 30, 42, 70, 115, 170, 225, 276]
EXPECTED=[
 [2050598273471538608332800,349839090614905985810432,599385768914045689044992,530966096859559394672640,578406824419934352773120,1645755639205802803200,13932455854979321856000,1124141792269611710791680,13433484443729063936],
 [45388932499109171366347858129532,45393177459407290352117381126358,94759024109069554279054781,5915127915072035992045175789,5207132748449788158457992341,322077536555226457993702740,3510026406422728969790847799,2662508828391414641647563509,22786255340781277972277081],
 [258321934557445959225254442937318,545020490046859901531728611770372,473093566497767287577435322,14098148962777311619747964104,5722762716518440952259255380,66697554816348123303674820,4371490274568832015012862250,195908546239575749682641144,3300429647376537617497656],
 [151673268115985124360252459008000,453591044414060426618087999486336,154315564678985808309684736,537324212100903596497067264,9886339593361664151909248,69114321508492193955840,116019084566647172976271488,17390322968697903420950016,2458283057657929936256],
 [145873729449109554779624344469120,572821920670143802702875397415296,198036037565150823128631936,401493430102730411804167040,16198913410979660282524800,201935025386752919961600,85506020571136080355032704,25592581748775781177599616,862490034339105855872],
 [147683201802241158640388303323776,1021589790460905316942986291792128,457152330999410286980440576,839394786753195667427802752,45256609307701318014840320,2405364764890266145658880,122377810988451599709487616,45790492608620372759127808,12934616507363134678144],
 [21988006346616956367344050678016,536714022411977827479529997903360,509678077208784543742350336,1792127646992164205450378752,130752000561644269997912064,14414357819052952686766080,58325504071673279047399424,164955196718568889174562304,70915536539237842615808],
 [182727910860876580082528262400,50051159348301721643714462098944,135071451355890334625798400,1849187215400413888339229696,88274526505755035238198528,44879091015773386419701760,9653182740312361654780928,152863122731000985955917824,903470899273235572412416],
 [118366974134518735132006400,594905353265248670673940525056,34882365415799735435732992,60966402890472311306043392,20748213806052891267643392,16424599062547499798200320,1823916287121839978147840,37194628528128696775626752,3778895626801440093870080],
 [4612286485600290644783104,1333573772362129309593989120,6458246874518496024940544,3175063497532486965805056,3321780329294209990967296,2461703208946537602908160,739488199869964288,6643557787398093460594688,2467742810412898342764544],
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
