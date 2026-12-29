"""Two deterministic experiments. Both phases are necessary."""
import gc,json,runpy,sys;gc.disable()
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT=Path('/snapshot/files')
if not ROOT.is_dir():
    ROOT=Path(__file__).resolve().parent
LOCK='4eaa74c7eb2e0eb4ea5011ec53c5445a125fff7a26cb2cf88ca5e55e13f5bb44'
ROWS=((-84,15),(15,264))
PARTS=[[45392720151383422338984900615195,45326093748570602023290684818436,144986067644680097902757950,7112562764689451659808692348,1354199348678762098232241450,129286989677906796663762480,4203847810039723085301871267,935333923616491944483802274,18963981730845834129707461],[180856798782793626664137885137140,351146019917832113639179004632252,317006645834733112038217662,18368343566640390681646595936,99166977776076096471381888,192732581375953896019796640,5492526337004783597811917494,2920292991708185220800640,6139351773529994044087782],[544975948932728688253170963198528,2825891256743195897927301379775488,1578135345303563964690720128,11461561574656920240221150080,306310346608219955702749440,383321501508760023000729600,1065141541582112351394864128,421535889310351605088886272,3040460700884507203063168]]
UNIT=10**15
def require(test,reason):
    if not test:
        raise ValueError(reason)
def unique(items):
    obj=dict(items)
    require(len(items)==len(obj),'duplicate key')
    return obj
def replay(phase):
    files=['bound.json','cut_cert.py','gain.py','graph.md','proof.md','witness.b85','submission.json']
    digests=[sha256((ROOT/name).read_bytes()).digest()for name in files]
    require(sha256(b''.join(digests)).hexdigest()==LOCK,'file binding')
    s=runpy.run_path(str(ROOT/'cut_cert.py'))
    law=s['state'](s['TRITS']+b'\n')
    card=json.loads(s['b85decode'](s['CARD']),object_pairs_hook=unique)
    totals,credits=card['sums'],card['pay']
    require(len(credits)==5 and len(totals)==5 and all(type(x)is int and x>0 for x in totals+credits),'ticket')
    index=('first','second').index(phase)
    result=dict(phase=phase,rows=ROWS[index],witness_sha256=sha256((ROOT/'witness.b85').read_bytes()).hexdigest())
    if index==0:
        flip=runpy.run_path(str(ROOT/'gain.py'))['flip']
        sums,bounds=flip(law,s)
        require(sums==totals,'five sums')
        def loss(row):
            return F((row[3]+row[5])*s['E'],4096*s['kB']*8*144*(s['PI']-2))
        bounds[1]+=bounds.pop()-2*loss(PARTS[0])/3-3*sum(map(loss,PARTS[1:]))/98
        for value,paid in zip(bounds,credits,strict=True):
            require(paid<value*UNIT,'strict credit')
        result.update(sums=list(map(str,sums)),certificates=list(map(str,bounds)))
    else:
        result.update(requires='first',requires_subtotal=[list(map(str,p))for p in PARTS[:2]])
    mid=ROWS[0][1]
    part=list(s['groups']([ROWS[1]]if index else[(-84,0),(0,mid)],law))
    require(part==(PARTS[2:]if index else PARTS[:2]),'integral subtotal')
    result['subtotal']=[list(map(str,p))for p in part]
    combined=list(map(sum,zip(*PARTS,strict=True)))
    cut=s['finish'](combined)
    y,x,c=(F(cut[key])for key in('mu_lo','mu_hi','C_up'))
    require((y,x,c)==(F('249735215939827/500000000000000'),F('499471080181049/1000000000000000'),F('23909472758517/200000000000000')),'integration')
    a,b,f,g,p=[F(k,UNIT)for k in credits]
    result['pay']=credits
    require(0<a+3*b+5*(f+g)<F(1,2)-x<=F(1,2)-y<p,'fair interpolation')
    cap=F(int((c-a-b-f-g)*UNIT)+1,UNIT)
    require(0<c-a-b-f-g<cap==F(119327943987196,UNIT),'cut')
    score=1+F(1,2)/cap+F(1497742839,30000000000)
    bound=json.loads((ROOT/'bound.json').read_bytes(),object_pairs_hook=unique)
    zero,one=[dict(numerator=str(i),denominator='1')for i in range(2)]
    coeff=dict(numerator=str(score.numerator),denominator=str(score.denominator))
    coords=dict(coefficient=coeff,exponent=one)
    leading=dict(kind='polynomial_log',log_exponent=zero,loglog_exponent=zero,**coords)
    require(bound==dict(version='circuitbreaker-expression-v2',
        convention='uniform-np-full-b2-actual-length-all-lengths-v1',
        family='The fixed total norm-one predicate in proof.md §A.',
        theorem='The fixed family satisfies the eventual full-B2 bound.',
        projection=dict(kind='finite',**coords),guarantee=dict(kind='eventual_lower_bound',
        leading=leading,remainder=dict(kind='explicit',terms=[]))),'declaration')
    logs=[s['semantic'](i,cap*10**20)for i in range(2)]
    for i,data in enumerate(logs):
        require(data==dict(checks=(8825,274)[i],local_reserve='1/10000000000',
            saving='1497742839/10000000000',semantic_increment='499247613/10000000000',
            coefficient=str(score)),'ledger')
    return dict(**result,cut=cut,cap=str(cap),coefficient=str(score),ledgers=logs,all_passed=True)
if __name__=='__main__':
    if len(sys.argv)==1:
        request=json.load(sys.stdin,object_pairs_hook=unique)
        require(type(request)is dict and request.keys()=={'phase'},'request')
        phase=request['phase']
    else:
        require(len(sys.argv)==3 and sys.argv[1]=='--phase','usage')
        phase=sys.argv[2]
    print(json.dumps(replay(phase),sort_keys=True,separators=(',',':')))
