"""Two deterministic experiments. Both phases are necessary."""
import gc,json,runpy,sys;gc.disable()
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT=Path('/snapshot/files')
if not ROOT.is_dir():
    ROOT=Path(__file__).resolve().parent
LOCK='cc4b96c1517dc60d2f8099e346f17680bdb04b373ccc90e9ac519a7cf1effd22'
ROWS=((-84,15),(15,264))
PARTS=[[45392720816069377915336615108891,45326093748780457352973201422340,145257220930361140395530558,7112578718521630993590295164,1354199348678762098232241450,129286989677906796663762480,4203864315925684464728621219,935333923616491944483802274,18963981739436174860818885],[180856799081262321027974551634036,351146019918082086673886473377148,317301786585401824583409982,18370990417509431191194776288,99166977776076096471381888,192732581375953896019796640,5493089480154701583971853814,2920292991708185220800640,6144929868929012722110310],[544975952620832191017191773896896,2825891256743194380313001267661504,1580611538851867928782417984,11469704913972369880492025984,306310346608219955702749440,383321501508760023000729600,1065556154350967255639639168,421535889310351605088886272,3040697857504751378014720]]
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
    require(len(credits)==5 and len(totals)==5 and all(type(x) is int and x>0 for x in totals+credits),'ticket')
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
    part=list(s['groups']([ROWS[1]] if index else [(-84,0),(0,mid)],law))
    require(part==(PARTS[2:] if index else PARTS[:2]),'integral subtotal')
    result['subtotal']=[list(map(str,p))for p in part]
    combined=list(map(sum,zip(*PARTS,strict=True)))
    cut=s['finish'](combined)
    y,x,c=(F(cut[key])for key in ('mu_lo','mu_hi','C_up'))
    require((y,x,c)==(F('99894086281627/200000000000000'),F('49947108065271/100000000000000'),F('59773682489289/500000000000000')),'integration')
    a,b,f,g,p=[F(k,UNIT)for k in credits]
    result['pay']=credits
    require(0<a+3*b+5*(f+g)<F(1,2)-x<=F(1,2)-y<p,'fair interpolation')
    cap=F(int((c-a-b-f-g)*UNIT)+1,UNIT)
    require(0<c-a-b-f-g<cap==F(119327945226037,UNIT),'cut')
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
        require(type(request) is dict and request.keys()=={'phase'},'request')
        phase=request['phase']
    else:
        require(len(sys.argv)==3 and sys.argv[1]=='--phase','usage')
        phase=sys.argv[2]
    print(json.dumps(replay(phase),sort_keys=True,separators=(',',':')))
