'Two deterministic experiments. Both phases are necessary.'
import gc,json,runpy,sys;gc.disable()
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT=Path('/snapshot/files')
if not ROOT.is_dir():
 ROOT=Path(__file__).resolve().parent
LOCK='dd06c2bdcf5ed661255bfb85bf6d2f358b8903e6813898a294c8de5759700173'
ROWS=((-84,15),(15,264))
PARTS=[[45392718759492695573011368331291,45326093747813444695284493758980,144333857331908140772334398,7112516827344623038086295676,1354199348678762098232241450,129286989677906796663762480,4203807171635890445668763811,935333923616491944483802274,18963981714915413585866437],[180856797475619566955822019316212,351146019918248240007914227851708,315757641475312026808164078,18360366305513569365541418944,99166977776076096471381888,192732581375953896019796640,5490838575215632132848278038,2920292991708185220800640,6121784008961121190711398],[544975939800688104737485857604160,2825891256741611919177392834414016,1571463915173185909564145472,11440950708696188390596567680,306310346608219955702749440,383321501508760023000729600,1063493282199907645253293120,421535889310351605088886272,3039873092303216864477120]]
UNIT=10**15
def require(test,reason):
 if not test:
  raise ValueError(reason)
def unique(items):
 obj=dict(items);require(len(items)==len(obj),'duplicate key')
 return obj
def replay(phase):
 files=['bound.json','cut_cert.py','gain.py','graph.md','proof.md','witness.b85','submission.json'];digests=[sha256((ROOT/name).read_bytes()).digest()for name in files]
 require(sha256(b''.join(digests)).hexdigest()==LOCK,'file binding');s=runpy.run_path(str(ROOT/'cut_cert.py'))
 law=s['state'](s['TRITS']+b'\n');card=json.loads(s['b85decode'](s['CARD']),object_pairs_hook=unique)
 totals,credits=card['sums'],card['pay'];require(len(credits)==5 and len(totals)==5 and all(type(x)is int and x>0 for x in totals+credits),'ticket')
 index=('first','second').index(phase);result=dict(phase=phase,rows=ROWS[index],witness_sha256=sha256((ROOT/'witness.b85').read_bytes()).hexdigest())
 if index==0:
  flip=runpy.run_path(str(ROOT/'gain.py'))['flip'];sums,bounds=flip(law,s)
  require(sums==totals,'five sums')
  def loss(row):
   return F((row[3]+row[5])*s['E'],4096*s['kB']*8*144*(s['PI']-2))
  bounds[1]+=bounds.pop()-2*loss(PARTS[0])/3-3*sum(map(loss,PARTS[1:]))/98
  for value,paid in zip(bounds,credits,strict=True):
   require(paid<value*UNIT,'strict credit')
  result.update(sums=list(map(str,sums)),certificates=list(map(str,bounds)))
 else:
  result.update(requires='first',requires_subtotal=[list(map(str,p))for p in PARTS[:2]])
 mid=ROWS[0][1];part=list(s['groups']([ROWS[1]]if index else[(-84,0),(0,mid)],law))
 require(part==(PARTS[2:]if index else PARTS[:2]),'integral subtotal');result['subtotal']=[list(map(str,p))for p in part]
 combined=list(map(sum,zip(*PARTS,strict=True)));cut=s['finish'](combined)
 y,x,c=(F(cut[key])for key in('mu_lo','mu_hi','C_up'));require((y,x,c)==(F('499470433208127/1000000000000000'),F('499471078851979/1000000000000000'),F('119547360380147/1000000000000000')),'integration')
 a,b,f,g,p=[F(k,UNIT)for k in credits]
 result['pay']=credits
 require(0<a+3*b+5*(f+g)<F(1,2)-x<=F(1,2)-y<p,'fair interpolation')
 cap=F(int((c-a-b-f-g)*UNIT)+1,UNIT)
 require(0<c-a-b-f-g<cap==F(119327940434363,UNIT),'cut')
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
  request=json.load(sys.stdin,object_pairs_hook=unique);require(type(request)is dict and request.keys()=={'phase'},'request')
  phase=request['phase']
 else:
  require(len(sys.argv)==3 and sys.argv[1]=='--phase','usage');phase=sys.argv[2]
 print(json.dumps(replay(phase),sort_keys=True,separators=(',',':')))
