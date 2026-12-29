'Two deterministic experiments. Both phases are necessary.'
import gc,json,runpy,sys;gc.disable()
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT=Path('/snapshot/files')
if not ROOT.is_dir():ROOT=Path(__file__).resolve().parent
LOCK='f4e83208ac72ee1e377814b398c27d19da7d7943325164dab4fdc15a554449a1'
ROWS=((-84,0),(0,264))
PARTS=[[0x23c795137720d76f4ac79683131,0x23b96ebce7df4786b2d3ad5e5e0,0x7228f1ef787f3683c315d2,0x8da8f39010e21fadccc7393,0x42ca5855f6007238e941f96,0xa31b06cffbe89bf5b892b8,0xb27a1f93881a684d242918f,0x2d1667bd504f952f07ddbfe,0xf013e997c8cb789c8144a],[0x23c9b796cc8f719380a9f166de70,0x9c9a66b64bddc3c00f34cba94e26,0x569dfd84256711e597b8ef4,0x13383acd4c8b51836b2c7740,0x119233a1d5f4899d2bd8600,0x8eec73e583280c15aecf580,0x13b820bd59c7f02449fd8fb2,0x13411f3ebddab4522a45200,0x5288e684f2d5ae5265e56]]
UNIT=10**15
def require(test,reason):
 if not test:raise ValueError(reason)
def unique(items):obj=dict(items);require(len(items)==len(obj),'duplicate key');return obj
def replay(phase):
 files=['bound.json','cut_cert.py','gain.py','graph.md','proof.md','witness.b85','submission.json'];digests=[sha256((ROOT/name).read_bytes()).digest()for name in files];require(sha256(b''.join(digests)).hexdigest()==LOCK,'file binding');s=runpy.run_path(str(ROOT/'cut_cert.py'));law=s['state'](s['TRITS']+b'\n');card=json.loads(s['b85decode'](s['CARD']),object_pairs_hook=unique);totals,credits=card['sums'],card['pay'];require(len(credits)==6 and len(totals)==8 and all(type(x)is int and x>0 for x in totals+credits),'ticket');index=('first','second').index(phase);result=dict(phase=phase,rows=ROWS[index],witness_sha256=sha256((ROOT/'witness.b85').read_bytes()).hexdigest())
 if index==0:
  flip=runpy.run_path(str(ROOT/'gain.py'))['flip'];sums,bounds=flip(law,s);require(sums==totals,'eight sums')
  def loss(row):return F(row[3]*s['E'],4096*s['kB']*8*144*(s['PI']-2))
  N=loss(PARTS[0]);S=sum(map(loss,PARTS[1:]))
  A,C,L,X,G,H,O,V,P=bounds;R=2*N/3+3*S/80;T=6*S/11
  bounds=[A,C+O-R,C+O+L+G-R-T,C+V+X+G-R-T,C+V+X+H-R-T,P]
  for value,paid in zip(bounds,credits,strict=True):require(paid<value*UNIT,'strict credit')
  result.update(sums=list(map(str,sums)),certificates=list(map(str,bounds)))
 else:result.update(requires='first',requires_subtotal=[list(map(str,p))for p in PARTS[:1]])
 part=list(s['groups']([ROWS[index]],law));require(part==[PARTS[index]],'integral subtotal');result['subtotal']=[list(map(str,p))for p in part];combined=list(map(sum,zip(*PARTS,strict=True)));cut=s['finish'](combined);y,x,c=(F(cut[key])for key in('mu_lo','mu_hi','C_up'));require((y,x,c)==(F('499348239330529/1000000000000000'),F('499348817354977/1000000000000000'),F('119548319183527/1000000000000000')),'integration');a,b,f,g,z,p=[F(k,UNIT)for k in credits];result['pay']=credits;require(0<b<f<g<z and 0<a+3*b+5*(f-b)+7*(g-f)+13*(z-g)<F(1,2)-x<=F(1,2)-y<p,'fair interpolation');cap=F(int((c-a-z)*UNIT)+1,UNIT);require(0<c-a-z<cap==F(0x6c82dfbddad1,UNIT),'cut');score=1+F(1,2)/cap+F(1497742839,30000000000);bound=json.loads((ROOT/'bound.json').read_bytes(),object_pairs_hook=unique);zero,one=[dict(numerator=str(i),denominator='1')for i in range(2)];coeff=dict(numerator=str(score.numerator),denominator=str(score.denominator));coords=dict(coefficient=coeff,exponent=one);leading=dict(kind='polynomial_log',log_exponent=zero,loglog_exponent=zero,**coords);require(bound==dict(version='circuitbreaker-expression-v2',
 convention='uniform-np-full-b2-actual-length-all-lengths-v1',
 family='The fixed total norm-one predicate in proof.md §A.',
 theorem='The fixed family satisfies the eventual full-B2 bound.',
 projection=dict(kind='finite',**coords),guarantee=dict(kind='eventual_lower_bound',
 leading=leading,remainder=dict(kind='explicit',terms=[]))),'declaration');logs=[s['semantic'](i,cap*10**20)for i in range(2)]
 for i,data in enumerate(logs):
  require(data==dict(checks=(8825,274)[i],local_reserve='1/10000000000',
 saving='1497742839/10000000000',semantic_increment='499247613/10000000000',
 coefficient=str(score)),'ledger')
 return dict(**result,cut=cut,cap=str(cap),coefficient=str(score),ledgers=logs,all_passed=True)
if __name__=='__main__':
 if len(sys.argv)==1:request=json.load(sys.stdin,object_pairs_hook=unique);require(type(request)is dict and request.keys()=={'phase'},'request');phase=request['phase']
 else:require(len(sys.argv)==3 and sys.argv[1]=='--phase','usage');phase=sys.argv[2]
 print(json.dumps(replay(phase),sort_keys=True,separators=(',',':')))