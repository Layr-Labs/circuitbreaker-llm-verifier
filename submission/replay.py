'Two deterministic experiments. Both phases are necessary.'
import gc,json,runpy,sys;gc.disable()
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT=Path('/snapshot/files')
if not ROOT.is_dir():ROOT=Path(__file__).resolve().parent
LOCK='d746ff7144eb542e162d9fcfdfb0f40fa090af5d64f83246bfc4cfb2f6f3a5f4'
ROWS=((-84,10),(10,264))
PARTS=[[0x23ce993553c5fbc0ac440abf111,0x23c128099ff01a3d14f6ff105e1,0x620b1460128e4b59d8c53d,0x16f49177d288535ce749f84c,0x43ed2a8583758159a154a76,0x6266b9740e2d89fdc10048,0xd9284edaafc0046729cdc78,0x2cf2f83d4179e1a39972caa,0xe64079f5dcdcb7da9f423],[0x5584c5962f262b3d163a0912be9,0x97ea8ebfd1b40aed2b9c37bc6d2,0x6e7931de1ee084aa0bca4f,0x363fbcd47a6b8795490cac78,0x259ebd810f872773762780,0x4478613954e0a61e7d1918,0x10cbb9cacc75feb5d733c9b9,0x78d816df241e28e6280,0x4f1305f2a4f1de80227ce],[0x1e71049675e116864374362b1c50,0x9324b644d29339f226b6d53fd6d0,0x43e8d873061d83012f22150,0x268aa61fb5f0792083828580,0xbd0f60645ebc3cfe6cc940,0xe52040f4dc3f6994085700,0x37c39bb22e3939ea9b881f0,0xfeee3202e338e21858d640,0x279e36630b446481619e0]]
UNIT=10**15
def require(test,reason):
 if not test:raise ValueError(reason)
def unique(items):obj=dict(items);require(len(items)==len(obj),'duplicate key');return obj
def replay(phase):
 files=['bound.json','cut_cert.py','gain.py','graph.md','proof.md','witness.b85','submission.json'];digests=[sha256((ROOT/name).read_bytes()).digest()for name in files];require(sha256(b''.join(digests)).hexdigest()==LOCK,'file binding');s=runpy.run_path(str(ROOT/'cut_cert.py'));law=s['state'](s['TRITS']+b'\n');card=json.loads(s['b85decode'](s['CARD']),object_pairs_hook=unique);totals,credits=card['sums'],card['pay'];require(len(credits)==5 and len(totals)==5 and all(type(x)is int and x>0 for x in totals+credits),'ticket');index=('first','second').index(phase);result=dict(phase=phase,rows=ROWS[index],witness_sha256=sha256((ROOT/'witness.b85').read_bytes()).hexdigest())
 if index==0:
  flip=runpy.run_path(str(ROOT/'gain.py'))['flip'];sums,bounds=flip(law,s);require(sums==totals,'five sums')
  def loss(row):return F((row[3]+row[5])*s['E'],4096*s['kB']*8*144*(s['PI']-2))
  bounds[1]+=bounds.pop()-159*loss(PARTS[0])/250-3*sum(map(loss,PARTS[1:]))/98
  for value,paid in zip(bounds,credits,strict=True):require(paid<value*UNIT,'strict credit')
  result.update(sums=list(map(str,sums)),certificates=list(map(str,bounds)))
 else:result.update(requires='first',requires_subtotal=[list(map(str,p))for p in PARTS[:2]])
 mid=ROWS[0][1];part=list(s['groups']([ROWS[1]]if index else[(-84,0),(0,mid)],law));require(part==(PARTS[2:]if index else PARTS[:2]),'integral subtotal');result['subtotal']=[list(map(str,p))for p in part];combined=list(map(sum,zip(*PARTS,strict=True)));cut=s['finish'](combined);y,x,c=(F(cut[key])for key in('mu_lo','mu_hi','C_up'));require((y,x,c)==(F('249732184731273/500000000000000'),F('31216554417017/62500000000000'),F('29886717343239/250000000000000')),'integration');a,b,f,g,p=[F(k,UNIT)for k in credits];result['pay']=credits;require(0<a+3*b+5*(f+g)<F(1,2)-x<=F(1,2)-y<p,'fair interpolation');cap=F(int((c-a-b-f-g)*UNIT)+1,UNIT);require(0<c-a-b-f-g<cap==F(0x6c86735aa0b0,UNIT),'cut');score=1+F(1,2)/cap+F(1497742839,30000000000);bound=json.loads((ROOT/'bound.json').read_bytes(),object_pairs_hook=unique);zero,one=[dict(numerator=str(i),denominator='1')for i in range(2)];coeff=dict(numerator=str(score.numerator),denominator=str(score.denominator));coords=dict(coefficient=coeff,exponent=one);leading=dict(kind='polynomial_log',log_exponent=zero,loglog_exponent=zero,**coords);require(bound==dict(version='circuitbreaker-expression-v2',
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