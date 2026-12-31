'Two deterministic experiments. Both phases are necessary.'
import gc,json,runpy,sys;gc.disable()
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT=Path('/snapshot/files')
if not ROOT.is_dir():ROOT=Path(__file__).resolve().parent
LOCK='4ee277ea7643b4d5c832d6bd7eb444a30d7d594948723ea1461d225923f92039'
ROWS=((-84,33),(33,264))
PARTS=[[0x23c4de72b01622d2598c3667c83,0x23b6ac4f4a69c9e6708ea8e31bd,0xbd88819606a05713a270a0,0xade0aeffba2f5f8b8f9d67c,0x5609cd7402c4548e4169300,0x2975dcf1f7f62b7835f4378,0xb348c234a338a38d5f7b940,0x3ff51ac81d15775d4c75580,0x1020d38ab565a1d308bc3b],[0x163cebbed83427d670a123845000,0x3840aa5e4d25ebb3d16fc8f3c3d0,0x776f980da9b427fa1cff2f0,0x17595ba9f7f3ee5daf1a4c00,0x5eb025073c94746e1c1f00,0xedd5aa01b138b2a663b7c80,0x1409aa799b6dd264f3d10e20,0x16f2a3849be274848e1800,0x343c7fe9f1b7e7525a480],[0xd8cfd969e5dc1b9356e97475600,0x645639fe4353f751593afba0be00,0x6b5d5ffee6777c6e0a22500,0x0,0xfb04a2b76c7ee15b144800,0x3b5ad653e98f33c5e47f000,0x2a2032a2223b6f5ecbda300,0x1596b8880d79ebffab6c000,0xfbe9d11a72e6808bf700]]
UNIT=10**57
def require(test,reason):
 if not test:raise ValueError(reason)
def unique(items):obj=dict(items);require(len(items)==len(obj),'duplicate key');return obj
def replay(phase):
 files=['bound.json','cut_cert.py','gain.py','graph.md','proof.md','witness.b85','submission.json'];digests=[sha256((ROOT/name).read_bytes()).digest()for name in files];require(sha256(b''.join(digests)).hexdigest()==LOCK,'file binding');s=runpy.run_path(str(ROOT/'cut_cert.py'));law=s['state'](s['TRITS']+b'\n');card=json.loads(s['b85decode'](s['CARD']),object_pairs_hook=unique);totals,credits=card['sums'],card['pay'];require(len(credits)==6 and len(totals)==10 and all(type(x)is int and x>0 for x in totals+credits),'ticket');index=('first','second').index(phase);result=dict(phase=phase,rows=ROWS[index],witness_sha256=sha256((ROOT/'witness.b85').read_bytes()).hexdigest())
 if index==0:
  flip=runpy.run_path(str(ROOT/'gain.py'))['flip'];sums,bounds=flip(law,s);require(sums==totals,'ten sums')
  def loss(row):return F(row[3]*s['E'],4096*s['kB']*8*144*(s['PI']-2))
  N=loss(PARTS[0]);S=loss(PARTS[1])
  A,C,L,X,G,H,O,V,P,B,Z=bounds;R=1571091*N/2500000+163623*S/5000000;T=612081*S/1250000
  Z=Z*786/817;B=B*786/817+Z
  bounds=[A,C+O-R+Z,C+O+L+G-R-T+B,C+V+X+G-R-T+B,C+V+X+H-R-T+B,P]
  for value,paid in zip(bounds,credits,strict=True):require(paid<value*UNIT,'strict credit')
  result.update(sums=list(map(str,sums)),certificates=list(map(str,bounds)))
 else:result.update(requires='first',requires_subtotal=[list(map(str,p))for p in PARTS[:2]])
 part=list(s['groups']([(-84,0),(0,33)]if not index else[ROWS[1]],law));require(part==(PARTS[2:]if index else PARTS[:2]),'integral subtotal');result['subtotal']=[list(map(str,p))for p in part];combined=list(map(sum,zip(*PARTS,strict=True)));cut=s['finish'](combined);y,x,c=(F(cut[key])for key in('mu_lo','mu_hi','C_up'));require((y,x,c)==(F('99860518502503/200000000000000'),F('99860863187631/200000000000000'),F('239106989958593/2000000000000000')),'integration');a,b,f,g,z,p=[F(k,UNIT)for k in credits];result['pay']=credits;require(0<b<f<g<z and 0<a+3*b+5*(f-b)+7*(g-f)+13*(z-g)==F(1,2)-x-F(1,UNIT)<=F(1,2)-y<p,'fair interpolation');cap=F(int((c-a-z)*UNIT)+1,UNIT);require(0<c-a-z<cap==F(119299027166998595327704670299760185452619499309943052698,UNIT),'cut');score=1+F(1,2)/cap+F(4992476133333333333,10**20);bound=json.loads((ROOT/'bound.json').read_bytes(),object_pairs_hook=unique);zero,one=[dict(numerator=str(i),denominator='1')for i in range(2)];coeff=dict(numerator=str(score.numerator),denominator=str(score.denominator));coords=dict(coefficient=coeff,exponent=one);leading=dict(kind='polynomial_log',log_exponent=zero,loglog_exponent=zero,**coords);require(bound==dict(version='circuitbreaker-expression-v2',
 convention='uniform-np-full-b2-actual-length-all-lengths-v1',
 family='The fixed total norm-one predicate in proof.md §A.',
 theorem='The fixed family satisfies the eventual full-B2 bound.',
 projection=dict(kind='finite',**coords),guarantee=dict(kind='eventual_lower_bound',
 leading=leading,remainder=dict(kind='explicit',terms=[]))),'declaration');logs=[s['semantic'](i,cap*10**20,0,1)for i in range(2)]
 for i,data in enumerate(logs):
  require(data==dict(checks=(8825,274)[i],local_reserve='1/100000000000000000000',
 saving='1497742839/10000000000',semantic_increment='4992476133333333333/100000000000000000000',
 coefficient=str(score)),'ledger')
 return dict(**result,cut=cut,cap=str(cap),coefficient=str(score),ledgers=logs,all_passed=True)
if __name__=='__main__':
 if len(sys.argv)==1:request=json.load(sys.stdin,object_pairs_hook=unique);require(type(request)is dict and request.keys()=={'phase'},'request');phase=request['phase']
 else:require(len(sys.argv)==3 and sys.argv[1]=='--phase','usage');phase=sys.argv[2]
 print(json.dumps(replay(phase),sort_keys=True,separators=(',',':')))