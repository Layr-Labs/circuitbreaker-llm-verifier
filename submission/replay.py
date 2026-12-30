'Two deterministic experiments. Both phases are necessary.'
import gc,json,runpy,sys;gc.disable()
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT=Path('/snapshot/files')
if not ROOT.is_dir():ROOT=Path(__file__).resolve().parent
LOCK='f4df35cfc41174fc2c3f626ff9c7e279f84c3dfa21b190383d7c8fea04568e15'
ROWS=((-84,33),(33,264))
PARTS=[[0x23c4de6c3738079e678533f040a,0x23b6ac48d96f22291cb46e93309,0xbd888884651f64c61bb78f,0xade0af0934750fe43a431dc,0x5609cec89082ab7af3eee00,0x2975dcf58dc03ed55c3e6b8,0xb348c204631b16e590cf994,0x3ff51b321fd6c3f3ae30180,0x1020d3850718b3fb478cbd],[0x163cebbd3855b06838fc1eb6fd50,0x3840aa57ef44785cd5c4d7cc33e0,0x776f96a30010d6f89725c70,0x175966e0c641cc567afd6f00,0x5eb00be42f5c6ba47d7c00,0xedd71004606abcaf2688b80,0x1409aaf362ba5a3c5da3fb10,0x16f2a37a9a460aaf9ee400,0x343c801d86565683ba0d0],[0xd8cfd989bdf7193cb213792f500,0x645639fc836c01eb2f808b8e5500,0x6b5d5dfad2fcc990a6c7600,0x0,0xfb04eae3de3e7267f33800,0x3b5b51e50a0cadaac96a800,0x2a2038ebe2842ee272c5400,0x1596ba5c56ba59cd9b9b000,0xfbe9ef46aaef80843700]]
UNIT=10**19
def require(test,reason):
 if not test:raise ValueError(reason)
def unique(items):obj=dict(items);require(len(items)==len(obj),'duplicate key');return obj
def replay(phase):
 files=['bound.json','cut_cert.py','gain.py','graph.md','proof.md','witness.b85','submission.json'];digests=[sha256((ROOT/name).read_bytes()).digest()for name in files];require(sha256(b''.join(digests)).hexdigest()==LOCK,'file binding');s=runpy.run_path(str(ROOT/'cut_cert.py'));law=s['state'](s['TRITS']+b'\n');card=json.loads(s['b85decode'](s['CARD']),object_pairs_hook=unique);totals,credits=card['sums'],card['pay'];require(len(credits)==6 and len(totals)==10 and all(type(x)is int and x>0 for x in totals+credits),'ticket');index=('first','second').index(phase);result=dict(phase=phase,rows=ROWS[index],witness_sha256=sha256((ROOT/'witness.b85').read_bytes()).hexdigest())
 if index==0:
  flip=runpy.run_path(str(ROOT/'gain.py'))['flip'];sums,bounds=flip(law,s);require(sums==totals,'ten sums')
  def loss(row):return F(row[3]*s['E'],4096*s['kB']*8*144*(s['PI']-2))
  N=loss(PARTS[0]);S=loss(PARTS[1])
  A,C,L,X,G,H,O,V,P,B,Z=bounds;R=1257*N/2000+819*S/25000;T=1959*S/4000
  Z=Z*786/817;B=B*786/817+Z
  bounds=[A,C+O-R+Z,C+O+L+G-R-T+B,C+V+X+G-R-T+B,C+V+X+H-R-T+B,P]
  for value,paid in zip(bounds,credits,strict=True):require(paid<value*UNIT,'strict credit')
  result.update(sums=list(map(str,sums)),certificates=list(map(str,bounds)))
 else:result.update(requires='first',requires_subtotal=[list(map(str,p))for p in PARTS[:2]])
 part=list(s['groups']([(-84,0),(0,33)]if not index else [ROWS[1]],law));require(part==(PARTS[2:]if index else PARTS[:2]),'integral subtotal');result['subtotal']=[list(map(str,p))for p in part];combined=list(map(sum,zip(*PARTS,strict=True)));cut=s['finish'](combined);y,x,c=(F(cut[key])for key in('mu_lo','mu_hi','C_up'));require((y,x,c)==(F('49930259091633/100000000000000'),F('99860862868339/200000000000000'),F('239106990212841/2000000000000000')),'integration');a,b,f,g,z,p=[F(k,UNIT)for k in credits];result['pay']=credits;require(0<b<f<g<z and 0<a+3*b+5*(f-b)+7*(g-f)+13*(z-g)<F(1,2)-x<=F(1,2)-y<p,'fair interpolation');cap=F(int((c-a-z)*UNIT)+1,UNIT);require(0<c-a-z<cap==F(1192990272695253844,UNIT),'cut');score=1+F(1,2)/cap+F(1497742839,30000000000);bound=json.loads((ROOT/'bound.json').read_bytes(),object_pairs_hook=unique);zero,one=[dict(numerator=str(i),denominator='1')for i in range(2)];coeff=dict(numerator=str(score.numerator),denominator=str(score.denominator));coords=dict(coefficient=coeff,exponent=one);leading=dict(kind='polynomial_log',log_exponent=zero,loglog_exponent=zero,**coords);require(bound==dict(version='circuitbreaker-expression-v2',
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