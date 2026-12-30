'Two deterministic experiments. Both phases are necessary.'
import gc,json,runpy,sys;gc.disable()
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT=Path('/snapshot/files')
if not ROOT.is_dir():ROOT=Path(__file__).resolve().parent
LOCK='528392a3a167d426b86e4f62eaf10bc025ba95a035a6834150f3b63e0079711f'
ROWS=((-84,33),(33,264))
PARTS=[[0x23c496d056aceaecabc827ce034,0x23b664cb0c48d18f5c852dd0f72,0xbd876fb1eddb9624979731,0xaddf079bdc67f149fdb47a4,0x5609ddb730db9614f1a6a00,0x2975d0b5a0795726e5b4be8,0xb347282dfde030566808dec,0x3ff4d2ad193eebe12a521d0,0x10209032eddfcfeb2556fa],[0x163cd9a67bd2737d763c287743e0,0x384063614f0de137bf61c4bce900,0x776f30b09ce81f085fd5550,0x17da882017c0ce7eaf1dd500,0x5eb18fb82bb52ebbd36e00,0xfe734736ec72e2d7a01f180,0x140c772e1cfc3a9de34eaee0,0x16f2f18c8c7f8d8f044400,0x343c8aaf647513943d3a0],[0xd8d13bda2c3aafd7898efa58d00,0x6456263351004a5b3e87d4618300,0x6b5e1524ac5f1d2df1dcb00,0x0,0xfb118308449de922524400,0x412a64ec1631e3a048db800,0x2a2fddd7eb5aab6af96fd00,0x1597c53013669bb6ff0d800,0xfbef4502bb7ec510cd00]]
UNIT=10**17
def require(test,reason):
 if not test:raise ValueError(reason)
def unique(items):obj=dict(items);require(len(items)==len(obj),'duplicate key');return obj
def replay(phase):
 files=['bound.json','cut_cert.py','gain.py','graph.md','proof.md','witness.b85','submission.json'];digests=[sha256((ROOT/name).read_bytes()).digest()for name in files];require(sha256(b''.join(digests)).hexdigest()==LOCK,'file binding');s=runpy.run_path(str(ROOT/'cut_cert.py'));law=s['state'](s['TRITS']+b'\n');card=json.loads(s['b85decode'](s['CARD']),object_pairs_hook=unique);totals,credits=card['sums'],card['pay'];require(len(credits)==6 and len(totals)==10 and all(type(x)is int and x>0 for x in totals+credits),'ticket');index=('first','second').index(phase);result=dict(phase=phase,rows=ROWS[index],witness_sha256=sha256((ROOT/'witness.b85').read_bytes()).hexdigest())
 if index==0:
  flip=runpy.run_path(str(ROOT/'gain.py'))['flip'];sums,bounds=flip(law,s);require(sums==totals,'ten sums')
  def loss(row):return F(row[3]*s['E'],4096*s['kB']*8*144*(s['PI']-2))
  N=loss(PARTS[0]);S=loss(PARTS[1])
  A,C,L,X,G,H,O,V,P,B,Z=bounds;R=63*N/100+33*S/1000;T=63*S/125
  Z=Z*786/817;B=B*786/817+Z
  bounds=[A,C+O-R+Z,C+O+L+G-R-T+B,C+V+X+G-R-T+B,C+V+X+H-R-T+B,P]
  for value,paid in zip(bounds,credits,strict=True):require(paid<value*UNIT,'strict credit')
  result.update(sums=list(map(str,sums)),certificates=list(map(str,bounds)))
 else:result.update(requires='first',requires_subtotal=[list(map(str,p))for p in PARTS[:2]])
 part=list(s['groups']([(-84,0),(0,33)]if not index else [ROWS[1]],law));require(part==(PARTS[2:]if index else PARTS[:2]),'integral subtotal');result['subtotal']=[list(map(str,p))for p in part];combined=list(map(sum,zip(*PARTS,strict=True)));cut=s['finish'](combined);y,x,c=(F(cut[key])for key in('mu_lo','mu_hi','C_up'));require((y,x,c)==(F('249649011635827/500000000000000'),F('99859949340569/200000000000000'),F('239107760715717/2000000000000000')),'integration');a,b,f,g,z,p=[F(k,UNIT)for k in credits];result['pay']=credits;require(0<b<f<g<z and 0<a+3*b+5*(f-b)+7*(g-f)+13*(z-g)<F(1,2)-x<=F(1,2)-y<p,'fair interpolation');cap=F(int((c-a-z)*UNIT)+1,UNIT);require(0<c-a-z<cap==F(11929908840888046,UNIT),'cut');score=1+F(1,2)/cap+F(1497742839,30000000000);bound=json.loads((ROOT/'bound.json').read_bytes(),object_pairs_hook=unique);zero,one=[dict(numerator=str(i),denominator='1')for i in range(2)];coeff=dict(numerator=str(score.numerator),denominator=str(score.denominator));coords=dict(coefficient=coeff,exponent=one);leading=dict(kind='polynomial_log',log_exponent=zero,loglog_exponent=zero,**coords);require(bound==dict(version='circuitbreaker-expression-v2',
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