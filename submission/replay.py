'Two deterministic experiments. Both phases are necessary.'
import gc,json,runpy,sys;gc.disable()
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT=Path('/snapshot/files')
if not ROOT.is_dir():ROOT=Path(__file__).resolve().parent
LOCK='2c360d113b94c8f79d13e9249e7c2889027b5131db795c5eb02d65a0e5c1d34e'
SELF='cfefd60ce60fabe4f9a30226df4035b576126c30a7d0ceb4b74501dd76272acb'
ROWS=((-84,12),(12,264))
PARTS=[[0x23c385516989d52fa8441bebb6b,0x23b553bf0b3a0761b474963a1de,0xbd834104a594de9b955dbf,0xadd8a5e49db5a4bc9b5f3a8,0x560a077f55368858a511f40,0x297594aebc4ce6e5fff89a0,0xb34109682812e90a5bb23ef,0x3ff3a3b9f4225e299633230,0x101f8f24476e61ef9f2b8c],[0x6b87e65ebc814eb5265f3460990,0xc6095933a2733de54934c172020,0x2166a3019a87dc3ff2d3a30,0x1a2666162eb49e49f8701a00,0x3e2582d45da8ad15607400,0x12717f36f0539c80c7c26200,0x1140c733a111559cf12143f0,0x3eb3a2f2f0a60d9c8b00,0x339dc739a694d4f0ff800],[0xf841629af2f51da9656bd6e8c00,0x2bdebec317af8c35ea545cc66b00,0x5606ff1e192608e1566f000,0x0,0x209131024da2317f486c00,0x28293113c7d83fea0252000,0x2d6d7d00547ef513de55700,0x16b56728833c9363921800,0x9eefdd98786b940fc00],[0xd8d6851ef0a065313fb89f39400,0x6455da9fc8f4d2e22c9a5b12ac00,0x6b60c9f55b69ad661aa3100,0x0,0xfb44fbab285405f813c400,0x61ab13a1eb4876166d4c000,0x2a69e7999660c8522dbe000,0x159c1b660369f663e32dc00,0xfc044a28dcd9c1957200]]
UNIT=10**61
def require(test,reason):
 if not test:raise ValueError(reason)
def unique(items):obj=dict(items);require(len(items)==len(obj),'duplicate key');return obj
def replay(phase):
 raw=(ROOT/'replay.py').read_bytes();require(sha256(raw.replace(SELF.encode(),b'')).hexdigest()==SELF,'self binding');files=['bound.json','cut_cert.py','gain.py','graph.md','proof.md','witness.b85','submission.json'];digests=[sha256((ROOT/name).read_bytes()).digest()for name in files];require(sha256(b''.join(digests)).hexdigest()==LOCK,'file binding');s=runpy.run_path(str(ROOT/'cut_cert.py'));law=s['state'](s['TRITS']+b'\n');card=json.loads(s['b85decode'](s['CARD']),object_pairs_hook=unique);totals,credits=card['sums'],card['pay'];require(len(credits)==6 and len(totals)==10 and all(type(x)is int and x>0 for x in totals+credits),'ticket');index=('first','second').index(phase);result=dict(phase=phase,rows=ROWS[index],witness_sha256=sha256((ROOT/'witness.b85').read_bytes()).hexdigest())
 if index==0:
  flip=runpy.run_path(str(ROOT/'gain.py'))['flip'];sums,bounds=flip(law,s);require(sums==totals,'ten sums')
  def loss(row):return F(row[3]*s['E'],4096*s['kB']*8*144*(s['PI']-2))
  N=loss(PARTS[0]);S=loss(list(map(sum,zip(PARTS[1],PARTS[2]))))
  A,C,L,X,G,H,O,V,P,B,Z=bounds;R=1596000*N/2500000+159000*S/5000000;T=612081*S/1250000
  Z=Z*786/817;B=B*786/817+Z
  bounds=[A,C+O-R+Z,C+O+L+G-R-T+B,C+V+X+G-R-T+B,C+V+X+H-R-T+B,P]
  for value,paid in zip(bounds,credits,strict=True):require(paid<value*UNIT,'strict credit')
  result.update(sums=list(map(str,sums)),certificates=list(map(str,bounds)))
 else:result.update(requires='first',requires_subtotal=[list(map(str,p))for p in [PARTS[0],list(map(sum,zip(PARTS[1],PARTS[2])))]])
 part=list(s['groups']([[(-84,0),(0,12)],[(12,33),(33,264)]][index],law));require(part==(PARTS[2:]if index else PARTS[:2]),'integral subtotal');result['subtotal']=[list(map(str,p))for p in part];combined=list(map(sum,zip(*PARTS,strict=True)));cut=s['finish'](combined);y,x,c=(F(cut[key])for key in('mu_lo','mu_hi','C_up'));require((y,x,c)==(F('499280577089733/1000000000000000'),F('124820575135431/250000000000000'),F('239111699795227/2000000000000000')),'integration');a,b,f,g,z,p=[F(k,UNIT)for k in credits];result['pay']=credits;require(0<b<f<g<z and 0<F(1,2)-x-(a+3*b+5*(f-b)+7*(g-f)+13*(z-g))<=F(1,UNIT) and F(1,2)-x<=F(1,2)-y<p,'fair interpolation');cap=F(int((c-a-z)*UNIT)+1,UNIT);require(0<c-a-z<cap==F(1191992871109904095713650596416710654354664301146345299797400,UNIT),'cut');score=1+F(1,2)/cap+F(4992476133333333333,10**20);bound=json.loads((ROOT/'bound.json').read_bytes(),object_pairs_hook=unique);zero,one=[dict(numerator=str(i),denominator='1')for i in range(2)];coeff=dict(numerator=str(score.numerator),denominator=str(score.denominator));coords=dict(coefficient=coeff,exponent=one);leading=dict(kind='polynomial_log',log_exponent=zero,loglog_exponent=zero,**coords);require(bound==dict(version='circuitbreaker-expression-v2',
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