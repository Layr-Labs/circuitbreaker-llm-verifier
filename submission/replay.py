'Two deterministic experiments. Both phases are necessary.'
import gc,json,runpy,sys;gc.disable()
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT=Path('/snapshot/files')
if not ROOT.is_dir():ROOT=Path(__file__).resolve().parent
LOCK='13079990773495ab6180a4c1ab57ab93ddf373c89f4b945e8d2cf31a245d3fd1'
ROWS=((-84,2),(2,264))
PARTS=[[0x23cbe8222878c09b0642c35f01a,0x23be75aa67400cb1a5eafcd4437,0x723068c7d4c1dda5cf4b02,0xceab8bf5c516b928d5ed705,0x44d9abe3160134ba72a5062,0x63e30c4e20086dba56a440,0xd93a61d386c5600bfa283cb,0x2e5f291bdf1cbf398bfaeec,0xf9aca6cd5f068d9a66666],[0xce6a4ada5508ac527099f989a6,0x13dcbe5efa1adcb928d24776638,0x242716dba694ba84dd1356,0x136c6cf16b64e75bacc4e3c0,0x151a8460e60cb60d0ad8c0,0xf82e0ae3571128ff726960,0xaf4e35e161a33652584e008,0x4606c4b95796f23c6f80,0x4a6f2f256ed108c77dbfc],[0x22fb0e9b129e19e1bdabd1c1f7f0,0x9b6227aff0773803415d8342ced0,0x5466029fdece1a1e2c4feb0,0x5acae4ebd8f2c1c9fecce00,0x1050f33b2c938e01a6e4800,0x3c143cb749e43dc6f7b2c00,0x9eedc1bd78d500bec12ae10,0x132aa0d9947df9530a0c900,0x2e0928637f60cb10e2a10]]
UNIT=10**15
def require(test,reason):
 if not test:raise ValueError(reason)
def unique(items):obj=dict(items);require(len(items)==len(obj),'duplicate key');return obj
def replay(phase):
 files=['bound.json','cut_cert.py','gain.py','graph.md','proof.md','witness.b85','submission.json'];digests=[sha256((ROOT/name).read_bytes()).digest()for name in files];require(sha256(b''.join(digests)).hexdigest()==LOCK,'file binding');s=runpy.run_path(str(ROOT/'cut_cert.py'));law=s['state'](s['TRITS']+b'\n');card=json.loads(s['b85decode'](s['CARD']),object_pairs_hook=unique);totals,credits=card['sums'],card['pay'];require(len(credits)==5 and len(totals)==5 and all(type(x)is int and x>0 for x in totals+credits),'ticket');index=('first','second').index(phase);result=dict(phase=phase,rows=ROWS[index],witness_sha256=sha256((ROOT/'witness.b85').read_bytes()).hexdigest())
 if index==0:
  flip=runpy.run_path(str(ROOT/'gain.py'))['flip'];sums,bounds=flip(law,s);require(sums==totals,'five sums')
  def loss(row):return F(row[3]*s['E'],4096*s['kB']*8*144*(s['PI']-2))
  N=loss(PARTS[0]);S=sum(map(loss,PARTS[1:]))
  bounds[1]+=bounds.pop()-2*N/3-3*S/98
  bounds[3]-=2*N/3+S
  for value,paid in zip(bounds,credits,strict=True):require(paid<value*UNIT,'strict credit')
  result.update(sums=list(map(str,sums)),certificates=list(map(str,bounds)))
 else:result.update(requires='first',requires_subtotal=[list(map(str,p))for p in PARTS[:2]])
 mid=ROWS[0][1];part=list(s['groups']([ROWS[1]]if index else[(-84,0),(0,mid)],law));require(part==(PARTS[2:]if index else PARTS[:2]),'integral subtotal');result['subtotal']=[list(map(str,p))for p in part];combined=list(map(sum,zip(*PARTS,strict=True)));cut=s['finish'](combined);y,x,c=(F(cut[key])for key in('mu_lo','mu_hi','C_up'));require((y,x,c)==(F('124855064442683/250000000000000'),F('31213802253199/62500000000000'),F('59773939114077/500000000000000')),'integration');a,b,f,g,p=[F(k,UNIT)for k in credits];result['pay']=credits;require(0<a+3*b+5*(f+g)<F(1,2)-x<=F(1,2)-y<p,'fair interpolation');cap=F(int((c-a-b-f-g)*UNIT)+1,UNIT);require(0<c-a-b-f-g<cap==F(0x6c84b3bc8ef9,UNIT),'cut');score=1+F(1,2)/cap+F(1497742839,30000000000);bound=json.loads((ROOT/'bound.json').read_bytes(),object_pairs_hook=unique);zero,one=[dict(numerator=str(i),denominator='1')for i in range(2)];coeff=dict(numerator=str(score.numerator),denominator=str(score.denominator));coords=dict(coefficient=coeff,exponent=one);leading=dict(kind='polynomial_log',log_exponent=zero,loglog_exponent=zero,**coords);require(bound==dict(version='circuitbreaker-expression-v2',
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