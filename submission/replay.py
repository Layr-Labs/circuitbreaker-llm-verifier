'Two deterministic experiments. Both phases are necessary.'
import gc,json,runpy,sys;gc.disable()
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT=Path('/snapshot/files')
if not ROOT.is_dir():ROOT=Path(__file__).resolve().parent
LOCK='90d3bdf71871208415186a4678f40685982d1dd7e942f49b495c63d9ed2561f9'
ROWS=((-84,2),(2,264))
PARTS=[[0x23cc023340aa423b58cdae9be00,0x23be8fb1054b25187a25d6115e9,0x72308e4dbd5739fca1272d,0xceac40399473c422df9b9ad,0x44d99fcb7b7e4c3648bda36,0x63e2cb4853001f88f87398,0xd93b0a84ed9f80698d1f95c,0x2e5f3547259de7ee5fb8340,0xf9ae27f25fdc275d341c1],[0xce6ae27db8b8f04fd4554fc2de,0x13dcce57cc4c13011ab5bfc2dc4,0x2427286bf383f34ac4eb86,0x1363f8c6b283c34a20d64b00,0x1519e7c4da75f8bf332740,0xee87659221dc149c2c2780,0xaf4f25a7fb4c07921d3d120,0x4606fdc015af21418d00,0x4a6f79503b8304d429daa],[0x22fb0c8960e4f9e46931b0dd4440,0x9b6247b3f79430aed988704e2bd0,0x5466087d7b3d1184c7ed490,0x5a44a5076be24c37d990b00,0x105098f7aad4edaed0f8a00,0x398080353fd1dccbb2b0a00,0x9edb377ae28722d0712c740,0x132a2c9301cea0e071de900,0x2e08f4d3b3c7ae7abb8b0]]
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
  bounds[1]+=bounds.pop()-159*N/250-3*S/98
  bounds[3]-=159*N/250+S
  for value,paid in zip(bounds,credits,strict=True):require(paid<value*UNIT,'strict credit')
  result.update(sums=list(map(str,sums)),certificates=list(map(str,bounds)))
 else:result.update(requires='first',requires_subtotal=[list(map(str,p))for p in PARTS[:2]])
 mid=ROWS[0][1];part=list(s['groups']([ROWS[1]]if index else[(-84,0),(0,mid)],law));require(part==(PARTS[2:]if index else PARTS[:2]),'integral subtotal');result['subtotal']=[list(map(str,p))for p in part];combined=list(map(sum,zip(*PARTS,strict=True)));cut=s['finish'](combined);y,x,c=(F(cut[key])for key in('mu_lo','mu_hi','C_up'));require((y,x,c)==(F('124855479875139/250000000000000'),F('24971124889093/50000000000000'),F('29886956929499/250000000000000')),'integration');a,b,f,g,p=[F(k,UNIT)for k in credits];result['pay']=credits;require(0<a+3*b+5*(f+g)<F(1,2)-x<=F(1,2)-y<p,'fair interpolation');cap=F(int((c-a-b-f-g)*UNIT)+1,UNIT);require(0<c-a-b-f-g<cap==F(0x6c84ae384f06,UNIT),'cut');score=1+F(1,2)/cap+F(1497742839,30000000000);bound=json.loads((ROOT/'bound.json').read_bytes(),object_pairs_hook=unique);zero,one=[dict(numerator=str(i),denominator='1')for i in range(2)];coeff=dict(numerator=str(score.numerator),denominator=str(score.denominator));coords=dict(coefficient=coeff,exponent=one);leading=dict(kind='polynomial_log',log_exponent=zero,loglog_exponent=zero,**coords);require(bound==dict(version='circuitbreaker-expression-v2',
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