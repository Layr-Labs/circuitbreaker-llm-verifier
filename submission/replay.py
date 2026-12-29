'Two deterministic experiments. Both phases are necessary.'
import gc,json,runpy,sys;gc.disable()
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
ROOT=Path('/snapshot/files')
if not ROOT.is_dir():ROOT=Path(__file__).resolve().parent
LOCK='1500a439ad3e0d77b5fe4192f860368fa3839ec9b4170ac5c766cf92db8419af'
ROWS=((-84,15),(15,264))
PARTS=[[45392711481391093703460232446635,45326093738494149511680836630916,142049795992482246166074510,7112457076041531744852897276,1346490873346611110968571946,124316198208667157873718960,4203781005962782619460327571,922667728336915806639959250,18926035156952324217339861],[180856795704025232505167796609452,351146019886911813056425529648624,313084282667713151592790618,18335106829642865613212928544,98595737120988480571557760,156350877535025448100640640,5487901043827228292766028414,1814567360205518267527296,6082199257137624483386702],[544975930356978833869986012107648,2825891256797862402520248977736128,1563955620229218379797820160,11420948733172556259223276672,306249983821294401648333056,362391919478969068565729280,1060979231776524638687874112,421432896899040758427299328,3038268188223064839765376]]
UNIT=10**15
def require(test,reason):
 if not test:raise ValueError(reason)
def unique(items):obj=dict(items);require(len(items)==len(obj),'duplicate key');return obj
def replay(phase):
 files=['bound.json','cut_cert.py','gain.py','graph.md','proof.md','witness.b85','submission.json'];digests=[sha256((ROOT/name).read_bytes()).digest()for name in files];require(sha256(b''.join(digests)).hexdigest()==LOCK,'file binding');s=runpy.run_path(str(ROOT/'cut_cert.py'));law=s['state'](s['TRITS']+b'\n');card=json.loads(s['b85decode'](s['CARD']),object_pairs_hook=unique);totals,credits=card['sums'],card['pay'];require(len(credits)==5 and len(totals)==5 and all(type(x)is int and x>0 for x in totals+credits),'ticket');index=('first','second').index(phase);result=dict(phase=phase,rows=ROWS[index],witness_sha256=sha256((ROOT/'witness.b85').read_bytes()).hexdigest())
 if index==0:
  flip=runpy.run_path(str(ROOT/'gain.py'))['flip'];sums,bounds=flip(law,s);require(sums==totals,'five sums')
  def loss(row):return F((row[3]+row[5])*s['E'],4096*s['kB']*8*144*(s['PI']-2))
  bounds[1]+=bounds.pop()-2*loss(PARTS[0])/3-3*sum(map(loss,PARTS[1:]))/98
  for value,paid in zip(bounds,credits,strict=True):require(paid<value*UNIT,'strict credit')
  result.update(sums=list(map(str,sums)),certificates=list(map(str,bounds)))
 else:result.update(requires='first',requires_subtotal=[list(map(str,p))for p in PARTS[:2]])
 mid=ROWS[0][1];part=list(s['groups']([ROWS[1]]if index else[(-84,0),(0,mid)],law));require(part==(PARTS[2:]if index else PARTS[:2]),'integral subtotal');result['subtotal']=[list(map(str,p))for p in part];combined=list(map(sum,zip(*PARTS,strict=True)));cut=s['finish'](combined);y,x,c=(F(cut[key])for key in('mu_lo','mu_hi','C_up'));require((y,x,c)==(F('124867608785687/250000000000000'),F('499471076922193/1000000000000000'),F('119547290554937/1000000000000000')),'integration');a,b,f,g,p=[F(k,UNIT)for k in credits];result['pay']=credits;require(0<a+3*b+5*(f+g)<F(1,2)-x<=F(1,2)-y<p,'fair interpolation');cap=F(int((c-a-b-f-g)*UNIT)+1,UNIT);require(0<c-a-b-f-g<cap==F(119327869602624,UNIT),'cut');score=1+F(1,2)/cap+F(1497742839,30000000000);bound=json.loads((ROOT/'bound.json').read_bytes(),object_pairs_hook=unique);zero,one=[dict(numerator=str(i),denominator='1')for i in range(2)];coeff=dict(numerator=str(score.numerator),denominator=str(score.denominator));coords=dict(coefficient=coeff,exponent=one);leading=dict(kind='polynomial_log',log_exponent=zero,loglog_exponent=zero,**coords);require(bound==dict(version='circuitbreaker-expression-v2',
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
