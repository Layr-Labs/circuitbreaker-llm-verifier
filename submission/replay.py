# Copyright 2026 Google LLC
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

# pyformat: disable
# pylint: skip-file
from fractions import Fraction as F
from math import isqrt
S=1<<50;H=4096
def up(n,d):return-(-n//d)
def pi():
 def atan(x):
  v=sum((-1)**j*x**(2*j+1)/(2*j+1)for j in range(20))
  return v,v+x**41/41
 a,b=atan(F(1,5));c,d=atan(F(1,239));return 16*a-4*d,16*b-4*c
PI=pi()
class Gaussian:
 tables={}
 __slots__=('q','dg','log','p','cum','dens','err','tail')
 def __init__(self,q,logs=26):
  if q not in(1,2)or not 12<=logs<=29:raise ValueError('CDF parameters')
  self.log=logs;self.p=1<<logs;self.q=q;self.dg=S//self.p;self.tail=1
  cached=self.tables.get(q)
  if cached is not None:
   self.cum,self.dens,self.err=cached
   return
  precision=1<<100
  scale_ratio=precision//S
  def exp_interval(x):
   lower=1-x+x*x/2-x**3/6
   upper=lower+x**4/24
   return lower.numerator*precision//lower.denominator,up(upper.numerator*precision,upper.denominator)
  def scaled_sqrt(x):
   return isqrt(precision*precision*x.numerator//x.denominator)
  exp_lo,exp_hi=exp_interval(F(1,4*H*H*q))
  base_lo,base_hi=exp_interval(F(2,H*H*q))
  lo=scaled_sqrt(1/(q*PI[1]))*exp_lo//precision
  hi=up((1+scaled_sqrt(1/(q*PI[0])))*exp_hi,precision)
  ratio_lo,ratio_hi=base_lo,base_hi
  c=[(S//2,S//2)];density=[]
  for _ in range(8*H):
   f,g=lo//scale_ratio,up(hi,scale_ratio)
   h,i=c[-1]
   c.append((h+f//H,i+up(g,H)))
   density.append((f,g))
   lo,hi=lo*ratio_lo//precision,up(hi*ratio_hi,precision)
   ratio_lo,ratio_hi=ratio_lo*base_lo//precision,up(ratio_hi*base_hi,precision)
  self.cum,self.dens=tuple(c),tuple(density)
  self.err=up(8*S,12*H*H)+up(S,H*H)
  self.tables[q]=(self.cum,self.dens,self.err)
 def __call__(self,n,d,side=0):
  if d<=0:raise ValueError('CDF positive denominator')
  flip=n<0
  if flip:n,side=-n,-side
  if n>=8*d:a,b=self.p-1,self.p
  else:
   k,l=divmod(n*H,d);a,b=self.cum[k];f,g=self.dens[k]
   if side<=0:a=max(0,(a+f*l//(d*H)-self.err)//self.dg)
   if side>=0:b=min(self.p,up(b+up(g*l,d*H)+self.err,self.dg))
  if side:
   v=b if side>0 else a
   return self.p-v if flip else v
  return(self.p-b,self.p-a)if flip else(a,b)
from struct import Struct
from operator import add,itemgetter,mul,sub as difference
from bisect import bisect_left
from itertools import chain
import sys
LQ=14;WSCALE=5632;Q=1<<LQ;DIVISOR=(WSCALE*WSCALE)<<(40+LQ)
A_WEIGHT,T_WEIGHT=F(28,57),F(41,57)
def integral_weights(*xs):
 from math import lcm
 xs=tuple(F(x)for x in xs)
 den=lcm(*(x.denominator for x in xs))
 return(den,*(int(x*den)for x in xs))
def need(t,name):
 if not t:raise ArithmeticError(name)
def ceil(n,d):return-((-n)//d)
DIV_SH=(DIVISOR&-DIVISOR).bit_length()-1;DIV_ODD=DIVISOR>>DIV_SH
def packed_arithmetic(size):
 from ctypes import CDLL,addressof,c_char_p,c_long,c_void_p,create_string_buffer,memset
 layout=Struct(f'<{size}Q')
 def pack(values):
  return int.from_bytes(layout.pack(*values),'little')
 width=16*size
 def python_product(a,b):
  return(a*b).to_bytes(width,'little')
 def python_merge(a,b,c,d,z=b'',window=None):
  return(a*b+c*d-int.from_bytes(z,'little')).to_bytes(width,'little')
 try:
  gmp=CDLL('libgmp.so.10')
  mul=getattr(gmp,'__gmpn_mul')
  mul.argtypes=(c_void_p,c_char_p,c_long,c_char_p,c_long)
  mul.restype=c_long
  add=getattr(gmp,'__gmpn_add_n')
  add.argtypes=(c_void_p,c_void_p,c_void_p,c_long)
  add.restype=c_long
  sub=getattr(gmp,'__gmpn_sub_n')
  sub.argtypes=add.argtypes
  sub.restype=c_long
 except(OSError,AttributeError):
  return pack,python_product,python_merge
 first=create_string_buffer(width)
 second=create_string_buffer(width)
 p_first=addressof(first);p_second=addressof(second)
 z8=b'\0'*8
 def compact(value):
  if type(value)is bytes:
   lv=len(value)
   if not lv:return 0,0,b''
   if value[-8:]!=z8:
    high=lv>>3;raw=value
   elif lv>=16 and value[-16:-8]!=z8:
    high=(lv>>3)-1;raw=value[:-8]
   else:
    high=(len(value.rstrip(b'\0'))+7)>>3
    if not high:return 0,0,b''
    raw=value[:high<<3]
  else:
   high=(value.bit_length()+63)>>6
   if not high:return 0,0,b''
   raw=value.to_bytes(high<<3,'little')
  if raw[:8]!=z8:return 0,high,raw
  low=(len(raw)-len(raw.lstrip(b'\0')))>>3
  return low,high-low,raw[low<<3:]
 def one(p_out,left,right,window=None):
  if window:
   l,h=window
   memset(p_out+(l<<3),0,(h-l)<<3)
  else:
   memset(p_out,0,width)
  if not left or not right:return
  lo,n,a=compact(left);hi,m,b=compact(right)
  if not n or not m:return
  if window:
   i=lo if lo>=l-hi-m+1 else l-hi-m+1
   j=lo+n if lo+n<=h-hi else h-hi
   k=hi if hi>=l-lo-n+1 else l-lo-n+1
   v=hi+m if hi+m<=h-lo else h-lo
   if i>=j or k>=v:return
   if i!=lo or j!=lo+n:a=a[(i-lo)<<3:(j-lo)<<3]
   if k!=hi or v!=hi+m:b=b[(k-hi)<<3:(v-hi)<<3]
   lo,hi,n,m=i,k,j-i,v-k
  if n<m:n,m,a,b=m,n,b,a
  mul(p_out+((lo+hi)<<3),a,n,b,m)
 def product(a,b):
  one(p_first,a,b)
  return first.raw
 def merge(a,b,c,d,z=b'',window=None):
  one(p_first,a,b,window)
  one(p_second,c,d,window)
  if window:
   l,h=window;start=l<<3;count=h-l
   x,y=p_first+start,p_second+start
   if z:z=z[start:h<<3]
  else:
   x,y=p_first,p_second;count=size<<1
  if add(x,x,y,count):
   raise ArithmeticError('packed product addition overflow')
  need(not z or not sub(x,x,z,count),'packed subtraction borrow')
  return first.raw
 def merge_q(a,b,c,d,z=b'',window=None):
  one(p_first,a,b,window)
  one(p_second,c,d,window)
  l,h=window;start=l<<3;count=h-l
  x,y=p_first+start,p_second+start
  if z:z=z[start:h<<3]
  if add(x,x,y,count):
   raise ArithmeticError('packed product addition overflow')
  need(not z or not sub(x,x,z,count),'packed subtraction borrow')
  return first_q
 first_q=memoryview(first).cast('B').cast('Q')
 lane=create_string_buffer(width>>1)
 def subtract(a,b):
  need(not sub(lane,a,b,size),'packed lane borrow')
  return lane.raw
 merge.subtract=subtract;merge.merge_q=merge_q;merge.g_add=add;merge.g_sub=sub
 merge._bufs=(first,second,lane)
 a=pack([0,1]+[2]*(size-2))
 b=pack([0,0,3]+[0]*(size-3))
 c=pack([1]+[0]*(size-1))
 if(product(a,b)!=python_product(a,b)or
 merge(a,b,c,c)!=python_merge(a,b,c,c)or
 merge(a,b,c,c,product(c,c))!=python_product(a,b)):
  raise ArithmeticError('pinned GMP limb layout')
 return pack,product,merge
def runs(indices):
 i=0;blocks=[]
 while i<len(indices):
  if i+1==len(indices):
   blocks.append(slice(indices[i],indices[i]+1,1));break
  stride=indices[i+1]-indices[i];j=i+2
  while j<len(indices)and indices[j]-indices[j-1]==stride:j+=1
  blocks.append(slice(indices[i],indices[j-1]+1,stride));i=j
 return tuple(blocks)
def coefficients(raw,blocks):
 view=memoryview(raw).cast('Q')
 return chain.from_iterable(view[s]for s in blocks)
def coefficients_q(view,blocks):
 return chain.from_iterable(view[s]for s in blocks)
_STRUCT_PACK={}
def _get_pack(n):
 p=_STRUCT_PACK.get(n)
 if p is None:p=_STRUCT_PACK[n]=Struct(f'<{n}Q').pack
 return p
def packed_row(indices,weights,sentinel,offset=0):
 stop=len(indices)
 while stop and indices[stop-1]==sentinel:stop-=1
 width=8*(len(indices)-stop);pad=bytes(8*offset);n_suf=len(weights)-stop
 high=_get_pack(n_suf)(*(v*Q for v in weights[stop:]))if n_suf else b''
 if n_suf==len(indices):
  value=int.from_bytes(pad+high,'little')
  def const(table,size=0):
   v=table[sentinel];r=value if v==Q else value*v//Q
   return r.to_bytes(size,'little')if size else r
  return const
 pack=_get_pack(stop)
 if stop==1:
  index=indices[0];weight=weights[0]
  def work(table):return pack(weight*table[index])
 else:
  take=itemgetter(*indices[:stop])
  def work(table):return pack(*map(mul,weights,take(table)))
 if not width:
  if not offset:
   def form0(table,size=0):
    raw=work(table)
    return(raw if len(raw)==size else raw.ljust(size,b'\0'))if size else int.from_bytes(raw,'little')
   return form0
  def form_p(table,size=0):
   raw=pad+work(table)
   return(raw if len(raw)==size else raw.ljust(size,b'\0'))if size else int.from_bytes(raw,'little')
  return form_p
 pack_suf=_get_pack(n_suf)
 def form(table,size=0):
  raw=pad+work(table)if offset else work(table)
  v=table[sentinel]
  if v:raw=raw+high if v==Q else raw+pack_suf(*(p*v for p in weights[stop:]))
  return(raw if len(raw)==size else raw.ljust(size,b'\0'))if size else int.from_bytes(raw,'little')
 return form
def symmetric_axis(*runs):
 return tuple(x for a,b,s in runs for x in range(a,b+1,s))
from functools import lru_cache
EXP11=(1,11,110,990,7920,55440,332640,1663200,6652800,19958400,39916800,39916800)
@lru_cache(None)
def elow(x):
 y=x/256
 need(abs(y)<=F(1,2),'Taylor lower domain')
 numerator,denominator=y.numerator,y.denominator
 polynomial=EXP11[0];power=1
 for coefficient in EXP11[1:]:
  power*=denominator;polynomial=polynomial*numerator+coefficient*power
 need(polynomial>0,'positive Taylor lower')
 u=(polynomial<<80)//(EXP11[-1]*power)
 for _ in range(8):u=(u*u)>>80
 return F(u,1<<80)
def jensenrows(d,mode,N,K,scale,substeps,normal=1<<40):
 a,t=A_WEIGHT,T_WEIGHT;h=F(1,d)
 def atan(z,n):return sum((-1)**i*z**(2*i+1)/(2*i+1)for i in range(n))
 piU=16*atan(F(1,5),15)-4*atan(F(1,239),14);fpi=F(564189583547756,10**15)
 if not(fpi*fpi*piU<1 and piU<F(22,7)):raise ArithmeticError('pi')
 v=h/(a if mode=='A' else 2*a*a*t);f=[];g=[]
 for i in range(-N,N+1):
  x=(i-F(1,2))*h
  ef=x*x/(2*a*a if mode=='A' else 2*a*a*t*t);eg=ef if mode=='A' else x*x/(4*a**4)
  f.append(int(scale*elow(-ef)));g.append(int(scale*elow(-eg)))
 norm=[int(normal*v*fpi*elow((i*substeps*h)**2/(a*a if mode=='A' else 2*a*a)-v*v/12))for i in K]
 return f,g,norm
def weights(d,mode,N,K,substeps):return jensenrows(d,mode,N,K,WSCALE,substeps)
class Transfer:
 def __init__(self,d,yd,main_design,aux_design,contrast_design,Nm,Na,T,substeps=2):
  self.core=45;self.middle=80
  self.d=d;self.yd=yd;self.T=T;self.Nm=Nm;self.Na=Na
  self.main=M=symmetric_axis(*main_design)
  self.aux=A=symmetric_axis(*aux_design)
  self.y_axis=Y=symmetric_axis(*contrast_design)
  need(substeps%2==0,'even substeps');cd=d*substeps
  self.msize=len(M)*len(Y);self.asize=len(A)*len(Y)
  def sample(axis,v):
   i=bisect_left(axis,v)
   return i,axis[min(i,len(axis)-1)]
  pin_cdf=Gaussian(1,26)
  cum_a=[c[0]for c in pin_cdf.cum];cum_b=[c[1]for c in pin_cdf.cum]
  dens_f=[c[0]for c in pin_cdf.dens];dens_g=[c[1]for c in pin_cdf.dens]
  p_err=pin_cdf.err;p_dg=pin_cdf.dg;p_gp=pin_cdf.p
  a,t=A_WEIGHT,T_WEIGHT;ell,delta=2*a*a*t,t-a
  pinned_threshold=F(T,40000);gamma=delta/t;beta=(a*a-t*t-a*t)/(-a*t)
  aden,u0,u1=integral_weights(F(yd,cd),gamma*F(yd,d))
  sden,s0,s1,s2=integral_weights(F(yd,cd)/t,gamma*F(yd,d),t)
  oden,o0,o1,o2=integral_weights(F(yd,cd)*beta/(2*a),F(yd,d),a)
  y_lo,y_hi=Y[0],Y[-1]
  y_lookup=tuple(bisect_left(Y,j)for j in range(y_lo,y_hi+1))
  ids=tuple(range(max(self.msize,self.asize)+1))
  self.monotone_main=[];self.aux_reads=[]
  def setup(isaux,N,nodes):
   f,g,norm=weights(cd,'A' if isaux else 'M',N,nodes,substeps)
   tc=2*N+1
   pack,prod,merge=packed_arithmetic(tc)
   total=prod(pack(f),pack(g))
   scale=substeps*(2 if isaux else 1)
   digits=[2*N+1+scale*v for v in nodes]
   need(0<=digits[0]<=digits[-1]<2*tc-1,'output digit ranges')
   parts=runs(digits)
   limb_bound=max(memoryview(total).cast('Q'))
   need(sys.byteorder=="little" and(2*N+1)*WSCALE*WSCALE<2**64 and Q*Q*limb_bound<2**64,"no carry")
   if not isaux:self.main_limb_bound=limb_bound
   B=list(coefficients(total,parts))
   need(all(0<=s*r<=WSCALE*WSCALE*(1<<40)for s,r in zip(B,norm)),'Gaussian lower mass')
   plan=[]
   pack_even,half_product,half_merge=packed_arithmetic((tc+1)//2)
   odd_layout=Struct(f'<{tc//2}Q')
   def pack_odd(values):return int.from_bytes(odd_layout.pack(*values),'little')
   half_width=16*((tc+1)//2);reduced_parts=runs([j//2 for j in digits])
   even_full=pack_even(c*Q for c in f[::2]);odd_full=pack_odd(c*Q for c in f[1::2])
   if isaux:
    quarter_size=(tc+3)//4
    _,_,quarter_merge=packed_arithmetic(quarter_size)
    quarter_width=16*quarter_size
    quarter_weights=[tuple(f[r::4])for r in range(4)]
    quarter_full=[int.from_bytes(Struct(f'<{len(ws)}Q').pack(*(w*Q for w in ws)),'little')for ws in quarter_weights]
    self.byte_full=[x.to_bytes(8*quarter_size,'little')for x in quarter_full]if hasattr(quarter_merge,'subtract')else None
    quarter_parts=runs([digit//4 for digit in digits]);residue=(2*N+1)%4
   k_axis=range(-N,N+1)
   if isaux:
    locations=[]
    for k in k_axis:
     ip,i=sample(M,ceil(d*k,cd))
     locations.append((ip,ceil(u0*k-u1*i,aden)))
   else:
    ray_locations=[];aux_locations=[]
    for k in k_axis:
     ip,i=sample(M,ceil(t.denominator*d*k,t.numerator*cd))
     ray_locations.append((ip,s0*k-s1*i))
     zp,z=sample(A,ceil(a.denominator*d*k,2*a.numerator*cd))
     aux_locations.append((zp,o0*k-o1*z))
   def shifted(locations,axis,scale,den):
    n=len(axis);end=n*len(Y);x,ratios=zip(*locations)
    grid=[ids[i:i+n]+(end,)for i in range(0,end,n)]+[(end,)*(n+1)]
    a0=(scale*Y[0]+min(ratios))//den;b0=(scale*Y[-1]+max(ratios))//den+2
    base=[grid[y_lookup[j-y_lo]if y_lo<=j<=y_hi else len(Y)*int(j>y_hi)]for j in range(a0,b0)]
    if den==1 and scale==1:
     xr=list(zip(x,ratios))
     for j in Y:
      whole=j-a0
      yield [base[whole+w][k]for k,w in xr]
     return
    shifts={}
    for j in Y:
     whole,frac=divmod(scale*j,den);whole-=a0
     v=shifts.get(frac)
     if v is None:shifts[frac]=v=list(zip(x,[ceil(w+frac,den)for w in ratios]))
     yield [base[whole+w][k]for k,w in v]
   main_rows=zip(shifted(ray_locations,M,s2,sden),shifted(aux_locations,A,o2,oden))if not isaux else None
   aux_rows=shifted(locations,M,1,1)if isaux else None
   f_par=(tuple(f[0::2]),tuple(f[1::2]));g_cache={};m_cache={}
   ws2=(WSCALE*WSCALE)<<14;lenA=len(A);asize=self.asize
   for j in Y:
    if isaux:
     od=next(aux_rows)
     plan.append([packed_row(od[r::4],quarter_weights[r],self.msize)for r in range(4)])
    else:
     od,pd=next(main_rows)
     fe,fo=(packed_row(od[r::2],f_par[r],self.msize)for r in range(2))
     shift=(pinned_threshold-F(j,yd))/delta;vcrit=shift*ell;scaled=vcrit*cd
     active_at=max(0,min(tc,scaled.numerator//scaled.denominator+1+N))
     def mk_pack(parity):
      start=active_at+((active_at&1)^parity)
      gw=g_cache.get(start)
      if gw is None:gw=g_cache[start]=tuple(g[start::2])
      return packed_row(pd[start::2],gw,asize,start>>1)
     ge,go=mk_pack(0),mk_pack(1)
     vbin=ceil(scaled.numerator,scaled.denominator)
     corrections=[];mono=True
     if-N<=vbin<=N and F(vbin-1,cd)<vcrit<F(vbin,cd):
      end=F(vbin-1,cd)/ell;low_den=t.numerator*d*shift.denominator;high_den=t.numerator*d*end.denominator
      low_shift=t.numerator*d*shift.numerator;high_shift=t.numerator*d*end.numerator
      td_sd=t.denominator*shift.denominator;td_ed=t.denominator*end.denominator
      low_dH=low_den*H;high_dH=high_den*H;low_8d=low_den<<3;high_8d=high_den<<3
      g_vb=g[vbin+N];pd_vb=pd[vbin+N]
      for at,parent in enumerate(nodes):
       sb=substeps*parent+1-vbin
       if sb<-N or sb>N:continue
       upper=td_ed*parent-high_shift
       if upper<=-high_8d:continue
       lower=td_sd*parent-low_shift
       if lower>=low_8d:break
       if upper<0:
        k,l=divmod((-upper)*H,high_den)
        v=-(-(cum_b[k]+-(-(dens_g[k]*l)//high_dH)+p_err)//p_dg)
        u_v=0 if v>=p_gp else p_gp-v
       elif upper>=high_8d:u_v=p_gp-1
       else:
        k,l=divmod(upper*H,high_den)
        v=(cum_a[k]+dens_f[k]*l//high_dH-p_err)//p_dg
        u_v=0 if v<=0 else v
       if lower<0:
        k,l=divmod((-lower)*H,low_den)
        v=(cum_a[k]+dens_f[k]*l//low_dH-p_err)//p_dg
        l_v=p_gp if v<=0 else p_gp-v
       else:
        k,l=divmod(lower*H,low_den)
        v=-(-(cum_b[k]+-(-(dens_g[k]*l)//low_dH)+p_err)//p_dg)
        l_v=p_gp if v>=p_gp else v
       mass=u_v-l_v
       if mass>0:
        weight=mass*ws2
        corrections.append((at,od[sb+N],pd_vb,weight))
        mono&=weight<=f[sb+N]*g_vb*norm[at]
     self.monotone_main.append(mono)
     ar={i//lenA for i in pd[active_at:]if i<asize}
     if corrections:
      gi=corrections[0][2]
      if gi<asize:ar.add(gi//lenA)
     self.aux_reads.append(tuple(sorted(ar)))
     mc=m_cache.get(active_at)
     if mc is None:
      g_active=g[active_at:]
      w=[0]*active_at+g_active;anti=[v*Q for v in g[:active_at]]+[0]*len(g_active)
      mc=m_cache[active_at]=(pack_even(v*Q for v in w[::2]),pack_odd(v*Q for v in w[1::2]),pack_even(anti[::2]),pack_odd(anti[1::2]))
     on_e,on_o,off_e,off_o=mc
     plan.append((fe,fo,ge,go,on_e,on_o,off_e,off_o,corrections))
   total_weighted=[base*Q*Q*factor for base,factor in zip(B,norm)]
   if isaux:
    return(plan,quarter_merge,quarter_width,quarter_full,norm,[2*r for r in norm],total_weighted,quarter_parts,len(nodes),residue)
   g_even=pack_even(c*Q for c in g[::2]);g_odd=pack_odd(c*Q for c in g[1::2])
   return(plan,pack_even,pack_odd,half_merge,half_width,even_full,odd_full,norm,total_weighted,reduced_parts,len(nodes),f[::2],f[1::2],g_even,g_odd)
  self.A=setup(True,Na,A)
  self.M=setup(False,Nm,M)
 def apply_aux(self,m,p,plus=False,only=None):
  rows,merge,width,full,norm,twonorm,total_weighted,parts,cnt,residue=self.A
  outm=[];outp=[];both=[]
  fneg,fpos=(m+[0],p+[Q])if only is None else(m,p)
  size=width>>1 if self.byte_full else 0
  diff=merge.subtract if size else difference
  full=self.byte_full if size else full
  window=(parts[0].start,parts[-1].stop);z8=bytes(8)
  mq=merge.merge_q if size else None
  sh=DIV_SH;od=DIV_ODD
  def square_half(a,z=b''):
   if residue==1:return merge(a[0],a[1],z8+a[2]if size else a[2]<<64,a[3],z,window)
   return merge(a[0],a[3],a[1],a[2],z,window)
  def square_q(a,z=b''):
   return mq(a[0],a[1],z8+a[2],a[3],z,window)if residue==1 else mq(a[0],a[3],a[1],a[2],z,window)
  for idx in range(len(rows))if only is None else(only,):
   gets=rows[idx]
   fm=[get(fneg,size)for get in gets];fp=[get(fpos,size)for get in gets]
   neg=[diff(v,q)for v,q in zip(full,fp)];pos=[diff(v,q)for v,q in zip(full,fm)];fzero=[diff(v,q)for v,q in zip(neg,fm)]
   neutral=square_half(fzero)
   if mq:
    ma=coefficients_q(square_q(neg,neutral),parts)
    outm.extend([(v>>sh)//od for v in map(mul,ma,twonorm)])
    po=coefficients_q(square_q(pos,neutral),parts)
    outp.extend([Q-((v>>sh)//od)for v in map(difference,total_weighted,map(mul,po,twonorm))])
    if plus:
     dp=coefficients_q(square_q(fp),parts)
     both.extend([Q-((v>>sh)//od)for v in map(difference,total_weighted,map(mul,dp,twonorm))])
   else:
    ac=square_half(neg,neutral);bc=square_half(pos,neutral)
    if plus:both.extend([Q-((total-y*r)//DIVISOR)for y,r,total in zip(coefficients(square_half(fp),parts),twonorm,total_weighted)])
    outm.extend([(x*r)//DIVISOR for x,r in zip(coefficients(ac,parts),twonorm)])
    outp.extend([Q-((total-y*r)//DIVISOR)for y,r,total in zip(coefficients(bc,parts),twonorm,total_weighted)])
  need(min(outm,default=0)>=0 and max(map(add,outm,outp),default=0)<=Q,'auxiliary tail simplex')
  return(outm,outp,both)if plus else(outm,outp)
 def reuse(self,idx,round_number):
  y=abs(self.y_axis[idx])
  interval=1 if 100*y<=self.yd*self.core else 2 if 100*y<=self.yd*self.middle else 4
  return(round_number+y)%interval!=0
 def apply_main(self,m,p,n,u,only=None,raw=False,cache=None,packed=False):
  rows,pack_even,pack_odd,merge,width,full_e,full_o,norm,total_weighted,parts,cnt,fw_e,fw_o,g_even,g_odd=self.M
  outm=[];outp=[]
  fneg,fpos=(m+[0],p+[Q])if only is None else(m,p)
  gn,gp=(n+[0],u+[Q])if only is None else(n,u)
  sh=DIV_SH;od=DIV_ODD
  window=None if packed else(parts[0].start,parts[-1].stop)
  mq=merge.merge_q if(not packed and hasattr(merge,'merge_q'))else None
  def odd_product(ae,ao,be,bo,z=b''):return merge(ae,bo,ao,be,z,window)
  for idx in range(len(rows))if only is None else(only,):
   fe,fo,ge,go,on_e,on_o,off_e,off_o,corrections=rows[idx]
   if not(on_e or on_o or corrections):
    fp_e=fe(fpos);fp_o=fo(fpos)
    terms=coefficients_q(mq(full_e-fp_e,off_o,full_o-fp_o,off_e,b'',window),parts)if mq else coefficients(odd_product(full_e-fp_e,full_o-fp_o,off_e,off_o),parts)
    if raw:
     outm.extend(map(mul,terms,norm));outp.extend(total_weighted)
    else:
     outm.extend([(v>>sh)//od for v in map(mul,terms,norm)])
     outp.extend([Q-((x>>sh)//od)for x in total_weighted])
    continue
   if cache is not None:
    left=(idx,id(fneg),id(fpos));right=(idx,id(gn),id(gp))
    fs,gs=cache;fv=fs.get(left);gv=gs.get(right)
   else:fv=gv=None
   if fv is None:
    fv=(fe(fneg),fo(fneg),fe(fpos),fo(fpos))
    if cache is not None:fs[left]=fv
   if gv is None:
    gv=(ge(gn),go(gn),ge(gp),go(gp))
    if cache is not None:gs[right]=gv
   fm_e,fm_o,fp_e,fp_o=fv;gm_e,gm_o,gp_e,gp_o=gv
   zero=odd_product(full_e-fm_e-fp_e,full_o-fm_o-fp_o,on_e-gm_e-gp_e,on_o-gm_o-gp_o)
   if mq:
    ma=coefficients_q(mq(full_e-fp_e,g_odd-gp_o,full_o-fp_o,g_even-gp_e,zero,window),parts)
    if not corrections and not raw:
     outm.extend([(v>>sh)//od for v in map(mul,ma,norm)])
     po=coefficients_q(mq(full_e-fm_e,on_o-gm_o,full_o-fm_o,on_e-gm_e,zero,window),parts)
     outp.extend([Q-((v>>sh)//od)for v in map(difference,total_weighted,map(mul,po,norm))])
     continue
    lower=list(map(mul,ma,norm))
    po=coefficients_q(mq(full_e-fm_e,on_o-gm_o,full_o-fm_o,on_e-gm_e,zero,window),parts)
    nonpos=list(map(difference,total_weighted,map(mul,po,norm)))
   else:
    ac=odd_product(full_e-fp_e,full_o-fp_o,g_even-gp_e,g_odd-gp_o,zero)
    bc=odd_product(full_e-fm_e,full_o-fm_o,on_e-gm_e,on_o-gm_o,zero)
    lower=list(map(mul,coefficients(ac,parts),norm))
    nonpos=list(map(difference,total_weighted,map(mul,coefficients(bc,parts),norm)))
   if corrections:
    gi=corrections[0][2];gm,gp0=gn[gi],gp[gi];gzero=Q-gm-gp0;qc=Q-gm
    for at,fi,_,mass in corrections:
     fm,fp=fneg[fi],fpos[fi]
     lower[at]+=((Q-fp)*qc-fm*gzero)*mass
     nonpos[at]+=(fp*gzero+(Q-fm)*gp0)*mass
   if packed:return lower+nonpos,int.from_bytes(ac,'little'),int.from_bytes(bc,'little')
   if raw:outm.extend(lower);outp.extend(nonpos)
   else:
    outm.extend([(x>>sh)//od for x in lower])
    outp.extend([Q-((x>>sh)//od)for x in nonpos])
  if raw:return outm+outp
  need(min(outm,default=0)>=0 and max(map(add,outm,outp),default=0)<=Q,'main tail simplex')
  return outm,outp
 def advance(self,m,p,layers):
  m=m+[0];p=p+[Q]
  msize=len(self.main);asize=len(self.aux)
  order=[i for step in range(layers)for i in range(len(self.y_axis))if not self.reuse(i,step)]
  live=set();work=[]
  for i in reversed(order):
   live.update(self.aux_reads[i]);work.append(i in live);live.discard(i)
  n=[0]*(self.asize+1);u=[Q]*(self.asize+1)
  for i in live:
   a=i*asize;b=a+asize;n[a:b],u[a:b]=self.apply_aux(m,p,only=i)
  ready=set()
  for i,needed in zip(order,reversed(work)):
   if needed:
    a=i*asize;b=a+asize;n[a:b],u[a:b]=self.apply_aux(m,p,only=i)
   a=i*msize;b=a+msize;mm,pp=self.apply_main(m,p,n,u,only=i)
   if i not in ready:
    nm=[x if x>y else y for x,y in zip(mm,m[a:b])]
    np=[x if x<y else y for x,y in zip(pp,p[a:b])]
    if self.monotone_main[i]and nm==mm and np==pp:ready.add(i)
    mm,pp=nm,np
   m[a:b]=mm;p[a:b]=pp
  return m[:-1],p[:-1]
def root(s,m,p,hh=800,hu=800):
 from fractions import Fraction as F
 m=m+[0];positive=p+[Q]
 C=Gaussian(2,26)
 S0=1<<26
 grid=40000
 extent=4*grid
 def mass(left,right):
  return max(0,C(right,grid)[0]-C(left,grid)[1])
 def points(step):
  return list(range(0,2*grid,step))+list(range(2*grid,extent,2*step))+[extent]
 ux=points(hu)
 rx=points(hh)
 xs=sorted(set(rx+[-x for x in rx]+[s.T]))
 wr=[mass(a,b)for a,b in zip(xs,xs[1:])]
 wu=[2*mass(a,b)for a,b in zip(ux,ux[1:])]
 mr=S0-sum(wr)
 mu=S0-sum(wu)
 need(min(wr+wu+[mr,mu])>=0,'root mass')
 wedge,ar,pr,pu=integral_weights(A_WEIGHT/2,A_WEIGHT+T_WEIGHT/2,T_WEIGHT/2)
 den=wedge*grid
 columns=len(s.aux)
 x_min=s.aux[0]
 y_max=s.y_axis[-1]
 full=(Q,Q,Q)
 @lru_cache(None)
 def load_row(row):
  n,u,b=s.apply_aux(m,positive,plus=True,only=row)
  return [(min(pair,pos,Q-neg),min(pos,Q-neg),Q-neg)for neg,pos,pair in zip(n,u,b)]
 d_factor=ar*s.d
 x_selection={}
 for r in xs[1:]:
  for v in ux[1:]:
   d=r+v
   if d not in x_selection:
    x_selection[d]=bisect_left(s.aux,-(-d*d_factor//den))
  for v in ux[:-1]:
   d=r-v
   if d not in x_selection:
    x_selection[d]=bisect_left(s.aux,-(-d*d_factor//den))
 def line(rv,pv):
  ix=x_selection[rv]
  if ix==columns:
   return full
  y=-(-(pv*s.d-s.aux[ix]*den)*s.yd//(den*s.d))
  if y>y_max:
   return full
  row=bisect_left(s.y_axis,y)
  row=min(len(s.y_axis)-1,((row+5)//6)*6)
  return load_row(row)[ix]
 full_pay=2*Q*Q
 tot=mr*S0*full_pay
 intervals=[(a,b,w)for a,b,w in zip(ux,ux[1:],wu)if w]
 for r,rw in zip(xs[1:],wr):
  if not rw:
   continue
  p=pr*r
  q=mu*full_pay
  if r>s.T:
   for low,high,w in intervals:
    A,B,C0=line(r+high,p+pu*high)
    D,E,F0=line(r-low,p-pu*low)
    pay=2*(C0*E+B*F0-B*E)+A*(Q-F0)+(Q-C0)*D
    q+=w*pay
  else:
   for low,high,w in intervals:
    A,_,_=line(r+high,p+pu*high)
    D,_,_=line(r-low,p-pu*low)
    q+=w*Q*(A+D)
  tot+=rw*q
 return ceil(tot,2*Q*S0*S0)
from itertools import combinations_with_replacement,product
def truth_controls():
 v=list(combinations_with_replacement((-1,0,1),2));g=[0,0,1,1,2,3];sg=lambda x:(x>0)-(x<0)
 for b,i,j in product((0,1),range(6),range(6)):
  z=v[i]+v[j];M=bool(b and sg(z[0]+z[1])+sg(z[2]+z[3])>0)
  e=[z[k]+sg(z[k^1]+(sg(z[k^2]+z[k^3])if b else-1))>0 for k in range(4)]
  u,vv=g[i],g[j];pay=(int(u==3)+int(vv==3))if not b else 2*int(u>=1 and vv>=1 and max(u,vv)>=2)+int(min(u,vv)==0 and max(u,vv)==3)
  if pay!=int(M+e[0]+e[1]>=2)+int(M+e[2]+e[3]>=2):raise ValueError('wrong root quotient')
def literal_minimum_controls():
 from itertools import product
 tr=(-1,0,1);bb=(0,1);sg=lambda x:(x>0)-(x<0)
 split=lambda a,b,c:int(not a==b==c)
 for x,y in product(tr,repeat=2):
  c=[min(split(k,i,j)-x*i-y*j for i,j in product(bb,repeat=2))for k in bb]
  if c[0]-c[1]!=sg(x+y):raise ValueError('literal NAE recurrence')
 for b in bb:
  cand=[x for x in product(bb,repeat=5)if b or not x[4]]
  for z in product(tr,repeat=4):
   vals=[split(x[0],x[1],x[4])+split(x[2],x[3],x[4])-sum(v*w for v,w in zip(z,x))for x in cand]
   lit=tuple(min(x[j]for x,c in zip(cand,vals)if c==min(vals))for j in range(5))
   e=[int(z[i]+sg(z[i^1]+(sg(z[i^2]+z[i^3])if b else-1))>0)for i in range(4)]
   m=int(bool(b and sg(z[0]+z[1])+sg(z[2]+z[3])>0))
   if lit!=(*e,m):raise ValueError('literal root minimizer')
def line_step(conv,v,negative):
 rows,_,_,merge,_,le,lo,norm,tot,parts,cnt,*_=conv.M
 if v is not None:v=v+[Q if negative else 0]
 out=[];window=(parts[0].start,parts[-1].stop)
 zero=[0]*cnt;miss=[Q-(x//DIVISOR)for x in tot]
 sh=DIV_SH;od=DIV_ODD
 mq=merge.merge_q if hasattr(merge,'merge_q')else None
 for fe,fo,_,_,oe,oo,ne,no,c in rows:
  e,o=(ne,no)if negative else(oe,oo)
  if not(e or o or c):
   out.extend(zero if negative else miss);continue
  a,b=(le,lo)if v is None else(le-fe(v),lo-fo(v))
  xs=coefficients_q(mq(a,o,b,e,b'',window),parts)if mq else coefficients(merge(a,o,b,e,window=window),parts)
  if c:
   xs=list(map(mul,xs,norm))
   for at,fi,_,mass in c:xs[at]+=((mass if negative else -mass)<<LQ)*(Q if v is None else Q-v[fi])
  else:xs=map(mul,xs,norm)
  out.extend([(x>>sh)//od for x in xs]if negative else[Q-(((z-x)>>sh)//od)for x,z in zip(xs,tot)])
 return out
def collar_start(conv,k):
 m=[0]*conv.msize;p=[Q]*conv.msize
 for t in range(k):
  if t%2:m=list(map(max,m,line_step(conv,p,True)))
  else:p=list(map(min,p,line_step(conv,m if t else None,False)))
  need(min(m)>=0 and min(p)>=0 and max(map(add,m,p))<=Q,'line tail simplex')
 return m,p
from array import array
from hashlib import sha256
CAP_NUMERATOR=12200121206227853482
SCORE='3137547901035118687588809151/610006060311392674100000000'
DIGESTS=('a3b738d384f5d53fb72f2184a8f5953986fdae6af501b5203e3fa8d9b73aec9e', 'c4d21635660b454e9da2908947c2eb6a1a7dd9b2318d8348f037452de0971cb1', '754def047d8490774c18672c8cffb74f93783ad984eb924a47fa60c57c55ad9f')

COLLAR_DEPTH=3
PREFIX_DEPTH=5
PREFIX_KNOTS=1
PATH_DEN=DIVISOR
PATH_SPLITS=12
PATH_LAYERS=3*PATH_DEN*Q*8**PATH_SPLITS
GRID_STEP=1250
ROOT_UPPER=8090
def positive(a,b,c,d,left):
 if a>0 and b>0 and c>0 and d>0:return True
 h=a+3*(b+c)+d
 if a<=0 or h<=0 or d<=0 or not left:return False
 return positive(a<<3,(a+b)<<2,(a+(b<<1)+c)<<1,h,left-1)and positive(h,(b+(c<<1)+d)<<1,(c+d)<<2,d<<3,left-1)
def auxiliary_path_tables(conv,laws):
 rows,merge,width,full,norm,twonorm,total_weighted,parts,cnt,residue=conv.A
 squares=[(array('H'),array('H'))for _ in laws]
 crosses=[(array('H'),array('H'))for _ in laws[1:]]
 inputs=[]
 for m,p in laws:
  ma=array('H',m);ma.append(0);pa=array('H',p);pa.append(Q);inputs.append((ma,pa))
 used=set().union(*conv.aux_reads)
 empty=([0]*cnt,[Q]*cnt);sh=DIV_SH;od=DIV_ODD
 if conv.byte_full and hasattr(merge,'g_add'):
  from ctypes import create_string_buffer
  size=width>>1;q_limbs=size>>3;diff=merge.subtract;bfull=conv.byte_full
  g_add=merge.g_add;g_sub=merge.g_sub
  h_stop=parts[-1].stop;h_bytes=h_stop<<3;win_low=(0,h_stop);z8=bytes(8)
  sum_buf=create_string_buffer(size);out_buf=create_string_buffer(h_bytes)
  out_q=memoryview(out_buf).cast('B').cast('Q')
  def lane_add(a,b):
   g_add(sum_buf,a,b,q_limbs);return sum_buf.raw
  def square_h(a):
   return(merge(a[0],a[1],z8+a[2],a[3],b'',win_low)if residue==1 else merge(a[0],a[3],a[1],a[2],b'',win_low))[:h_bytes]
  def append_sub(out,A,B,c,factors):
   need(not g_sub(out_buf,A,c,h_stop),'aux sub borrow')
   m=[(v>>sh)//od for v in map(mul,coefficients_q(out_q,parts),factors)]
   need(not g_sub(out_buf,B,c,h_stop),'aux sub borrow')
   p=[Q-((v>>sh)//od)for v in map(difference,total_weighted,map(mul,coefficients_q(out_q,parts),factors))]
   need(min(m)>=0 and min(p)>=0 and max(map(add,m,p))<=Q,'auxiliary tail simplex')
   out[0].extend(m);out[1].extend(p)
  for row,gets in enumerate(rows):
   if row not in used:
    for m,p in squares+crosses:m.extend(empty[0]);p.extend(empty[1])
    continue
   prev=None
   for i,(m,p)in enumerate(inputs):
    fm=[get(m,size)for get in gets];fp=[get(p,size)for get in gets]
    neg=[diff(v,q)for v,q in zip(bfull,fp)];pos=[diff(v,q)for v,q in zip(bfull,fm)];zero=[diff(v,q)for v,q in zip(neg,fm)]
    lanes=(neg,pos,zero);products=(square_h(neg),square_h(pos),square_h(zero))
    append_sub(squares[i],products[0],products[1],products[2],twonorm)
    if prev is not None:
     earlier,earlier_products=prev;cross=[]
     for a,b,aa,bb in zip(earlier,lanes,earlier_products,products):
      sab=square_h([lane_add(x,y)for x,y in zip(a,b)])
      need(not g_sub(out_buf,sab,aa,h_stop),'cross borrow 1')
      need(not g_sub(out_buf,out_buf,bb,h_stop),'cross borrow 2')
      cross.append(out_buf.raw)
     append_sub(crosses[i-1],cross[0],cross[1],cross[2],norm)
    prev=lanes,products
  for m,p in squares+crosses:m.append(0);p.append(Q)
  return squares,crosses
 def square(a):
  return int.from_bytes(merge(a[0],a[1],a[2]<<64,a[3])if residue==1 else merge(a[0],a[3],a[1],a[2]),'little')
 def append(out,A,B,c,factors):
  m=[(x*r)//DIVISOR for x,r in zip(coefficients((A-c).to_bytes(width,'little'),parts),factors)]
  p=[Q-((total-y*r)//DIVISOR)for y,r,total in zip(coefficients((B-c).to_bytes(width,'little'),parts),factors,total_weighted)]
  need(all(0<=x<=Q-y and y<=Q for x,y in zip(m,p)),'auxiliary tail simplex')
  out[0].extend(m);out[1].extend(p)
 for row,gets in enumerate(rows):
  if row not in used:
   for m,p in squares+crosses:m.extend(empty[0]);p.extend(empty[1])
   continue
  prev=None
  for i,(m,p)in enumerate(inputs):
   fm=[get(m)for get in gets];fp=[get(p)for get in gets]
   neg=[v-q for v,q in zip(full,fp)];pos=[v-q for v,q in zip(full,fm)];zero=[v-q for v,q in zip(neg,fm)]
   lanes=(neg,pos,zero);products=tuple(map(square,lanes))
   append(squares[i],*products,twonorm)
   if prev is not None:
    earlier,earlier_products=prev
    cross=tuple(square(tuple(map(add,a,b)))-aa-bb for a,b,aa,bb in zip(earlier,lanes,earlier_products,products))
    append(crosses[i-1],*cross,norm)
   prev=lanes,products
 for m,p in squares+crosses:m.append(0);p.append(Q)
 return squares,crosses
def path_probes(conv,row,left,right,la,mid,ra,cache,product,jlo,jpo,parts_prev,neg_norm,h_bytes,mask_h):
 rows,_,_,merge,width,full_e,full_o,norm,_,parts,_,_,_,g_even,g_odd=conv.M
 _,_,ge,go,on_e,on_o,_,_,corrections=rows[row]
 fs,gs=cache
 f0=fs[row,id(left[0]),id(left[1])];f1=fs[row,id(right[0]),id(right[1])]
 g0=gs[row,id(la[0]),id(la[1])];g1=gs[row,id(ra[0]),id(ra[1])]
 gb=(ge(mid[0]),go(mid[0]),ge(mid[1]),go(mid[1]))
 df=(f1[0]-f0[0],f1[1]-f0[1],f1[2]-f0[2],f1[3]-f0[3])
 h=(g0[0]-2*gb[0]+g1[0],g0[1]-2*gb[1]+g1[1],g0[2]-2*gb[2]+g1[2],g0[3]-2*gb[3]+g1[3])
 f=(f1[0]+df[0],f1[1]+df[1],f1[2]+df[2],f1[3]+df[3])
 g=(g0[0]+4*(g1[0]-gb[0]),g0[1]+4*(g1[1]-gb[1]),g0[2]+4*(g1[2]-gb[2]),g0[3]+4*(g1[3]-gb[3]))
 def odd(ae,ao,be,bo):
  neg0=(ae<0)!=(bo<0);neg1=(ao<0)!=(be<0)
  if neg0==neg1:
   v=int.from_bytes(merge(abs(ae),abs(bo),abs(ao),abs(be))[:h_bytes],'little')
   return -v if neg0 else v
  a=int.from_bytes(product(abs(ae),abs(bo))[:h_bytes],'little')
  b=int.from_bytes(product(abs(ao),abs(be))[:h_bytes],'little')
  return b-a if neg0 else a-b
 def lanes(f,g,scale):
  fm_e,fm_o,fp_e,fp_o=f;gm_e,gm_o,gp_e,gp_o=g
  if scale:
   m_e,m_o=full_e-fp_e,full_o-fp_o;q_e,q_o=on_e-gm_e,on_o-gm_o
   z=odd(m_e-fm_e,m_o-fm_o,q_e-gp_e,q_o-gp_o)
   return odd(m_e,m_o,g_even-gp_e,g_odd-gp_o)-z,odd(full_e-fm_e,full_o-fm_o,q_e,q_o)-z
  z=odd(-fp_e-fm_e,-fp_o-fm_o,-gm_e-gp_e,-gm_o-gp_o)
  return odd(-fp_e,-fp_o,-gp_e,-gp_o)-z,odd(-fm_e,-fm_o,-gm_e,-gm_o)-z
 def read_mul(value,nvec):
  raw=memoryview((value&mask_h).to_bytes(h_bytes,'little')).cast('q')
  out=[];pos=0
  for s,sp in zip(parts,parts_prev):
   vs=raw[s];ps=raw[sp];ln=len(vs);ns=nvec[pos:pos+ln];pos+=ln
   out.extend([(x+(y<0))*n for x,y,n in zip(vs,ps,ns)])
  return out
 d0,d1=lanes(df,h,0);e0,e1=lanes(f,g,1)
 dm=read_mul(d0,norm);dp=read_mul(d1,neg_norm)
 em=read_mul(e0-jlo,norm);ep=read_mul(e1-jpo,neg_norm)
 if corrections:
  gi=corrections[0][2];gm,gp=ra[0][gi],ra[1][gi]
  hm,hp=gm+la[0][gi]-2*mid[0][gi],gp+la[1][gi]-2*mid[1][gi]
  ym,yp=la[0][gi]+4*(gm-mid[0][gi]),la[1][gi]+4*(gp-mid[1][gi])
  gz,yz,hz=Q-gm-gp,Q-ym-yp,-hm-hp
  l0,l1,r0,r1=left[0],left[1],right[0],right[1]
  for at,fi,_,mass in corrections:
   fm,fp=r0[fi],r1[fi];dx,dy=fm-l0[fi],fp-l1[fi]
   dm[at]+=(dy*hm-dx*hz)*mass;dp[at]+=(dy*hz-dx*hp)*mass
   em[at]+=((Q-fp-dy)*(Q-ym)-(fm+dx)*yz-(Q-fp)*(Q-gm)+fm*gz)*mass
   ep[at]+=((fp+dy)*yz+(Q-fm-dx)*yp-fp*gz-(Q-fm)*gp)*mass
 return dm+dp,em+ep
def path_difference_bound(left,right):
 return max(max(abs(a:=x-y),abs(b:=p-q),abs(a+b))for x,p,y,q in zip(*left,*right))
def path_second_difference_bound(left,middle,right):
 return max(max(abs(a:=x+y-2*z),abs(b:=p+q-2*r),abs(a+b))for x,p,z,r,y,q in zip(*left,*middle,*right))
def path_verify(conv,*laws):
 squares,crosses=auxiliary_path_tables(conv,laws)
 main=[(m+[0],p+[Q])for m,p in laws]
 moved=0;den=[PATH_DEN*x for x in range(3*Q+1)]
 M=conv.apply_main;W=len(conv.main)
 _,product,_=packed_arithmetic(conv.Nm+1)
 parts=conv.M[9];parts_prev=tuple(slice(s.start-1,s.stop-1,s.step)for s in parts)
 neg_norm=[-n for n in conv.M[7]]
 h_stop=parts[-1].stop;h_bytes=h_stop<<3;mask_h=(1<<(64*h_stop))-1;Q_row=[Q]*W
 for left,right,la,mid,ra in zip(main,main[1:],squares,crosses,squares[1:]):
  f=path_difference_bound(left,right);g=path_difference_bound(la,ra);h=path_second_difference_bound(la,mid,ra)
  t=g+2*h
  need(2*conv.main_limb_bound*max(Q*(f+t)+f*t,f*h)<(1<<63)-1,'signed path carry bound')
 _pos=positive;_need=need;_ps=PATH_SPLITS
 for row,(_,_,_,_,on_e,on_o,_,_,corrections) in enumerate(conv.M[0]):
  start=row*W;end=start+W
  slices=[m[start:end]+list(map(difference,Q_row,p[start:end]))for m,p in laws]
  cache=({},{});last=None
  for i,(a,b)in enumerate(zip(slices,slices[1:])):
   if not any(x<y for x,y in zip(a,b)):last=None;continue
   left,right=main[i:i+2];la,ra=squares[i:i+2];mid=crosses[i]
   A=M(*left,*la,only=row,raw=True,cache=cache)if last is None else last
   if not(on_e or on_o or corrections):
    J=M(*right,*ra,only=row,raw=True,cache=cache);last=J
    for x,y,aa,jj in zip(a,b,A,J):
     if x<y:moved+=1;_need(aa>den[x] and jj>den[y],'affine pinned residual')
    continue
   J,jlo,jpo=M(*right,*ra,only=row,raw=True,cache=cache,packed=True);last=J
   D,E=path_probes(conv,row,left,right,la,mid,ra,cache,product,jlo&mask_h,jpo&mask_h,parts_prev,neg_norm,h_bytes,mask_h)
   for x,y,aa,jj,dd,ee in zip(a,b,A,J,D,E):
    if x<y:
     moved+=1;z=(aa+5*jj-ee)>>1
     a0=aa-den[x];b0=z+aa-jj+2*dd-den[2*x+y];c0=z+dd-den[x+2*y];d0=jj-den[y]
     if a0<=0 or b0<=0 or c0<=0 or d0<=0:_need(_pos(3*a0,b0,c0,3*d0,_ps),'continuation residual')
 return moved
@lru_cache(None)
def open_module(name):
 from pathlib import Path
 from runpy import run_path
 directory=Path(__file__).resolve().parent
 if(directory/'files'/'moments.py').is_file():
  directory=directory/'files'
 return run_path(str(directory/name))
def transfer():
 return Transfer(540,306,[(-648, -646, 2), (-641, -281, 5), (-280, 281, 1), (286, 646, 5), (648, 648, 1)],[(-686, -682, 4), (-677, -302, 5), (-301, 302, 1), (307, 682, 5), (686, 686, 1)],[(-484, -480, 4), (-460, -300, 20), (-292, -204, 8), (-200, -120, 2), (-119, 80, 1), (82, 160, 2), (178, 484, 18)],1392,1705,-14920,substeps=2)
def _table_data(n):
 return [
  (open_module('moments.py')['_B_K0_0'],open_module('moments.py')['_B_F0_0'],'predict',8,8,0),
  (open_module('moments.py')['_B_K1_0'],open_module('moments.py')['_B_F1_0'],'predict',8,8,0),
  (open_module('moments.py')['_B_K2_0'],open_module('moments.py')['_B_F2_0'],'predict',8,8,0)
 ][n]
def decode(conv,n):
 energy=open_module('energy.py')
 k,fx,mode,tdx,tdy,toff=_table_data(n)
 if mode=='signed':m,p=energy['decode_signed'](conv,Q,k,fx,tdx,tdy)
 else:m,p=energy['predict_endpoint'](conv,Q,k,fx,tdx,tdy,toff)
 need(sha256(array('H',m+p).tobytes()).hexdigest()==DIGESTS[n],'packed endpoint digest')
 return m,p
def exact_energy():
 moments,gain,energy=(open_module(name)for name in('moments.py','gain.py','energy.py'))
 need(energy['THRESHOLD']==gain['T']==F(-373,1000),'threshold agreement')
 rows,initial_energy=moments['compute']()
 early,late,ne,nl=gain['adjacent_floor']()
 c_run=gain['adjacent_floor'](bridge=True)
 m_run=gain['adjacent_floor'](bridge='matching')
 need(c_run==F(9196545628572687,4722366482869645213696) and m_run==F(26169953218156991,4722366482869645213696),'bridge floors')
 need((ne,nl)==(4041,13598),'adjacent repair coverage')
 need((early,late)==(F(1720131363,50000000000000),F(21104157701,1000000000000000)),'center floors')
 cost=energy['energy'](rows,initial_energy,moments,gain,early+late+c_run+m_run)
 need(cost['energy_upper_1e20']==CAP_NUMERATOR,'strict energy ceiling')
 majority=energy['initial'](rows,moments,gain)
 return{'directed_energy':cost,'directed_initial_majority':majority}
def entropy_part(part):
 e=open_module('gain.py')['semantic'](part,CAP_NUMERATOR)
 need(e['checks']==(172608, 38050)[part]and e['coefficient']==SCORE,'entropy partition')
 return e
def prefix_evidence():
 import gc
 conv=transfer()
 start=conv.advance(*collar_start(conv,COLLAR_DEPTH),PREFIX_DEPTH)
 tabs=[decode(conv,i)for i in range(PREFIX_KNOTS)]
 count=path_verify(conv,start,*tabs)
 del conv,start,tabs;gc.collect()
 return{'prefix_sha256':DIGESTS[PREFIX_KNOTS-1],'prefix_depth':PREFIX_DEPTH,'collar_depth':COLLAR_DEPTH,
 'prefix_knots':PREFIX_KNOTS,'path_layers':PATH_LAYERS,'checked_moving_pairs':count,
 'semantic':[entropy_part(0)],'required_followup':{'phase':'terminal'}}
def graph_terminal():
 import gc
 conv=transfer()
 tabs=[decode(conv,i)for i in range(PREFIX_KNOTS-1,len(DIGESTS))]
 count=path_verify(conv,*tabs)
 truth_controls()
 literal_minimum_controls()
 upper=root(conv,*tabs[-1],GRID_STEP,GRID_STEP)
 need(upper==ROOT_UPPER and 2*upper<Q,'terminal majority')
 depth=len(DIGESTS)*PATH_LAYERS+PREFIX_DEPTH*len(conv.y_axis)+COLLAR_DEPTH
 del conv,tabs;gc.collect()
 return{'terminal_upper_num':upper,'terminal_upper_den':Q,'prefix_sha256':DIGESTS[PREFIX_KNOTS-1],
 'endpoint_sha256':list(DIGESTS),'prefix_depth':PREFIX_DEPTH,'collar_depth':COLLAR_DEPTH,
 'depth':depth,'continuation_pairs':count,
 'root_truth_controls':72,'literal_root_minima':162,'literal_NAE_controls':9}
def terminal_evidence():
 graph=graph_terminal()
 return dict(graph,threshold='-373/1000',graph_cap=str(F(CAP_NUMERATOR,10**20)),
 coefficient=SCORE,semantic=[entropy_part(1)],**exact_energy())
def single_evidence():
 conv=transfer()
 start=conv.advance(*collar_start(conv,COLLAR_DEPTH),PREFIX_DEPTH)
 tables=[decode(conv,i)for i in range(len(DIGESTS))]
 count=path_verify(conv,start,*tables)
 truth_controls()
 literal_minimum_controls()
 upper=root(conv,*tables[-1],GRID_STEP,GRID_STEP)
 need(upper==ROOT_UPPER and 2*upper<Q,'terminal majority')
 depth=len(DIGESTS)*PATH_LAYERS+PREFIX_DEPTH*len(conv.y_axis)+COLLAR_DEPTH
 del conv,start,tables
 return{'terminal_upper_num':upper,'terminal_upper_den':Q,'endpoint_sha256':list(DIGESTS),
 'prefix_depth':PREFIX_DEPTH,'collar_depth':COLLAR_DEPTH,'depth':depth,'continuation_pairs':count,
 'threshold':'-373/1000','graph_cap':str(F(CAP_NUMERATOR,10**20)),
 'coefficient':SCORE,'semantic':[entropy_part(0),entropy_part(1)],**exact_energy()}
def run(request):
 if request=={'phase':'prefix'}:
  return prefix_evidence()
 if request=={'phase':'terminal'}:
  return terminal_evidence()
 if request=={'phase':'single'}:
  return single_evidence()
 raise ValueError('expected the declared prefix or terminal phase')
if __name__=='__main__':
 import json
 print(json.dumps(run(json.loads(sys.stdin.read())),sort_keys=True))
