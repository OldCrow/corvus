# Check the span-of-1 dump against the SPECIALS documented in include/corvus/corvus.h.
import math, struct, sys
INF=math.inf
def d(h): return struct.unpack('<d', struct.pack('<Q', int(h,16)))[0]
def bits(x): return struct.unpack('<Q', struct.pack('<d', x))[0]
def isint(x): return math.isfinite(x) and x==math.floor(x)
NAN='nan'
def exact(got,want):
    if want==NAN: return math.isnan(got)
    return bits(got)==bits(want)
def S(x): return math.copysign(1,x)
def spec(fn,a):
    x=a[0]
    if any(math.isnan(v) for v in a): return NAN
    if fn=='erf':
        if x==0 or math.isinf(x): return math.copysign(0.0 if x==0 else 1.0,x)
    if fn=='erfc':
        if x==-INF: return 2.0
        if x==INF: return 0.0
    if fn=='lgamma':
        if x in (1.0,2.0): return 0.0
        if x==0 or (x<0 and isint(x)) or math.isinf(x): return INF
    if fn=='erfinv':
        if x==0: return x
        if abs(x)==1: return math.copysign(INF,x)
        if abs(x)>1: return NAN
    if fn=='erfcinv':
        if x==0: return INF
        if x==2: return -INF
        if x<0 or x>2: return NAN
    if fn in('gamma_p','gamma_q'):
        aa,xx=a
        if aa<0 or xx<0: return NAN
        if (aa==0 and xx==0) or (aa==INF and xx==INF): return NAN
        P = fn=='gamma_p'
        one,zero=(1.0,0.0) if P else (0.0,1.0)
        if xx==0: return zero          # P(a,0)=0 ; Q(a,0)=1
        if aa==INF: return zero
        if aa==0: return one
        if xx==INF: return one
    if fn=='digamma':
        if x==0: return -INF if S(x)>0 else INF
        if x==-INF or (x<0 and isint(x)): return NAN
        if x==INF: return INF
    if fn=='trigamma':
        if x==0 or x==-INF or (x<0 and isint(x)): return INF
        if x==INF: return 0.0
        if 0<abs(x)<1e-154: return INF
    if fn=='i0':
        if x==0: return 1.0
        if math.isinf(x): return INF
    if fn=='i1':
        if x==0 or math.isinf(x): return x
    if fn=='i0e':
        if x==0: return 1.0
        if math.isinf(x): return 0.0
    if fn=='i1e':
        if x==0 or math.isinf(x): return math.copysign(0.0,x)
    if fn=='exp':
        if x==0: return 1.0
        if x==-INF: return 0.0
        if x==INF: return INF
    if fn=='expm1':
        if x==0: return x
        if x==-INF: return -1.0
        if x==INF: return INF
    if fn=='log':
        if x==0: return -INF
        if x<0: return NAN
        if x==1: return 0.0
        if x==INF: return INF
    if fn=='log1p':
        if x==-1: return -INF
        if x<-1: return NAN
        if x==0: return x
        if x==INF: return INF
    if fn=='log1pmx':
        if x==0: return 0.0
        if x==-1: return -INF
        if x<-1: return NAN
        if x==INF: return -INF
    if fn=='cos':
        if x==0: return 1.0
        if math.isinf(x): return NAN
    if fn=='sin':
        if x==0: return x
        if math.isinf(x): return NAN
    if fn=='lbeta':
        aa,xx=a
        if aa<=0 or xx<=0 or math.isinf(aa) or math.isinf(xx): return NAN
    if fn in('gamma_p_inv','gamma_q_inv'):
        aa,p=a
        if aa<=0 or aa==INF or p<0 or p>1: return NAN
        if fn=='gamma_p_inv':
            if p==0: return 0.0
            if p==1: return INF
        else:
            if p==0: return INF
            if p==1: return 0.0
    if fn in('beta_p','beta_q','beta_p_inv','beta_q_inv'):
        aa,bb,xx=a
        inv=fn.endswith('inv'); P=fn.startswith('beta_p')
        if aa<0 or bb<0 or xx<0 or xx>1: return NAN
        a0,ai,b0,bi=aa==0,aa==INF,bb==0,bb==INF
        if (a0 and ai) or (b0 and bi) or (a0 and b0) or (ai and bi) or (a0 and bi) or (ai and b0):
            # two-way degeneracy among {a in {0,inf}, b in {0,inf}}: a0&bi both mass at 0 -> consistent? doc says any two-way degeneracy NaN
            return NAN
        fin=lambda v: 0<v<INF
        mass0 = a0 or bi   # all mass at 0
        mass1 = b0 or ai   # all mass at 1
        if not inv:
            if fin(aa) and fin(bb):
                if xx==0: return 0.0 if P else 1.0
                if xx==1: return 1.0 if P else 0.0
            elif mass0:
                if xx==0: return NAN
                return 1.0 if P else 0.0
            elif mass1:
                if xx==1: return NAN
                return 0.0 if P else 1.0
        else:
            pp=xx
            if mass0 and not mass1: return 0.0
            if mass1 and not mass0: return 1.0
            if fin(aa) and fin(bb):
                if P: return 0.0 if pp==0 else (1.0 if pp==1 else None)
                else: return 1.0 if pp==0 else (0.0 if pp==1 else None)
    return None
bad={}; n=0
for line in open(sys.argv[1]):
    p=line.split()
    fn=p[0]; args=[d(h) for h in p[1:-1]]; got=d(p[-1])
    w=spec(fn,args)
    if w is None: continue
    n+=1
    if not exact(got,w): bad.setdefault(fn,[]).append((args,got,w))
print('spec-checked',n)
for k,v in bad.items():
    print(k,len(v))
    for e in v[:8]: print('   ',[repr(x) for x in e[0]],'got',repr(e[1]),'want',repr(e[2]))
