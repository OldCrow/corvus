# Compare corvus span-of-1 results (neon-edge.tsv) with libm on IEEE class:
# NaN / +-inf / signed zero / exact equality of specials. Not an ulp check.
import math, struct, sys
def d(h): return struct.unpack('<d', struct.pack('<Q', int(h,16)))[0]
def cls(x):
    if math.isnan(x): return 'nan'
    if math.isinf(x): return 'inf+' if x>0 else 'inf-'
    if x==0: return 'z-' if math.copysign(1,x)<0 else 'z+'
    return 'fin'
def safe(f,x):
    try: return f(x)
    except OverflowError: return math.inf
    except ValueError: return math.nan
def lg(x):
    if math.isinf(x): return math.inf
    if x==0: return math.inf
    return math.lgamma(x)
ref={'erf':math.erf,'erfc':math.erfc,'lgamma':lg,'exp':math.exp,'expm1':math.expm1,
     'log':lambda x: -math.inf if x==0 else math.log(x),'log1p':lambda x: -math.inf if x==-1 else math.log1p(x),
     'sin':math.sin,'cos':math.cos}
bad={}
for line in open(sys.argv[1]):
    p=line.split()
    if p[0] not in ref or len(p)!=3: continue
    x=d(p[1]); got=d(p[2])
    if math.isnan(x): continue
    try:
        want=ref[p[0]](x)
    except OverflowError: want=math.inf if p[0] in('exp','expm1') else math.nan
    except ValueError: want=math.nan
    c1,c2=cls(got),cls(want)
    if p[0] in ('sin','cos') and math.isinf(x): want=math.nan; c2='nan'
    if c1!=c2:
        # tolerate underflow/overflow boundary: fin vs z / fin vs inf near threshold
        bad.setdefault(p[0],[]).append((p[1],x,got,want,c1,c2))
for k,v in bad.items():
    print(k,len(v))
    for e in v[:12]: print('   ',e[0],repr(e[1]),'corvus',repr(e[2]),'libm',repr(e[3]),e[4],e[5])
