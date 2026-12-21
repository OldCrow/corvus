import struct,sys,math
def d(h): return struct.unpack('<d', struct.pack('<Q', int(h,16)))[0]
want=sys.argv[2:]
for line in open(sys.argv[1]):
    p=line.split()
    if p[0] not in want: continue
    xs=[d(h) for h in p[1:-1]]
    if p[0] in ('erfinv','erfcinv','digamma','trigamma','i0','i1','i0e','i1e','log1pmx'):
        if all(abs(x) in (0.0,1.0,2.0,0.5,math.inf,1.7976931348623157e308,4.9406564584124654e-324,2.2250738585072014e-308) or math.isnan(x) or x in(-3.0,-1.0) for x in xs):
            print(p[0],[repr(x) for x in xs],'->',repr(d(p[-1])), p[-1])
