"""Audit Part 1: generate the IEEE edge-case input file for edge_probe.

Usage: python gen_edges.py <repo> > edges.txt
Each line: <fn> <bits> [<bits> [<bits>]]   (16 hex digits per argument)

Inputs per the audit brief: +-0, +-subnormals, +-DBL_MIN, +-DBL_MAX, +-inf,
quiet/payload/signalling NaN, 1 +- ulp, -1 +- ulp, every registered kernel seam
(tools/hunt/families/*.SEAMS with a plain coordinate) and 0..2 ulp either side,
documented domain edges and one ulp outside, overflow/underflow thresholds.
Multi-argument functions get the cross product of per-argument edge lists plus
diagonals. NaNs carry a payload tagged with the argument index so the
"last argument's payload wins" contract is checkable.
"""
import importlib
import math
import struct
import sys
from pathlib import Path

repo = Path(sys.argv[1])
sys.path.insert(0, str(repo / "tools" / "hunt"))
sys.path.insert(0, str(repo / "tools"))


def bits(d):
    return struct.unpack("<Q", struct.pack("<d", d))[0]


def fb(u):
    return struct.unpack("<d", struct.pack("<Q", u & 0xFFFFFFFFFFFFFFFF))[0]


def nxt(x, k):
    """k ulps away from x in the ordered-integer sense (crosses zero)."""
    if math.isnan(x) or math.isinf(x):
        return x
    u = bits(x)
    o = u if u < (1 << 63) else (1 << 63) - u  # ordered
    if u >= (1 << 63):
        o = -(u - (1 << 63))
    o += k
    if o >= 0:
        r = o
    else:
        r = (1 << 63) + (-o)
    if (r & 0x7FFFFFFFFFFFFFFF) > 0x7FF0000000000000:
        return x
    return fb(r)


INF = math.inf
DMAX = sys.float_info.max
DMIN = sys.float_info.min
SUB1 = 5e-324
SUBMAX = fb(0x000FFFFFFFFFFFFF)

# NaN kinds: bits, tagged later with the argument index in bits 8..11.
NAN_Q = 0x7FF8000000000000  # default quiet
NAN_QP = 0x7FF8000000001201  # quiet, payload
NAN_QN = 0xFFF80000DEAD0002  # quiet, sign bit set, payload
NAN_S = 0x7FF0000000000003  # signalling, payload 3
NAN_SP = 0x7FF4000000ABC004  # signalling, larger payload
NANS = [NAN_Q, NAN_QP, NAN_QN, NAN_S, NAN_SP]


def tag_nan(u, k):
    if u == NAN_Q:
        return u
    return u | ((k + 1) << 8)


def around(vals, k=2):
    out = []
    for v in vals:
        for j in range(-k, k + 1):
            out.append(nxt(v, j))
    return out


def both(vals):
    return list(vals) + [-v for v in vals]


def seams(module, fn, coord_ok=("x", "y", "z", "a", "s")):
    m = importlib.import_module("families." + module)
    out = []
    for s in m.SEAMS:
        if s["fn"] != fn or s.get("coord") not in coord_ok:
            continue
        v = s["value"]
        vs = v if isinstance(v, list) else [v]
        for w in vs:
            if isinstance(w, (int, float)):
                out.append((s.get("coord"), float(w)))
    return out


GENERIC_POS = [
    0.0, SUB1, 2 * SUB1, fb(0x0008000000000000), SUBMAX, DMIN, nxt(DMIN, 1),
    2.0 ** -1000, 1e-300, 2.0 ** -969, 2.0 ** -968, 2.0 ** -967, 2.0 ** -537, 2.0 ** -512, 2.0 ** -511,
    2.0 ** -480, 1e-100, 2.0 ** -54, 2.0 ** -53, 2.0 ** -52, 2.0 ** -30, 2.0 ** -27, 2.0 ** -26, 1e-5, 2.0 ** -6,
    1 / 16, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 8.0, 10.0, 20.0, 26.0, 27.0, 28.0, 38.0, 100.0,
    170.0, 171.0, 172.0, 700.0, 708.0, 709.0, 710.0, 713.0, 714.0, 745.0, 746.0, 1e4, 2.0 ** 23, 1e15,
    2.0 ** 52, 2.0 ** 52 + 1, 2.0 ** 53, 2.0 ** 53 + 2, 2.0 ** 63, 1e22, 1e100, 2.0 ** 511, 2.0 ** 512,
    1e300, 2.0 ** 996, 2.0 ** 997, 2.5599833e305, 2.0 ** 1023, nxt(DMAX, -1), DMAX, INF,
]
ULP_CENTRES = [0.5, 1.0, 2.0, 1.5, 0.25, 4.0]

UNARY = {}


def unary_list(fn, module, extra=(), neg=True):
    vals = list(GENERIC_POS) + around(ULP_CENTRES, 2)
    sv = [v for _, v in seams(module, fn)]
    vals += around([abs(v) for v in sv], 2)
    vals += around(list(extra), 2)
    if neg:
        vals = vals + [-v for v in vals]
    else:
        vals = vals + [-v for v in vals if v in (0.0, SUB1, DMIN, 1.0, DMAX, INF)] + [nxt(-1.0, 1), nxt(-1.0, -1)]
    seen, out = set(), []
    for v in vals:
        u = bits(v)
        if u not in seen:
            seen.add(u)
            out.append(u)
    out += NANS
    return out


halfpi = [math.pi / 4, math.pi / 2, math.pi, 3 * math.pi / 2, 2 * math.pi, 1e5 * math.pi, 6381956970095103.0 * 2.0 ** 797,
          2.0 ** 23, 2.0 ** 22, 2.0 ** 24, 1e10, 2.0 ** 1000]
lg_poles = [float(k) for k in range(0, 12)] + [100.0, 170.5, 171.5, 1e15 + 0.5, 2.0 ** 51 + 0.5, 2.0 ** 52 - 0.5, 2.0 ** 52 - 1.0, 4503599627370497.0]
UNARY["erf"] = unary_list("erf", "erf")
UNARY["erfc"] = unary_list("erfc", "erfc", extra=[26.5, 26.55, 26.6, 27.2, 27.3, 5.8, 5.9])
UNARY["lgamma"] = unary_list("lgamma", "lgamma", extra=lg_poles)
UNARY["erfinv"] = unary_list("erfinv", "erfinv", extra=[1.0, 0.9999, 2.0])
UNARY["erfcinv"] = unary_list("erfcinv", "erfinv", extra=[1.0, 2.0, 1.9999, 3.0])
UNARY["digamma"] = unary_list("digamma", "digamma", extra=lg_poles + [1.4616321449683623])
UNARY["trigamma"] = unary_list("trigamma", "trigamma", extra=lg_poles)
for f in ("i0", "i1", "i0e", "i1e"):
    UNARY[f] = unary_list(f, "bessel", extra=[713.9876, 713.98, 714.0, 7.999, 8.0])
UNARY["exp"] = unary_list("exp", "elementary", extra=[709.782712893384, 709.7827128933841, 745.1332191019411, 745.1332191019412, 708.3964185322641])
UNARY["expm1"] = unary_list("expm1", "elementary", extra=[709.782712893384, 38.0, 37.0, 36.7368005696771, 2.0 ** -6])
UNARY["log"] = unary_list("log", "elementary")
UNARY["log1p"] = unary_list("log1p", "elementary", extra=[1.0, 0.9999999999999999, 2.0 ** -30])
UNARY["log1pmx"] = unary_list("log1pmx", "elementary", extra=[1.0, 1 / 16, 2.0 ** -480])
UNARY["cos"] = unary_list("cos", "elementary", extra=halfpi)
UNARY["sin"] = unary_list("sin", "elementary", extra=halfpi)

# ---- multi-argument lists ---------------------------------------------------
SHAPE = [0.0, SUB1, SUBMAX, DMIN, 1e-300, 1e-100, 1e-17, 2.0 ** -53, 1e-8, 0.3, 0.5, nxt(1.0, -1), 1.0, nxt(1.0, 1), 1.5, 2.0,
         8.0, nxt(20.0, -1), 20.0, nxt(20.0, 1), 33.0, 1e4, 1e6, 1e15, 2.0 ** 47, 2.0 ** 53, 1e31, 3e34, 5e35, 1e100, 2.0 ** 996, 1e300, DMAX, INF,
         -0.0, -SUB1, -1.0, -INF]
XPOS = [0.0, -0.0, SUB1, DMIN, 1e-300, 1e-17, 1e-10, 0.5, 1.0, nxt(1.0, 1), 2.0, 19.0, 20.0, 21.0, 700.0, 745.0, 1e4, 1e15, 2.0 ** 53,
        1e34, 1e100, 1e300, DMAX, INF, -SUB1, -1.0, -INF]
UNIT = [0.0, -0.0, SUB1, SUBMAX, DMIN, 1e-300, 1e-17, 2.0 ** -53, 2.0 ** -11, 0.25, 0.45, nxt(0.5, -1), 0.5, nxt(0.5, 1), 0.55, 0.75,
        1 - 2.0 ** -11, nxt(1.0, -1), 1.0, nxt(1.0, 1), 2.0, DMAX, INF, -SUB1, -1.0, -INF]
# Smaller shape list for the ternary cross product.
SHAPE3 = [0.0, SUB1, DMIN, 1e-300, 1e-17, 1e-8, 0.5, nxt(1.0, -1), 1.0, nxt(1.0, 1), 2.0, 20.0, 33.0, 1e6, 2.0 ** 47, 1e15, 1e31, 1e35,
          1e300, DMAX, INF, -0.0, -SUB1, -1.0, -INF]
UNIT3 = [0.0, -0.0, SUB1, DMIN, 1e-300, 1e-17, 2.0 ** -53, 0.25, 0.45, nxt(0.5, -1), 0.5, nxt(0.5, 1), 0.75, nxt(1.0, -1), 1.0,
         nxt(1.0, 1), 2.0, INF, -SUB1, -1.0, -INF]


def with_nans(vals, k, kinds=(NAN_QP, NAN_QN, NAN_S)):
    return [bits(v) for v in vals] + [tag_nan(u, k) for u in kinds]


def emit(fn, args):
    print(fn, " ".join("%016x" % a for a in args))


for fn, lst in UNARY.items():
    for u in lst:
        emit(fn, (u,))

for fn in ("gamma_p", "gamma_q"):
    A = with_nans(SHAPE, 0)
    X = with_nans(XPOS, 1)
    for a in A:
        for x in X:
            emit(fn, (a, x))
    for av in SHAPE:  # diagonals x = a, a +- ulp, a + 1, a/2, 2a
        if av > 0 and math.isfinite(av):
            for xv in (av, nxt(av, 1), nxt(av, -1), av + 1.0, av / 2, 2 * av, nxt(av + 1.0, 1), nxt(av + 1.0, -1)):
                emit(fn, (bits(av), bits(xv)))

for fn in ("gamma_p_inv", "gamma_q_inv"):
    A = with_nans(SHAPE, 0)
    P = with_nans(UNIT, 1)
    for a in A:
        for p in P:
            emit(fn, (a, p))

A = with_nans(SHAPE, 0)
B = with_nans(SHAPE, 1)
for a in A:
    for b in B:
        emit("lbeta", (a, b))

for fn in ("beta_p", "beta_q", "beta_p_inv", "beta_q_inv"):
    A = with_nans(SHAPE3, 0)
    B = with_nans(SHAPE3, 1)
    X = with_nans(UNIT3, 2)
    for a in A:
        for b in B:
            for x in X:
                emit(fn, (a, b, x))
