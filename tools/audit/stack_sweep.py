#!/usr/bin/env python3
"""Does the stack's position change bench_erf's speed? (#120)

    python3 tools/audit/stack_sweep.py -o <outdir> <bench_erf> [<bench_erf> ...]

On an Intel CPU a load just after an AVX2 gather is delayed when it touches
page offset 0x7c0. erf's batch loop reloads spilled constants there. This runs
each unchanged program at 128 stack positions, 32 bytes apart (one 4 KB page),
by padding its environment, and predicts the slow positions from its machine
code. macOS on an x86-64 CPU with AVX2 only: Linux randomises the stack within
the page, and a CPU without AVX2 (Ivy Bridge) has no gather to be delayed.

Needs a quiet machine, Xcode's command-line tools and Python 3.9; no corvus
build. About 2 minutes a program. It suspends nothing and changes no setting.
Writes <outdir>/environment.txt, summary.txt and one <n>.txt per program:
the padding, then ns per element of each run.
"""
import argparse, hashlib, os, platform, re, subprocess, sys, tempfile, time
from collections import Counter
from statistics import median

STEP, POSITIONS, WINDOW, PAGE = 32, 128, 0x7C0, 0x1000
KERNEL, ENTRY = "__ZN6corvus6N_AVX2L7ErfImplE", "__ZN6corvus3erfE"
# Prints the stack pointer at main's entry.
STAND_IN = """#include <cstdio>
#include <cstdint>
int main() {
  std::printf("%lx\\n", static_cast<unsigned long>(
      reinterpret_cast<std::uintptr_t>(__builtin_frame_address(0)) + 8));
}
"""


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw).stdout


def padded(pad):
    return {"CORVUS_EXPECT_TARGET": "AVX2", "P": "x" * pad}


def wait_quiet(limit, out):
    """Two 5-second samples in a row under <limit> % of all threads."""
    good = 0
    for _ in range(24):
        idle = re.findall(r"([\d.]+)% idle", run(["/usr/bin/top", "-l", "2", "-s", "5", "-n", "0"]))
        busy = 100 - float(idle[-1])
        out(f"ambient {busy:.1f}%")
        good = good + 1 if busy < limit else 0
        if good == 2:
            return
    sys.exit(f"STOPPED: ambient load stayed over {limit}%; nothing timed")


def time_once(exe, pad):
    """Median ns per element over the array sizes, from one fresh process."""
    text = run([exe], env=padded(pad))
    if "SIMD target: AVX2" not in text:
        sys.exit(f"{exe}: not running AVX2:\n{text}")
    return median(float(m) for m in re.findall(r"^\s*\d+\s+([\d.]+)\s+[\d.]+\s+[\d.]+x", text, re.M))


def slow_line(values):
    """8% over the fast level: the 10th percentile, so one low run cannot set it."""
    return sorted(values)[len(values) // 10] * 1.08


def sweep(exe):
    """{padding: [ns, ...]}: every position once, then the slow ones twice more.

    Shuffled, and the repeats come in later passes, so a burst of other work
    cannot hold a position slow: the median of three decides.
    """
    order = [i * 53 % POSITIONS * STEP for i in range(POSITIONS)]
    runs = {pad: [time_once(exe, pad)] for pad in order}
    line = slow_line([v[0] for v in runs.values()])
    again = [pad for pad in order if runs[pad][0] > line]
    for _ in range(2):
        for pad in again:
            runs[pad].append(time_once(exe, pad))
    return dict(sorted(runs.items()))


def body(asm, name):
    m = re.search(r"^[0-9a-f]+ <" + re.escape(name) + r"[^\n]*>:\n(.*?)(?=^[0-9a-f]+ <|\Z)", asm, re.M | re.S)
    if not m:
        raise ValueError(f"no {name} in the disassembly")
    return m.group(1).splitlines()


def lowered(lines, stop):
    """Bytes the stack pointer drops before the first line matching <stop>."""
    n = 0
    for line in lines:
        if re.search(stop, line):
            return n
        n += 8 * ("pushq" in line)
        m = re.search(r"subq\s+\$(0x[0-9a-f]+|\d+), %rsp", line)
        n += int(m[1], 0) if m else 0
    raise ValueError(f"no {stop} found")


def slots(lines):
    """Stack slots read, not written, by these lines."""
    found = set()
    for line in lines:
        code = line.split("##")[0].rstrip()
        m = re.search(r"(0x[0-9a-f]+)?\(%rsp\)", code)
        if m and "leaq" not in code and not re.search(r",\s*(0x[0-9a-f]+)?\(%rsp\)$", code):
            found.add(int(m[1] or "0", 16))
    return found


def predict(exe, tmp, pads):
    """{padding: 'A' | 'B' | '.'} and the slots read after and before the gathers."""
    asm = run(["xcrun", "objdump", "-d", "--no-show-raw-insn", exe])
    kernel, entry = body(asm, KERNEL), body(asm, ENTRY)
    jump = re.compile(r"\sj[a-z]+\s")
    gathers = [i for i, line in enumerate(kernel) if "vgather" in line]
    after, before = set(), set()
    # erf gathers three values per vector; the array loop is the group with
    # the most stack reads. Code after its first branch is not counted.
    for i in range(0, len(gathers) - 2, 3):
        first, last = gathers[i], gathers[i + 2]
        end = next((j for j in range(last, len(kernel)) if jump.search(kernel[j])), len(kernel))
        top = max((j for j in range(first) if jump.search(kernel[j])), default=0)
        a, b = slots(kernel[last:end]), slots(kernel[top:first])
        if len(a) + len(b) > len(after) + len(before):
            after, before = a, b
    frame = lowered(kernel[next(i for i, l in enumerate(kernel) if "andq" in l):], "vbroadcast|cmpq")
    to_kernel = (lowered(body(asm, "_main"), "callq") + 8 + lowered(entry, r"callq\s+\*") + 8
                 + lowered(kernel, "andq"))
    # The program's path is on its stack, so the stand-in's must be as long.
    fill = len(exe) - len(tmp) - 2
    if fill < 1:
        raise ValueError(f"path too short, needs {len(tmp) + 3} characters or more")
    parts, left = [], fill
    while left > 200:
        parts.append("d" * 199)
        left -= 200
    twin = os.path.join(tmp, *parts, "d" * left + "m")
    os.makedirs(os.path.dirname(twin), exist_ok=True)
    src = os.path.join(tmp, "s.cpp")
    with open(src, "w") as f:
        f.write(STAND_IN)
    run(["xcrun", "c++", "-O2", "-fno-omit-frame-pointer", src, "-o", twin])
    if len(twin) != len(exe):
        raise ValueError("stand-in path length is wrong")
    seen = Counter(int(run([twin], env=padded(0)), 16) % PAGE for _ in range(20))
    main_sp = seen.most_common(1)[0][0]
    tag = {}
    for pad in pads:
        slot = (WINDOW - (((main_sp - pad - to_kernel) & ~31) - frame)) % PAGE
        tag[pad] = "A" if slot in after else "B" if slot in before else "."
    return tag, after, before


def report(exe, res, tmp, out):
    ns = list(res.values())
    line = slow_line(ns)
    slow = [p for p in res if res[p] > line]
    out(f"  {len(ns)} positions: median {median(ns):.2f} ns, range {min(ns):.2f}-{max(ns):.2f}, slow {len(slow)}")
    try:
        tag, after, before = predict(exe, tmp, list(res))
    except (ValueError, StopIteration, subprocess.CalledProcessError) as e:
        out(f"  no prediction: {e}")
        tag = {}
    if tag:
        out(f"  slots read after the gathers:  {' '.join(map(hex, sorted(after))) or 'none'}")
        out(f"  slots read before the gathers: {' '.join(map(hex, sorted(before))) or 'none'}")
        out("  predicted  " + "".join(tag[p] for p in res))
    out("  measured   " + "".join("#" if v > line * 1.15 else "+" if v > line else "." for v in ns))
    for t, name in (("A", "read after gathers"), ("B", "read before gathers"), (".", "neither")):
        q = [res[p] for p in res if tag.get(p) == t]
        if q:
            out(f"  {name:20s} {len(q):3d} positions, slow {sum(v > line for v in q):3d}, "
                f"median {median(q):.2f} ns, range {min(q):.2f}-{max(q):.2f}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("exe", nargs="+", help="a bench_erf to run")
    ap.add_argument("-o", "--out", required=True, help="output folder")
    ap.add_argument("-m", "--max-ambient", type=float, default=8, help="percent of all threads (default 8)")
    a = ap.parse_args()
    if platform.system() != "Darwin" or platform.machine() != "x86_64":
        sys.exit("macOS on x86-64 only (see the text at the top of this file)")
    if run(["sysctl", "-n", "hw.optional.avx2_0"]).strip() != "1":
        sys.exit("this CPU has no AVX2, so no gather instruction: nothing to measure")
    exes = [os.path.abspath(e) for e in a.exe]
    for e in exes:
        if not os.access(e, os.X_OK):
            sys.exit(f"not an executable: {e}")
    os.makedirs(a.out, exist_ok=True)
    log = open(os.path.join(a.out, "summary.txt"), "w")

    def out(s):
        print(s, flush=True)
        log.write(s + "\n")

    with open(os.path.join(a.out, "environment.txt"), "w") as f:
        f.write(run(["sysctl", "machdep.cpu.brand_string", "machdep.cpu.stepping",
                     "machdep.cpu.microcode_version", "hw.model"]) + run(["sw_vers"]))
        for e in exes:
            with open(e, "rb") as b:
                f.write(f"{hashlib.sha256(b.read()).hexdigest()}  {e}\n")
    awake = subprocess.Popen(["caffeinate", "-is", "-w", str(os.getpid())])
    try:
        with tempfile.TemporaryDirectory(dir="/tmp", prefix="s") as tmp:
            for n, e in enumerate(exes, 1):
                out(f"{n}: {e}")
                wait_quiet(a.max_ambient, out)
                t = time.time()
                runs = sweep(e)
                with open(os.path.join(a.out, f"{n}.txt"), "w") as f:
                    f.writelines(f"{p} {' '.join(f'{x:.3f}' for x in v)}\n" for p, v in runs.items())
                out(f"  swept in {time.time() - t:.0f} s, {sum(len(v) > 1 for v in runs.values())} positions run three times")
                report(e, {p: median(v) for p, v in runs.items()}, tmp, out)
    finally:
        awake.terminate()


if __name__ == "__main__":
    main()
