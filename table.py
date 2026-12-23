"""Prints the table of all test cases, read from runs/<case>/run_<build>.out(.gz).

RUN_TYPE DEBUG: largest |finite difference - analytical value| of the nine virial components in meV.
RUN_TYPE MD (atoms practically at rest): 1/3 trace of the stress in bar in steps 0, 1, 2, 3; it must not change.
"""
import glob, gzip, os, re

meV_per_Ha = 27211.386

def text(f):
    return gzip.open(f, "rt", errors="replace").read() if f.endswith(".gz") else open(f, errors="replace").read()

def virials(t):
    v = {}
    for k in ("Numerical", "Analytical"):
        m = re.search(r"DEBUG\| " + k + r" pv_virial.*\n((?:.*\n){3})", t)
        if m: v[k] = [float(x) for x in re.findall(r"-?\d+\.\d{6,}", m[1])]
    return v

def result(f):
    if f is None: return "not run"
    t = text(f)
    abort = re.search(r"\[ABORT\](.*(?:\n.*){0,3})", t)
    if abort:
        words = " ".join(re.sub(r"[*|_/\\]", " ", abort[1]).split()).removesuffix(" O")
        return "stops: " + words.split(". To continue")[0]
    if "PROGRAM ENDED" not in t: return "not finished"
    if "/run_" in f and "_MD/" in f:
        return ", ".join("%.1f" % float(x) for x in re.findall(r"STRESS\| 1/3 Trace\s+(\S+)", t))
    v = virials(t)
    assert len(v["Numerical"]) == len(v["Analytical"]) == 9, f
    return "%.4f" % (meV_per_Ha*max(abs(a - b) for a, b in zip(v["Numerical"], v["Analytical"])))

def table(cases, build_names=("master", "fix")):
    lines = ["| case | the current CP2K master | this pull request |", "|---|---|---|"]
    for c in cases:
        files = [(sorted(glob.glob(f"runs/{c}/run_{b}.out*")) or [None])[0] for b in build_names]
        lines.append(f"| `{c}` | " + " | ".join(result(f) for f in files) + " |")
    return "\n".join(lines)

if __name__ == "__main__":
    cases = sorted(os.path.basename(d) for d in glob.glob("runs/*"))
    print("### Virial: largest |finite difference - analytical value| (meV)\n\n" + table([c for c in cases if not c.endswith("_MD")]))
    print("\n### Molecular dynamics with atoms practically at rest: stress (1/3 trace, bar) in steps 0, 1, 2, 3\n\n" + table([c for c in cases if c.endswith("_MD")]))
