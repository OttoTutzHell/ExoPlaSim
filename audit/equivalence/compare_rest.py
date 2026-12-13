"""Compare two PlaSim restart files field by field.
Usage: compare_rest.py REF OTHER [--quiet]
Restart format (restartmod.f90): Fortran sequential records, alternating a 16-byte name and a data
record (int32 scalar, float64 scalar, float64 array, or int32 seed array).
Prints, per field, max|diff| and that divided by the reference field's RMS (scale-free).
The RNG seed record is ignored (clock-based).
Exit status 0 if every field is bit-identical, 1 otherwise."""
import sys, numpy as np

def records(path):
    b = open(path, "rb").read(); i = 0
    while i < len(b):
        n = int(np.frombuffer(b, "<i4", 1, i)[0]); yield b[i + 4:i + 4 + n]
        assert int(np.frombuffer(b, "<i4", 1, i + 4 + n)[0]) == n, "bad record marker"
        i += n + 8

def read(path):
    out = {}; r = records(path)
    for name in r:
        key = name.decode("ascii", "replace").strip()
        data = next(r)
        if len(data) == 4 or "seed" in key.lower():
            arr = np.frombuffer(data, "<i4").astype(np.float64)
        else:
            arr = np.frombuffer(data, "<f8")
        k = key; j = 1
        while k in out: j += 1; k = f"{key}#{j}"   # repeated names (e.g. per-process) stay distinct
        out[k] = arr
    return out

def compare(a, b):
    rows = []
    for k in a:
        if k not in b: rows.append((k, None, None, "missing in OTHER")); continue
        x, y = a[k], b[k]
        if x.shape != y.shape: rows.append((k, None, None, f"shape {x.shape} vs {y.shape}")); continue
        d = np.abs(x - y); m = float(d.max()) if d.size else 0.0
        rms = float(np.sqrt(np.mean(x * x))) if x.size else 0.0
        rows.append((k, m, m / rms if rms > 0 else (0.0 if m == 0 else np.inf), ""))
    for k in b:
        if k not in a: rows.append((k, None, None, "missing in REF"))
    return rows

if __name__ == "__main__":
    a, b = read(sys.argv[1]), read(sys.argv[2])
    for d in (a, b): d.pop("seed", None)   # clock-seeded RNG state; never feeds this configuration's physics (rerun of one build: state bit-identical, seed not)
    rows = compare(a, b)
    ident = all(m == 0 for _, m, _, note in rows if not note) and not any(note for *_, note in rows)
    worst = max((r for r in rows if r[2] is not None), key=lambda r: r[2])
    if "--quiet" not in sys.argv:
        for k, m, rel, note in sorted(rows, key=lambda r: -(r[2] or 0)):
            print(f"{k:18s} " + (note if note else f"max|d|={m:.3e}  /rms={rel:.3e}"))
    print(f"fields={len(rows)} identical={ident} worst={worst[0]} rel={worst[2]:.3e}")
    sys.exit(0 if ident else 1)
