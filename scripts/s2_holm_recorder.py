"""Run one analysis script unchanged and record the bootstrap draws behind every 95% interval it computes.

numpy.percentile and numpy.nanpercentile are wrapped. Each call whose q is (2.5, 97.5) appends one JSON line to
$HOLM_REC/<script>.<pid>.jsonl, with: the script and its arguments, the calling file and line, the call's order, the
interval (lo, hi), the number of non-NaN draws, and for the nulls 0 and 1 the numbers of draws at or below and at or
above the null. A two-sided bootstrap p-value for null v is then min(1, 2 * min(n_le_v, n_ge_v) / n). The wrapped
functions return exactly what numpy returns, so the script's outputs do not change; the release's
compare_with_shipped.py checks that on a full run.
A script given as "-" is read from stdin, as `python -I - args <<EOF` does (s2_nowindow.sh, s2fl_score.sh); its
records go to stdin.<pid>.jsonl.
Usage: python -I s2_holm_recorder.py [-I] <script.py | -> [args...]   (HOLM_REC must name an existing directory)
       In reproduce_from_data.sh: PY="python3 -I /abs/path/s2_holm_recorder.py" bash reproduce_from_data.sh <out>
"""
import json
import os
import runpy
import sys

import numpy as np

_args = sys.argv[1:]
if _args and _args[0] == "-I":  # reproduce_from_data.sh calls "$PY -I script.py"
    _args = _args[1:]
_stdin = _args[0] == "-"
_script = "stdin" if _stdin else os.path.abspath(_args[0])
_out = os.path.join(os.environ["HOLM_REC"], f"{os.path.basename(_script)}.{os.getpid()}.jsonl")
_n = [0]


def _one(a, lo, hi, caller, caller_up, col):
    a = a[~np.isnan(a)]
    rec = {"script": os.path.basename(_script), "argv": _args[1:], "call": _n[0], "col": col, "caller": caller,
           "caller_up": caller_up, "lo": float(lo), "hi": float(hi), "n": int(a.size),
           "mean": float(a.mean()) if a.size else None, "le0": int((a <= 0).sum()), "ge0": int((a >= 0).sum()),
           "le1": int((a <= 1).sum()), "ge1": int((a >= 1).sum())}
    with open(_out, "a") as fh:
        fh.write(json.dumps(rec) + "\n")


def _record(vals, q, res, args, kw):
    try:
        if len(np.atleast_1d(q)) != 2 or not np.allclose(np.asarray(q, float), [2.5, 97.5]):
            return
        f = sys._getframe(2)
        caller = f"{os.path.basename(f.f_code.co_filename)}:{f.f_lineno}"
        up = f.f_back
        caller_up = f"{os.path.basename(up.f_code.co_filename)}:{up.f_lineno}" if up else ""
        arr, r = np.asarray(vals, float), np.asarray(res, float)
        axis = kw.get("axis", args[0] if args else None)
        if axis is None or r.shape == (2,):
            _one(arr.ravel(), r.ravel()[0], r.ravel()[1], caller, caller_up, None)
        else:  # one interval per position along the other axes
            cols = np.moveaxis(arr, axis, 0).reshape(arr.shape[axis], -1)
            r2 = r.reshape(2, -1)
            for j in range(cols.shape[1]):
                _one(cols[:, j], r2[0, j], r2[1, j], caller, caller_up, j)
        _n[0] += 1
    except Exception as e:  # recording must never change the script's behaviour
        sys.stderr.write(f"[holm-recorder] not recorded: {e}\n")


_pct, _nanpct = np.percentile, np.nanpercentile


def percentile(a, q, *args, **kw):
    res = _pct(a, q, *args, **kw)
    _record(a, q, res, args, kw)
    return res


def nanpercentile(a, q, *args, **kw):
    res = _nanpct(a, q, *args, **kw)
    _record(a, q, res, args, kw)
    return res


np.percentile, np.nanpercentile = percentile, nanpercentile
sys.argv = _args
if _stdin:
    exec(compile(sys.stdin.read(), "<stdin>", "exec"), {"__name__": "__main__", "__builtins__": __builtins__})
else:
    runpy.run_path(_script, run_name="__main__")
