"""Reproduce Saad and Ting's three gamma summaries from the archived draws.

Requires NumPy. Provide the original NPZ path to work offline. The default
fetches only that file from the pinned commit. No fit or sampling is run.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import urllib.request
import numpy as np

REV = "4333e9fbb437142ce14e01b9451719a79a0113e7"
BLOB = "9407c47f6292781902a729e8699827bf8176a2fc"
URL = f"https://raw.githubusercontent.com/seratsaad/wb3d-gamma/{REV}/posterior_samples.npz"
# Order is median, lower error, upper error. Table 1 has interval endpoints
# for the first two models. Appendix A supplies the third model.
PAPER = {
    "baseline": ([1.00, 0.19, 0.24], [0.81, 1.24]),
    "geometric_deprojection": ([1.56, 0.18, 0.21], [1.38, 1.77]),
    "geometric_rperp_exact": ([1.59, 0.19, 0.23], [1.40, 1.82]),
}

def verify(data):
    git_id = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
    if git_id != BLOB:
        raise ValueError("File differs from the pinned Git object")
    checks = {}
    with np.load(io.BytesIO(data), allow_pickle=False) as samples:
        if set(samples.files) != set(PAPER):
            raise ValueError("Unexpected array names")
        for name, (published, bounds) in PAPER.items():
            x = samples[name]
            if x.shape != (12000,) or not np.isfinite(x).all():
                raise ValueError(name)
            lo, med, hi = np.quantile(x, [0.16, 0.50, 0.84], method="linear").tolist()
            rounded = [round(v, 2) for v in [med, med-lo, hi-med]]
            if rounded != published or (bounds and [round(lo, 2), round(hi, 2)] != bounds):
                raise ValueError("Published interval mismatch in " + name)
            checks[name] = dict(n=int(x.size), q16=lo, q50=med, q84=hi,
                                median_minus_plus=rounded, below_one=int((x<1).sum()),
                                fraction_below_one=float((x<1).mean()))
    return dict(revision=REV, raw_url=URL, git_blob_sha1=git_id,
                sha256=hashlib.sha256(data).hexdigest(), quantiles="linear",
                results=checks, published_summaries_reproduced=True,
                scope="Comparison with released arrays. No refit or authentication of the generating run.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", nargs="?", type=Path)
    args = parser.parse_args()
    if args.archive:
        raw = args.archive.read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=45) as response:
            raw = response.read()
    print(json.dumps(verify(raw), indent=2))
