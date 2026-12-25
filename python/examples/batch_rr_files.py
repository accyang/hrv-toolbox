"""HRV indices of every RR file that matches a pattern.

    python batch_rr_files.py "holter/*.txt" hrv_results.csv [segment_seconds]

Each file holds one recording as plain text: one RR interval in milliseconds
per line.  The script computes ``hrv_summary`` for each file and writes one
row per file to the output as comma-separated values.  The optional third
argument is the segment length in seconds for the spectrum, for example 300.

HRV toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.
"""

import csv
import glob
import os
import sys

import numpy as np

try:
    from hrvtoolbox import hrv_summary
except ImportError:  # run from a source checkout without installing
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
    from hrvtoolbox import hrv_summary


def batch_rr_files(pattern, outfile=None, **options):
    """Return a list of dictionaries, one per file; write them to ``outfile`` if given.

    ``options`` are passed on to ``hrv_summary``, for example ``segment=300``.
    """
    files = sorted(f for f in glob.glob(pattern) if os.path.isfile(f))
    if not files:
        raise FileNotFoundError(f'No file matches "{pattern}".')
    rows = []
    for path in files:
        rr = np.loadtxt(path, ndmin=2)[:, 0]
        row = {"file": os.path.basename(path)}
        row.update(hrv_summary(rr, **options))
        rows.append(row)
    if outfile:
        with open(outfile, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    return rows


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    extra = {"segment": float(sys.argv[3])} if len(sys.argv) == 4 else {}
    result = batch_rr_files(sys.argv[1], sys.argv[2], **extra)
    print(f"{len(result)} recordings written to {sys.argv[2]}")
