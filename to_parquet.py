#!/usr/bin/env python3
# NOTE: pyarrow is pip-installed into the container `bioinfo` env (first on PATH),
# so `python3` resolves to an interpreter that has both pandas and pyarrow.

import pandas as pd
import sys

if len(sys.argv) != 3:
    print("Usage: python to_parquet.py <input_csv> <output_parquet>")
    sys.exit(1)

input_csv = sys.argv[1]
output_parquet = sys.argv[2]

df = pd.read_csv(input_csv, sep="\t", header=None, names=["transcript", "insert_size"])
df.to_parquet(output_parquet, index=False)

