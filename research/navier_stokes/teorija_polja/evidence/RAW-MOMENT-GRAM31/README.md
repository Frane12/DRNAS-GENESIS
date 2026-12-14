# Reproduction
Install NumPy and SciPy. Parent solvers are referenced unchanged from DEFECT30 and FORCE27.
```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check31.py
python -c 'from check31 import exact; import json; open("exact.json","w").write(json.dumps(exact(),indent=2))'
python audit31.py
```
All 12 case summaries and all analytic findings, including negative controls, are committed. The full local per-checkpoint files and logs are in DRNAS_RAW_MOMENT_GRAM31_reprodukcija.zip (SHA256 3a41a12545acefd445458c7fc5ad7fbf5a20c2e2194a29af0cfff90c51c6f90c); the binary archive is not claimed to be uploaded to the repository. This archive was generated from actual local executions, not a native CORE dispatch. Reproduction generates part0.json through part11.json and recomputes the summary. R³ OPEN.
