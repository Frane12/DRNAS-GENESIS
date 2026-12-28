# Reproduction and checks

Use this directory in a checkout of the repository. Tested with Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0, with Matplotlib 3.10.8 for the optional plot, four virtual CPU cores and 16 GiB. Work in a clean copy if retaining prior JSON files. No credentials or cloud jobs are needed. The archive replay requires public release downloads or three already verified ZIP files. Output is written in this directory.

## Fast readback

```sh
export OPENBLAS_NUM_THREADS=1
python verify.py
python summarize.py
```

[summary.json](summary.json) contains the results of the two ensemble searches, time integrals, price comparisons, prefix summaries and exit information. `summarize.py` reads all run JSONs here. Keep unrelated JSON outside this folder. All signed totals use trapezoids. Simpson estimates of R use the same nodes. Quadrature on a few samples should be treated as exploratory.

## Recompute

```sh
export OPENBLAS_NUM_THREADS=1
python periodic.py --count 1000 --jobs 2
python refine.py
python compare.py
python extend.py 96 .01
python extend.py 96 .005
python extend.py 128 .01
python extend.py 128 .005
python audit.py
python renewal.py
python repeat_control.py
python perturb.py
python pad_control.py
python plot.py
python accepted.py /workspace/scratch
python verify.py
python summarize.py
```

`refine.py` resumes by skipping existing `run_*.json` files. For a full recomputation use an output copy without those files. `accepted.py` caches the three public archives in its argument directory as `N320-primary.zip`, `N320-half.zip` and `N352-spatial.zip` and verifies pinned digests before loading. The sparse Fourier tables and original material diagnostic are imported or read from the parent directory. The programs do not change the pinned sources. Higher resolutions take several minutes per continuation on this machine.

## Reading the checks

* `audit.py` uses a full-complex conservative solver on a spatially shifted grid for an independent realization of seed 290. It also compares full-matrix and factored calculations at identical nodes. Rates and signed costs use absolute errors. Prices use relative errors.
* `verify.py` checks the material strong and divergence formulas against differentiation of the quadratic product, the entropy tangent, shear at G zero, incomplete cycle boundaries, a varying kinetic weight and the moving-level entropy derivative with both signs of threshold velocity. It checks the accepted samples against the archived G values.
* `summarize.py` compares the total against the unmasked source at each node, verifies the full price bound and the common total across thresholds, and checks trajectory cutoff decisions. The two ensemble CSVs include the signed cost and full upper cost on each retained prefix. A rejected prefix is excluded from horizon rankings. `renewal.csv` covers the longer search. Padded JSONs store point samples without integrating across different grids.
* All field evolutions in the exploratory ensemble use the actual unforced quadratic Galerkin equation. The adaptive and threshold calculations postprocess the same solution. Viscosity is 0.001 there. The archived runs keep their original viscosity of 1e−8 and stored times. The independent random ensemble does not establish a reproduction of the missing seed-35 input.
