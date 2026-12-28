# Reproduction guide

Run in this directory of a repository checkout. Tested on Linux x86-64 with Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8, GNU C++17 and the double FFTW3 runtime. Use normal Python with assertions enabled. Keep the parent diagnostic modules and their archived JSON inputs. Use a disposable checkout to regenerate results because the generators write files here.

## Read back the shipped evidence

```sh
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python reduce235.py
python verify.py
python plot.py
```

[report.json](report.json) records the horizon integrals and both rankings, including tied maxima. The fields `R`, `joint`, `cost`, `signed_cost` and `total` are Simpson integrals. The stored per-time `split.rate` is the parent joint rate. Page 235 uses `flux - split.low - 0.75*ang`, equivalently `split.rate + split.mid`. The trapezoid check uses the same nodes as Simpson. Continuations join panels on 0.02 and 0.1 with spacings 0.0025, 0.02 and 0.05. An extra saved 0.05 measurement stays in the raw files and is excluded from those panels. At an odd number of subintervals SciPy's Simpson implementation uses a final correction. Durations use linear interpolation and only a sampled intervening nonpositive rate counts as separation. `regenerated` excludes the first positive episode.

## Fresh run

Use an empty cache outside the checkout. The command below creates one in the current user's working area. Set ZIP to the path of the original supplied archive. The replay script checks the exact ZIP digest before running the three reviewed scripts in a fresh directory. It compares all nine archived summary entries for seed 35. Exact byte equality may depend on the numerical libraries and host. No attachment is required for the independent sweep or stored-evidence checks.

```sh
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
base=$(mktemp -d "/workspace/scratch/seed35.XXXXXXXX")
python replay.py "$ZIP" "$base/verified"
g++ -O3 -march=native -std=c++17 -shared -fPIC advance.cpp -o "$base/advance.so" -l:libfftw3.so.3
g++ -O3 -march=native -std=c++17 -shared -fPIC sample.cpp -o "$base/sample.so" -l:libfftw3.so.3
python experiment.py
python fast.py "$base" screen
python followup.py "$base"
for half in 0 1
do
    python evolve.py "$base" "$half"
    python measure.py "$base" "$half"
    python fast.py "$base" 96 128 "$half"
    python fast.py "$base" 128 180 "$half"
done
python controls.py "$base"
python moving.py "$base"
python reduce235.py
python verify.py "$base"
python plot.py
```

For `moving.py` put the three [public release archives](../../NEMESIS_REFINED_FIRST_DOUBLING_PUBLIC_RELEASE.md) in the cache under the names `N320-primary.zip`, `N320-half.zip` and `N352-spatial.zip` before running that command. The parent script `../accepted.py` can download them if needed. That script also recomputes the parent archived JSON, so run it from its own directory in a disposable checkout. The moving diagnostic uses the stored Z tangents in `../../nemesis_common_pressure_first_record.json`. It matches each SHA and time against the old state and low price.

The short and large runs share the compact Fourier kernel in `advance.cpp`. The high-grid and N24 search backend in `sample.cpp` uses FFTW and the low-grid backend in `measure.py` uses independent NumPy contractions and SciPy transforms. `verify.py "$base"` compares the kernels on four inputs at three sampled times including t = 0. The independent solver in `controls.py` uses the full-complex conservative form for N36 and a separately shifted quadrature for the N48 half-step states. The derivative vanishes in a coordinate at its Nyquist index. Longitudinal projection vanishes at zero and the Leray projection there is identity.

The local computations used four virtual CPU cores and 16 GiB RAM. Large FFT and clipping diagnostics take minutes. Run the above sequentially to limit peak memory. No simulation results are inferred beyond the first failing spectral tail step.
