# FIELD-PAIR-RENEWAL reproduction
Python with NumPy and SciPy. From this directory run:
```sh
python renewal_test.py 32 .025 .03 random 4
python renewal_test.py 32 .0125 .03 random 4
python renewal_test.py 48 .025 .03 random 4
python renewal_test.py 32 .025 .03 tg 4
python renewal_test.py 48 .025 .03 tg 4
python audit.py
```
Each NPZ contains 81 times, 288 pairs, e, q, separation, strain rate, budget terms and global diagnostics. Audit writes JSON summaries and individual renewal and peak records. B columns 0–9 are the previous FIELD-PAIR-DEFORMATION terms; 10–13 are integrals of P/e, V/e, −2σ, |2σ|. C₊=(B13+B12)/2. Zero-based pair indices. Endpoint identities are exact for positive e; integrated terms are numerical approximations.
Original local bundle DRNAS_pair_renewal_T4.zip SHA256 bb3c7215c8689d516a013ac7b6b4043bba7c5ba7bb5c604be6803d1e47623d0e. Raw NPZ remain in local archive; repository contains reproducible scripts and report, not the 27 MB binary archive.
Original run hashes:
```
d8858024a96e355e30b02dc144b8ad5a3f31ef71d2b847ba3f37549a0575e234  renewal_test.py
a2499da128fcd18aefcb997093d57e49a0dfb983bad0694968899d87f968366c  audit.py
4629000da2ae741126658f13a4f100aeda193d7329a5f08bbf12234637c95566  renewal_random_32_0.01250_0.030.npz
26d8635c923c7398fbfdcd1e26a50072f88da3fa5fdf0daeb45bc3784e960e7f  renewal_random_32_0.02500_0.030.npz
73f08b6ee9b7a48219dd9d5359bca9dd837a4b211fdcff327588a64d25707e0e  renewal_random_48_0.02500_0.030.npz
f785964f754678f48956d33d09fa2fad4fa1c8aac1dc8a7d7a941cea10fe3766  renewal_tg_32_0.02500_0.030.npz
c438a1c1f3e908f517b7056fb2325dfe51fea9b3a98ff4f49b52ed5185ea6226  renewal_tg_48_0.02500_0.030.npz
```
Hashes identify original files; bitwise reproducibility across environments is not promised. See [derivation, numbers and limitations](../../findings/FIELD-PAIR-RENEWAL.md).
