# DRNAS native CORE migration / Phase 1
Python remains orchestration, input compilation, and independently checked NHC verification.
The existing SAT and YM native C++ components retain their contracts. This change starts moving the exact NS computational kernels, not the entire solver. 
- Build: `cmake -S native_core -B build/native && cmake --build build/native --parallel`
- Test: `python migration/check_native_fourier.py build/native/drnas_fourier`
- Adapter accepts exact Fourier terms (wave vector, decay rate, polynomial degree, phase, rational vector). No floating-point arithmetic or unbounded symbolic evaluation. Unsupported operations fail explicitly.
- C++ initially runs in comparison mode; registered Python NHC is the authority. Do not treat parity tests as a proof of all inputs.
- Next: exact envelopes, outward rational bounds, time-ordered/local bootstrap, certificate serialization; then native SAT/GENESIS/YM adapter registry and unified C++ scheduler. Move one operation at a time with independent verifier, tamper tests, fuzzing and performance regression. No automatic fallback concealed from researchers.
