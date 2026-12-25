# Actual axial anisotropic pressure derivative audit

Original run 51824714784, N48 half-step baseline, artifact 17864917600; previous 78 field chord reconstruction 42863c72b8b5d1d4353af95f24b3ac80d81f85a6. Deterministic replay from native .4 checkpoint to .43 and .44; original field and pair hashes match. Terminal .5615 is native. Full unmasked projected u_t from padded Fourier convolution; p_t from Poisson source 2 u⊗u_t (full generated support, 6cut+2 pad). Spatial chord averages evaluated by analytic Fourier convolution/sinc, not finite differences. Numerical field evaluation, not time interval certification.

For axial line variable s=G11, mean m=-b, moving line mean derivative is avg(D_t f)+Cov(s,f). Therefore Var'(s)=4b Var−μ3−2Cov(s,K11)+2ν Cov(s,Δs). This follows from D_t s=−s²−K11+νΔs. The independent direct variance evaluation agrees within 1.8e−15. For h=g2−g3, (avg h²)'=−2b avg h²+3Cov(s,h²)−2avg h(K22−K33)+2ν avg hΔh; original exchange symmetry gives h=0 identically. All full values in JSON.

Let a=avg K⁰11, A=sqrt(avg|K⁰|²), c=a/A. Then a'=avg(K⁰11,t)+avg(u1∂1K⁰11)+Cov(s,K⁰11)=A'c+Ac'. A' follows from the entire traceless tensor norm derivative, including moving line covariance. Axis fixed, tensor diagonal with equal y,z components, hence rotation absent; c is signed spatial shape, not individual eigenframe rotation.

|t|a|a'_Euler|advection|covariance|a'|A|A'|A'c|Ac'|Var'|
|---|---|---|---|---|---|---|---|---|---|---|
|0.43000000|1.7539588|-25.210671|19.281262|3.2842111|-2.6451977|4.0852709|3.5142385|1.5087933|-4.1539911|-1.6057241|
|0.44000000|1.7268309|-26.227824|20.091882|3.3569686|-2.7789732|4.1197446|3.3750976|1.4147049|-4.1936781|-1.7332640|
|0.56150000|1.3215064|-37.820088|30.211619|3.9078104|-3.7006584|4.3825326|0.70932133|0.21388835|-3.9145467|-2.9281224|

The raw axial pressure mean weakens despite increasing RMS traceless pressure amplitude. Local positive and negative k=K⁰11 coexist throughout these spatial chords (sample ranges from roughly −7.64 to +3.92 at .43, −9.46 to +3.66 at .5615). Eulerian pressure response is negative; advection and line measure covariance partially compensate it. Actual pressure covariance also dominates positive variance production at these three times. Neither observation establishes universal sign or future crossover; full derivative audit covers three selected fields only. No dissipation allocation is changed.

Run: python verify_actual_axial_anisotropic_pressure_derivative.py --zip ORIGINAL_N48_HALF.zip --digest sha256:<original artifact SHA>. Archive SHA, native checkpoint SHA and replay field/pair SHA are checked. Related prior audit includes complete 78 field chord quantities and signed common/relative pressure work.