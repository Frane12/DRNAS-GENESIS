# Same-history t=.496 CFL handoff and signed pair-gradient balance
Both previous .496 accepted native hashes reproduced exactly by same deterministic replay; no new state. Halved primary dt .0005→.00025 and paired dt .00025→.000125; future actual CFL guard halves further without accepting rejected step. Current target1.0, adaptive before gate. No asserted positive physical time beyond .496 yet.
K=.5|δG|² and exact local material rate -δG:δ(G²+∇²p)+νδG:δΔG. Common center squared gradient loss ν Σ_j |δ∂jG|² and diffusion νΔXK=νδG:δΔG+loss; true visc contribution=diffusion−loss, not additional dissipation. Full unaliased Poisson pressure Hessian evaluated at actual pair points on padded Fourier grid. For the supported axis reflection symmetries G diagonal on axis, hence δΩ=0 there; common derivatives of skew may still be nonzero. No inference about their split from scalar sum.
t, K, nonlinear, pressure, true visc, gradient loss, K′:
0.1, 12.799469023751843, 32.207270266777265, -26.347293412893027, -0.07356541320727066, 0.011126022023753058, 5.786411440676967
0.2, 13.339945479820214, 39.20417819030287, -34.517953505517, -0.10149649975446284, 0.011638072904435548, 4.584728185031407
0.2465, 13.52220509837387, 42.333729399047385, -39.171042115336505, -0.118959504233645, 0.012994028284438599, 3.0437277794772357
0.3, 13.618266845287563, 45.57150142555268, -45.0468780185276, -0.1429599754510478, 0.015255678286743408, 0.3816634315740344
0.3, 13.618266845287563, 45.57150142555268, -45.0468780185276, -0.1429599754510478, 0.015255678286743408, 0.3816634315740344
0.3775, 13.449983112663672, 48.9546378730441, -53.788222481808724, -0.1872324888344866, 0.01919444982014235, -5.020817097599111
0.4, 13.316889680990307, 49.522559093713745, -56.14710575168648, -0.20225454147123045, 0.020321262439953924, -6.826801199443967
0.4495, 12.879330689730866, 49.977907823833306, -60.655812788066314, -0.23964697127756085, 0.022433151052909883, -10.917551935510568
0.496, 12.285339142392289, 49.32701219786192, -63.62278609352385, -0.2788566871722402, 0.023723637098928798, -14.574630582834171
Observed K begins declining while S and global H continue rising: at .3 K′+.38166, .3775 K′−5.02082, .4495 K′−10.91755, .496 K′−14.57463. Source grows .3→.4495, pressure grows more negative, plus strengthening visc response. This is local material mechanism, not universal gradient monotonicity or proof. No native full binary export (read-only), hashes and replay archived.
