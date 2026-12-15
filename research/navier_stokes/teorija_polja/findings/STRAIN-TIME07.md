# STRAIN-TIME07 — vremenska bilanca polarizacije (6.25R, prethodno lokalno)
15.12.2026. | EGZAKTNO: izvod; UVJETNA memorija; T³ numerički pilot. R³ OPEN. Polazište STRAIN-POLAR06 na 2ae4d1f264c8ad3110e77efdbd6e4703ce40bc6e.

Na fiksnom konačnom pojasu m≤|ξ|<R glatkog neforsiranog solenoidalnog R³, ν>0, neka s označava pet kompleksnih koordinata deformacije u realnoj ortonormiranoj Frobeniusovoj bazi simetričnih traceless matrica; n je deformacija punog N(u), x=|ξ|², s'=n−νxs. Uz dμ=(2π)^(-3/2)dξ, a=|s|, z=s/a, H=Re(zz*), g=Re(z*n), B=∫a dμ, C=∫aH dμ, tr C=B. Na a>0: a'=g−νxa; (aH)'=Re(nz*+zn*)−gH−νxaH. Na nulama a.e. derivacija nula, desni izvod rođenja uključuje |n|, Re(nn*)/|n|. Za fiksni konačni pojas integrali su lokalno AC, ne pretpostavljati uniformni R→∞.

B>0, q=λmax(C)/B∈[1/5,1], D=B√q, b realni jedinični maksimalni svojstveni vektor, h=|bᵀz|², ∫ah=qB. U a.e. diferencijabilnosti:

q' = ∫[2 Re((bᵀz)* bᵀn)−(h+q)g−νxa(h−q)]dμ/B.

Čista viskoznost je −ν Cov_{a/B}(x,h); oba predznaka. Višestruka λ: desna derivacija maksimum kvadratne forme C' po top prostoru kada C ima desni izvod. 

D' = ∫ Re{[2b(bᵀz)+(q−h)z]* n}/(2√q)dμ − ν/(2√q)∫xa(q+h)dμ.

Norma linearnog koeficijenta kvadrat [q²+2qh−3h²+4h]/(4q)≤(q+1+1/q)/3≤31/15, viskozni gubitak≥νm²D. Dakle D'+νm²D≤√(31/15)∫|n|dμ a.e. i eksponencijalna memorija integrirajućim faktorom. D je lokalno AC (homogena Lipschitz matrica aH i q≥1/5); na B=0 D=0 a.e. Nije zatvorena visoka memorija, jer n ovisi o punom polju.

Egzaktni T³ posmik u=(A exp(−9νt)cos(3y),0,H0 exp(−36νt)cos(6y)); konvekcija nula, konstantni tlak; ortogonalne polarizacije, p=3A exp(−9νt)/(3A exp(−9νt)+6H0 exp(−36νt)), q=max(p,1−p), p'=27νp(1−p). ν=.04, A=1,H0=.2 daje q(0)=.714286→q(2)=.955904, D 2.509980→1.056105. Drugi izbor A=.4,H0=1: pad pa rast q. To su periodički posmici, nisu konačnoenergijski R³ primjeri.

Raniji lokalni izvršeni panel: 10000 Fraction kontrola, 6 punih kratkih T³ Galerkin RK4 evolucija (seed707/708, ν=.029/.008, N24/32, dt=.005/.0025, T=.02), 36 trenutnih dijagnostika i 8 posmičnih kontrola. 36/36 višemodalnih qdot<0, ali egzaktni protuprimjer odbacuje univerzalni pad. Max operator/identitetski defekt 1.7763568394002505e−14; max afini desni fd D 1.8863515354183846e−6, q 4.905879114502909e−6; max |D'_nl|/cap=.4290910983. Prag amplitude 1e−13 max(1,max a) u dijagnostici, uključeni desni izvodi rođenja. Nije intervalni dokaz. Izvor lokalni check07.py SHA256 9e9725584dda0fe23c09b16ca83753bd009619c4a7ce953b7b8865befd8b88cd; result.json SHA256 05f96cadf3e5ab64c21b4963a89e6d2c93d13c70b3a55300a42892b884d492c5; ZIP SHA256 7d2d5c89b70bb7ccbdf46931df5cf1de3c8fbbb929c4d4d38fa5fe904efae375, CRC provjeren. Cjeloviti 6.25R SHA256 65dadd7f1a1889ccdae9cbdb15073da7692ac486b1b08d9f4330e758815f051e, 1309 str., 494 oznake, 7 priloga. Lokalni standalone addendum ima dva binarna oblika: ZIP 55145 B hash a7b7c52cd27f19b497097cd2b3e4770233a652b138f1d32f7c30b0e79dd0156b, priložena samostalna datoteka 80118 B hash 009bfa6f6d0dedd9ca2810ba1d9a451f8da80d7ff0b2a65dbb3c29e28c836394. Obje stranice render-pixel identične ZIP-u i kumulativnom PDF-u. Ne tvrdi se identičnost bajtova. Ovaj tekst integrira izvod; binarni paket i kod STRAIN-TIME07 ostaju lokalno. Dalje: puni nelinearni izvor i kritična stres-akcija; R³ OPEN.
