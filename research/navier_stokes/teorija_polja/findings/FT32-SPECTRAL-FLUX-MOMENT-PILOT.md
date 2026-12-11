# FT32 — dopuna: moment spektralnog toka i vremenska bilanca sitnih struktura

11.12.2026. Samostalan numerički pilot nakon FT31-J, dopuna postojećem FT32-SPATIAL-ENERGY-LIFECYCLE.md. Nije nova potvrda trećeg obrata. R³ UNKNOWN; nema promjena runtimea, rasporeda ili dokazne memorije.

## Egzaktni identitet
Za gladak neforsiran nestlačivi tok, E=||u||²/2, G=||grad u||², P=||Δu||², N=-P_Leray(u·∇u), I=<Au,N>, A=-Δ. Za fiksni radijalni rez |k|>K: H_K=||Q_K u||²/2, Π_K=<Q_K u,Q_K N>, D_K=ν||grad Q_K u||². H'_K=Π_K-D_K; D_K≥2νK²H_K. Vrijedi
H_K(t)≤exp(-2νK²(t-s))H_K(s)+∫_s^t exp(-2νK²(t-r))Π_K(r)dr.
To je uvjetna ograda sa stvarnim, potpisanim nelinearnim tokom, ne zatvorena predikcija. ∫_0^T H_K dt≤E(0)/(2νK²) za K>0; ∫_0^T Π_K dt=H_K(T)-H_K(0)+∫D_K≤E(0)-H_K(0). Pozitivni i povratni transfer zasebno nisu ograničeni tom posljednjom ogradom.
Fubinijev identitet (Fourier/Galerkin, ili glatki opadajući R³ kad su integrali apsolutno konvergentni):
I=2∫_0^∞ K Π_K dK, νP=2∫_0^∞ K D_K dK,
G'=4∫_0^∞ K(Π_K-D_K)dK.
Na periodičkoj mreži integral se računa egzaktno po diskretnim |k|² razinama. Globalni obrat G ne zahtijeva istodobni obrat svih repova. To je spektralni identitet, ne identifikacija materijalnih paketa ni nova globalna regularnost. Mala energija repa ne isključuje veliku enstrofiju.

## Novi pilot
Tri puna periodička dealiased Fourier-Galerkin RK4 proračuna u kutiji (2π)^3, volumenski prosjeci; ν=.003, T=2.2, uzorci svakih .025. Početak je FT31-J oblik, ali početni Fourierovi modovi odrezani na zajednički komponentni maksimum 9 pomoću Besselova razvoja: u_x=1.5 sin y, u_y=0, u_z=Σ_{(k,a,b)=(1,2,1.45),(3,2,.74),(4,8,.48),(7,.5,.68)} Σ_{m=-9}^{9} b J_m(a)cos(kx+my). Dodana solenoidalna perturbacija (sin z,sin x,sin y), skalirana na 1% relativne L2 norme. Strogi komponentni 2/3 rez tijekom dinamike. Rotacijski oblik N=P_K P_Leray(u×curl u). E0=1.397851866897829, G0=24.05483057828645.

|N|dt|E(T)|G(T)|I-νP(T)|
|---|---|---|---|---|
|32|.0125|1.261078511147553|19.786229678542828|2.0084562720603825|
|32|.00625|1.261078464859508|19.78622088141267|2.008457238071972|
|48|.00625|1.2505905900529388|21.759221631870325|-.15449014541496275|

N48, dt=.00625; trapezna integracija uzoraka:
|K|H(0)|H(T)|∫Π+|∫Π− (pozitivna magnituda)|∫D|zatvaranje H(T)-H(0)-∫Π+ +∫Π−+∫D|
|---|---|---|---|---|---|---|
|4|.177141260987023|.157852816636319|.126883616876481|.030645670016071|.115585070541319|5.867933e-5|
|8|.0194303824128665|.036314340889129|.105998257930269|.024895005262906|.064230813194176|1.151900e-5|
|12|~0|.0144477652489124|.0486782486284403|.0017835581341202|.0324415396186728|-5.385627e-6|

K12 na N48: približno 66.6% pozitivnog kumulativnog toka disipirano, 3.7% vraćeno, 29.7% ostalo; to nije praćenje označene energije. Na N32 dt=.00625, isti K12: ∫Π+=.0476351796275123, ∫Π−=.0355265856865489, ∫D=.0112656436376048, H(T)=.0008320594040185. Prostorna razlika velika; završni F ima različit predznak na 32 i 48. N64 do T2.2 nije dovršen zbog izvršnog ograničenja. Ne tvrditi konvergenciju niti univerzalni postotak.
Maksimalni trenutni defekt I vs integral toka preko svih rezova: 1.88e-14 u tri proračuna; najveći apsolutni defekt repne bilance 2.43e-16; globalni nelinearni energetski defekt ≤3.54e-16. To su algebraički floating-point identiteti, ne certificirana pogreška PDE rješenja.

## Reprodukcija
Iz FT31J/dns_j.py zadržati Fourier/projekciju/RK4, početni Besselov razvoj i parametre gore. Za rFFT s w=2 na unutarnjim z modovima i w=1 na krajnjim, definirati m_k=w Σ_i |û_i|²/N^6, tr_k=w Re Σ_i conj(û_i) N̂_i/N^6. H_K=Σ_{k²>K²}m_k/2, Π_K=Σ_{k²>K²}tr_k, D_K=νΣ_{k²>K²}k²m_k. Grupirati tr prema cijelobrojnom q=k² i izračunati kumulativni rep od najvećeg q do 1. Zbroj svih takvih repova jednak je Σ k²tr (moment spektralnog toka). Uzorci .025, trapezna integracija pozitivnog/negativnog dijela i D. Izvorni FT31-J puni DNS: https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48820922888. Ovaj pilot nije ponovno čitanje tih arhiva.
Sljedeće: finije mreže i originalni FT31-J checkpointi t=8.8–9.5, cijela krivulja K→Π_K-D_K, uz analizu rezolucijske stabilnosti i izravnu kontrolu visokog repa. Otvorena apriorna ograda visokofrekvencijskog ostatka ostaje otvorena.
