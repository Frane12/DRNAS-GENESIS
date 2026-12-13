# VISCOUS-RICCATI01 — viskozni sat, spektralni kvadrat i uvjet nastavka
13.12.2026. Egzaktni identiteti uz glatkoću, osam novih periodičkih Fourier-Galerkin pokusa. Opća regularnost R³ OPEN. Nastavak SPECTRAL-RENEWAL01, ne prepisuje paralelne EXIT nalaze.

## Izvod
Neforsirani nestlačivi NS, ν>0, periodički ili na R³ uz dovoljan pad. U=||u||², G=||ω||², Q=||∇ω||², M=||Δω||², P=∫ω·Sω. A=−Δ, N=L(u×ω), J=<A²u,N>. U'=-2νG, G'=2P-2νQ, Q'=2J−2νM. R=P/(νQ), dτ=νQ/G dt. Za nenulto polje R_τ=G/(ν²Q²)(P'−P Q'/Q).

P'=T+L_p+V, gdje T=∫|Sω|², L_p=−∫ω·Hess(p)ω, V=ν∫[2 Sω·Δω+ω·(ΔS)ω]. Dokaz: materijalne jednadžbe D_tω=Sω+νΔω, D_tS=−S²−Ω²−Hess p+νΔS, Ωω=0; integral advekcije nestaje. Galerkin: dodati derivaciju P u smjeru negativnog odbačenog solenoidalnog nelinearnog polja.

Za m=G/U, v=Q/U−m²>0 i centralni moment μ3, J=cP+Jperp, c=2m+μ3/v=(UM−GQ)/(UQ−G²). Cauchy–Schwarz GM≥Q² daje cG/Q−1=U(GM−Q²)/(Q(UQ−G²))≥0. T≥P²/G. Dakle usklađeni spektralni doprinos je −2R² cG/Q≤−2R². Ako je v=0, Au=mu, pa P=J=0 zbog <u,N>=0; izraz s c tretira se zasebno kao nula. Na R³ nenulto L² polje ne može biti poduprto samo na jednoj sferi Fourierovih valnih brojeva.

Neka f=G/(ν²Q²), F=f[T−P²/G+L_p+V+2νPM/Q−2P Jperp/Q]−2R²(cG/Q−1). Tada R_τ=−R²+F egzaktno, ili R_τ≤−R²+F0 gdje F0 izostavlja zadnji nepozitivan član. F nije apriorno kontroliran; samo definiranje F=R_τ+R² ne dokazuje novu regularnost. F izražen fizičkim i spektralnim kanalima omogućuje zaseban test.

Neka z=(R−1)_+. A.e. z_τ≤(F−1)_+−2z. Integracijom 2∫z dτ≤z(0)+∫(F−1)_+dτ (može se koristiti F0 umjesto F). Kako (log G)_τ=2(R−1), slijedi G≤G0 exp(z(0)+∫(F−1)_+dτ). Ako je integral uniformno konačan do potencijalnog maksimalnog vremena, H¹ kriterij nastavka daje regularnost. Uvjet je otvoren, ne pretpostaviti njegovu valjanost iz DNS. Na granici R=1 koristi se a.e. derivacija pozitivnog dijela.

## Numerika
Puna nelinearna periodička NS, [0,2π]^3, prostorno usrednjeni L², inicijalni RMS=1, stroga 2/3 maska, RK4. Neovisna tangentna derivacija P', prostorna rekonstrukcija na 2N za materijalni izvod i Galerkinovu korekciju. Osam putanja, 56 uzoraka. TG ν=.02 T=.4 N=24/32/48 dt=.01 i N32 dt=.005; TG ν=.08 T=1.4 N32/48 dt=.02; random seed17 ν=.02 T=.2 N24/32 dt=.005. Maks. normalizirani Pdot defekt 9.4271e−16, Rtau 8.5558e−16, J 4.3578e−16; aps. energetski 2.2204e−16. TG ν=.02 t=.4 N48 R=2.2631121782, Rtau=51.1131880549, F=56.2348647860, spektralni rep Q=9.23435e−9. Doprinosi Rtau: 53.0630780237, 39.9025034472, −4.4968806058, −39.6148700413, 2.2593572956, Galerkin −6.45074e−8 (istezanje, tlak, viskoznost, usklađeni, ortogonalni, odrezivanje). N32 dt=.01 Rtau=51.1131424735, dt=.005 51.1131423892. TG ν=.08 N48 t=1.4 R=.4836833985, Rtau=−.4317829545, F=−.1978333245. N32 Rtau=−.4318383395. Random seed17 na t=.2 Rtau N24=4.9542870961, N32=5.5377863433: prostorna konvergencija nije dovoljna. Sve su to diskretni identiteti i kratki numerički rezultati, ne intervalni certifikat, ne R³ DNS. Native Core nije izvršen.

Sljedeće: F i F0 mjeriti na prostorno i vremenski konvergiranim putanjama s velikim R; tražiti apriornu ogradu viška izvora (F−1)+ u viskoznom vremenu, uključiti rezidual i geometrijsku kontrolu tlaka. F može biti velik, nema univerzalnog trenutačnog praga. Kod i JSON u lokalnom reprodukcijskom paketu; nisu preneseni ovim commitom. Nema prijema općeg teorema.