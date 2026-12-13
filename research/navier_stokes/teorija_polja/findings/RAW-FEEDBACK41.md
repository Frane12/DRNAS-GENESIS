# RAW-FEEDBACK41 — iscrpljivanje donora i normalizirana povratna sprega
13.12.2026. Nastavak RAW-FEEDBACK39/40. Glatki neforsirani nestlačivi NS, fiksni K,Q,H. R³ opća regularnost OPEN.

## Egzaktni identiteti
U oznakama FEEDBACK40 b0=P_>=Q u, c=P_<H b0, L=(15/16−V)P_>=Q, g=N(b0)−N(c), f=N(u)−g+νΔu. Postavi a=√L u, b=√L g, F=√L f, A=||a||²/2, J=J_H=−<a,b>, d=ν(R_h+R_z)≥0, P=J−d. Puni PDE daje a'=b+F, pa
A'=I−J, I=<a,F>; P=I−d−A'.
I je potpisani rad ostalih kanala uključujući viskoznost, ne vanjska sila. A je filtrirana spektralna kvadratna veličina, ne materijalni vrtlog. Na [s,t]:
∫ P=A(s)−A(t)+∫(I−d).
Za w(r)=exp(−λ(t−r)), ∫wP=w(s)A(s)−A(t)+∫w(I−d+λA). Ne oduzimati viskoznost dvaput.
Ako I≤d tijekom pozitivnog izleta, ∫P≤A(s), a ukupno vrijeme s P≥p0>0 ≤ A(s)/p0 unutar izleta. Ako I−d≤−η<0 kroz izlet, A'<−η i trajanje ≤A(s)/η, dok premise i glatka egzistencija vrijede. Sam I≤d ne jamči konačan obrat.

Za A>0 postavi r=||a||, n=a/r, q=J/r=−<n,b>, b_perp=b+q n. Egzaktno:
G²=||b||²=q²+||b_perp||²=J²/(2A)+||b_perp||²;
r'=−q+<n,F>;
q'=−(||b_perp||²+<b_perp,F>)/r−<n,b'>;
J'=r'q+r q', P'=J'−d'.
Slijedi diferenciranjem n'=(b_perp+F−<n,F>n)/r. Paralelni kanal opisuje amplitudu zalihe; q' obuhvaća i promjenu smjera i intenziteta sprege, nije čista kutna derivacija. Nijedan kvadrat nije dodatna disipacija ukupne energije. Kod A=0, J=0 i P≤0, ne dijeliti. b' koristi puni tangentni N(b0)−N(c) iz stvarnog u' s Lerayem.
Ako R_*≤(1−κ)G², 0<κ≤1, d≥d0>0, I≤J kroz pozitivan izlet, tada A≤A(s), Cauchy daje P'≤−κ(P+d0)²/(2A(s)). Uvjetno trajanje izleta ≤ (2A(s)/κ)(1/d0−1/(P(s)+d0)), umjesto E0 u FEEDBACK40. Sve premise moraju biti dokazane kroz cijeli interval. Dimenzije R³: A L_phys^5/T², J,I,d L_phys^5/T³, G² i P' L_phys^5/T⁴, r L_phys^(5/2)/T, q L_phys^(5/2)/T². Periodički prosjek ne prenosi brojčane konstante na R³.

## Stvarne provjere
Lokalni izvor FEEDBACK40, svih 10 SHA256SUMS provjera PASS. Puni periodički Fourier–Galerkin RK4, rotacijski Leray RHS, strict 3|k_i|<N, K2,H7.2,Q.5, ρ=1/16, T³ 2π, normaliziran prostorni prosjek. Dvije ponovne integracije izvornog SCHUR35 podatka A=1 na N48/64, ν=.001, dt=.001, T=.04, radi novih dijagnostika. Nova početna obitelj: 30 determinističkih kosinusnih modova, seed4137, tri radijalna pojasa (3,6,10), slučajne transverzalne jedinične polarizacije i faze, E0=1, nulta sredina, isti modalni recept na svim mrežama. ν=1e-6, T=.02, N32/48/64 dt=.001, N48 dt=.0005, te N32 obrat predznaka cijelog polja. 7 integracija, 29 povezanih snimaka. N32 početna potpora stane, ali svi generirani tangentni modovi ne stanu. Nema intervalnog certifikata punog PDE.

Izvorni N64 t=0: A=.26875,J=13.75,P=11.0290234375,G²=354.4921875, paralelni udio=.9922480620. Pri t=.0305 A=.01331047324934,J=2.7219696173,P=.01188073479416,d=2.71008888246,G²=330.3270505368; paralelni udio=.8425562691; r'q=−293.3028424102, r q'=−56.1530782004, P'=−349.1310789214. Zaliha pala 95.0473%, amplitudni doprinos 84.0094% negativne neto derivacije. Na svim snimkama s P>0 I≤0 i d≥2.7. Samo ilustrativni uvjetni bound ako premise trajno vrijede: A(0)/2.7=.0995370370, ne certificirano vrijeme obrata. N64 t=.04 P=−3.29092705629,A=.002612151906. Ponovno potvrđen uzorkovani obrat (.0305,.031).
Nasumični N64: P=.00497289842054,.00623761605531,.00749672177714 na t=0,.01,.02. A pada .110047%, P raste 50.7516%. Paralelni udio=.0021727384 -> .0048180339; pri .02 R_*/G²=4.18539610, P'=.12525299>0. Iscrpljivanje zalihe ne jamči pad P. Ne tvrditi opću realizaciju na neodrezanom PDE-u. Obrnuto N32 polje ima negativni P koji raste.
Max matched |ΔP|: base N48→64 1.41621e−6; random N32→48 .0002872554; random N48→64 2.19754e−6; random N48 dt/2 5.59266e−14. Za P' posljednje dvije random usporedbe .000325966 i 1.02260e−12. Međudiskretizacijske razlike, ne rigorozne PDE ograde. Maks. algebraički J' split 1.13687e−13, donor balance 3.55271e−15, square split 1.98952e−13, relativni uzorkovani energy ledger 8.40866e−11. Identiteti dijele isti RHS, ne neovisni forecast.

## Provenance i reprodukcija
Pregledan stvarni main HEAD 9c5ad840b30998b790c40c6cdcb2f995c89ea70d i FEEDBACK40 blob bc5106825e9262e903ea428cc87fb5a27c548161. Novi lokalni paket DRNAS_RAW_FEEDBACK41_reprodukcija.zip uključuje FINDING.md, feedback40.py, feedback41.py, 7 JSON-a, logove i SHA256SUMS; CRC i manifest PASS. feedback41.py SHA256 fea53dfb8cb7a0c23839d7dff0f897f7b0820be1df51e6b51742cb2a4e925917. Python/NumPy/SciPy. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python feedback41.py 48 .001 .04 .001; isto s 64. Random: 32/48/64 .001 .02 .000001 random; 48 .0005 .02 .000001 random; 32 .001 .02 .000001 random_flip. Paket ostaje lokalni, nije binarno učitan. Ciljani nastavak, ne potpuni audit svih povijesnih grana; nema native dispatcha, novog PDF-a ili promjene rasporeda. Sljedeće: dokaziva kumulativna ograda I−d kroz sve obnove, bez pretpostavke I≤d; odvojiti ovaj visokoblokovni funkcional od punog P_K u RAW32/COMPOSITE52. R³ OPEN.
