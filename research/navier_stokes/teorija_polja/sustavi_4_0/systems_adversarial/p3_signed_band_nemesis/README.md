# NEMESIS — potpisani p3 saldo, promjena pojasa i neovisna reprodukcija ZIP-a

31.12.2026. **NUMERIČKI**, ne dokaz regularnosti na ℝ³ niti verifikacija kontinuuma za singularni put. ¾D₃ netaknuto.

## Provjera isporučenog ZIP-a

Neovisno preuzeta i pregledana datoteka DRNAS_p3_potpisani_rad_provjere.zip (19.570 bytes, SHA-256 ca2d3312a56bb0fb38c509c0f749056210e1c76a73ad4b4018e024869df93f65). Četiri datoteke: provjera.py, rezultati.txt, TEX, README. Čista CRC provjera. Pregledan izvorni Python (samo stdlib, bez mrežnih ili zapisnih radnji), izvršen u memoriji iz ZIP-a bez optimizacije. SHA256 provjera.py: 851f148cc75b99eb499bb43bb3dada3827d505a8753f8bc4b9915d52c154f1ac. Izlazni kod 0, stdout **identičan** isporučenom rezultati.txt do završnih whitespaceova. Svi racionalni intervali, 36 kvadratnih provjera, Gaussovi primjeri, 1008 rotiranih/rank-drop malog spektra, komutatori i identitet zona PASS. Ovo su algebarske provjere, ne PDE dokaz. Izvorni ZIP ovdje se ne redistribuira.

## Egzaktan saldo

Na fiksnom pojasu \(P\), \(V=P U\) za stvarno puno polje U, \(\Pi\) Lerayeva projekcija, \(c(U)=(U\cdot\nabla)U\). Iz pune jednadžbe
\[
 V_t-\nu\Delta V+\Pi c(V)
= \underbrace{(I-P)\Pi c(V)}_{r_{\rm self}}
+\underbrace{P\Pi[c(V)-c(U)]}_{r_{\rm cross}} .
\]
U desnoj strani čuvamo potpisane radove \(S=\langle |V|V,r_{\rm self}\rangle\) i \(C=\langle |V|V,r_{\rm cross}\rangle\). Prvi nije nula samo zato što je \(V\) u pojasu: sonda \(|V|V\) nije band-limited. Drugi je stvarni zajednički utjecaj izvana. U torusnim prostornim srednjacima,
\[
 L_3(V)' +\nu D(V)=J_3(V)+S+C.
\]
Kod promjene P na t_s, mora se dodati skok \(L_3(P_{\rm new}U(t_s))-L_3(P_{\rm old}U(t_s))\) na desnu stranu integriranog salda. To nije tlak, niti dodatna disipacija.

## Neovisni periodički test

\(\nu=.02\), \(\mathbb T^3\) period 2π, h=2.2 exp(-νt)(sin y,sin x) i treća komponenta θ, nezavisna od treće koordinate. Ovo je stvarno 2D3C podklasa punih neforsiranih 3DNS: h je točno vodoravno heat rješenje s kanonskim punim tlakom b=−(2.2 exp(-νt))²(sin x cos y,sin y cos x,0). θ slijedi točnu linearnu advekcijsko-difuzijsku jednadžbu uz isti h; nema odvojene autonomne simulacije pojasa.
Početna θ=1.2cos x+1.6cos y−1.7cos(x+y)+.85cos(2x−y)−.55cos(3x+2y)+.6cos(4x−y).
Fourier Galerkin u vremenu RK4; svako generirano polje je legalno glatko solenoidalno periodičko polje (kontrola je na stvarnom PDE RHS tog polja). Pojasevi leže daleko ispod simulacijskog reza N, svi produkti potrebni za pojasni rad uključeni. Prostorne sredine na M² uniformnoj kvadraturi bez alias rezanja sonde. Vremenski Simpson. 

Pokretanje: `OPENBLAS_NUM_THREADS=1 python3 reproduce.py > reproduced.json` (Python 3, NumPy, SciPy). Vrijednosti svih mreža u results.json. U JSON-u negativni donji cutoff znači uključivanje nultog moda; ono ne utječe na ove mean-zero podatke.

### Fini rezultat, N=24, dt=.00125, M=256, Simpson Δt=.0125, cijeli [0,1]

| pojas | ΔL3 | ∫J3 | ν∫D | ∫self | ∫cross | rezidual |
|---|---:|---:|---:|---:|---:|---:|
| [0,1.05] | -1.78934713 | 0 | .26315430 | 0 | -1.52619275 | -7.73e-8 |
| (.8,2.2] | -3.46689174 | .21064680 | .55143197 | -.34395794 | -2.78214877 | +1.46e-7 |
| (1.01,3.8] | -.09586354 | 0 | .60451999 | 0 | +.50865665 | -2.09e-7 |
| [0,4.2] | -2.85597410 | .10944738 | 1.27983180 | -.27086345 | -1.41472684 | +6.12e-7 |

Najveći apsolutni integrirani rezidual (fiksni pojasevi) N12 M64 dt=.005 quad .05: 1.73e−4; N16 M128 dt=.0025 quad .025: 9.98e−6; N24 M256: 6.13e−7. Maksimalni trenutačni rezidual fine gradientne disipacije ~2.80e−5 u čistom skalarnom pojasu (nule \(|V|\), sporija prostorna kvadratura). Laplace oblik \(-\langle |V|V,\Delta V\rangle\) dodatno se provjerava u JSON-u; to nije dokaz konvergencije prema kontinuumu.

**OPOVRGNUTO kao opće pointwise pravilo:** transfer nije fiksnog predznaka. Cross [0,1.05] −7.5565 do +2.2562; (.8,2.2] cross −4.7870 do +.8029, self −.8478 do +.00476. Pri t=0 u (.8,2.2] self −.78552116 i cross +.80290415 skoro se ponište. Izostavljanje samo jednog člana dalo bi pogrešan znak salda. Smjerovi nisu univerzalna kočnica.

### Promjena pojasa

U t=.5 na istom punom polju udvostruči oba cutoffa. N24 rezultat:

| stari pojas | skok L3 | rezidual bez skoka | rezidual s uključenim skokom | rezidual uz Laplace disipaciju |
|---|---:|---:|---:|---:|
| [0,1.05] | +3.18428535 | +3.18428529 | -6.28e-8 | -6.21e-8 |
| (.8,2.2] | -6.21195146 | -6.21195326 | -1.80e-6 | +1.04e-7 |
| (1.01,3.8] | -2.32075491 | -2.32077707 | -2.22e-5 | -4.22e-8 |
| [0,4.2] | +.44957911 | +.44958007 | +9.60e-7 | +9.60e-7 |

Čisti skalarni moving-pojas gradientni rezidual nije monotono konvergirao na svim mrežama, ostaje REFINE. Laplace kontrola izdvaja prostornu kvadraturu nula. Skok nije maleni ostatak: oba predznaka, order one, može sakriti umjetnu regeneraciju u bilanci ako ga se ne vrati.

**OPEN:** kumulativni signed cap za stvarne beskonačne rekorde A/B, uključujući promjenu pojasa. Simulirani vremenski prozor nije odabran kao singularni rekordni blok i ne tvrdi se da je sam po sebi A/B certifikat. Ni ovi podaci ni isporučeni Python ne dokazuju globalnu regularnost. 
