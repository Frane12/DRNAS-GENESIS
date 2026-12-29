# DRNAS – nepovoljni početni uvjeti, apsolutno gašenje i oblik

29.12.2026. **Konačni periodički Galerkin testovi, ne dokaz globalne regularnosti.** U i Z pune prostorne sredine, kocka 2π, ν=.02, U₀=1, Z₀=6. Bez vanjske sile, resetiranja ili ¾D₃.

## Prva pretraga
Sjeme 20261229. Solenoidalni realni trigonometrijski polinomi s 0<|k|²≤12 (izostavljen |k|²=6). Dva bloka reskalirana na U=1,Z=6. Od 256 determinističkih kandidata izabran maksimum P−νA; još 700 pokušaja lokalne mutacije iste potpore (prihvaća se samo veća početna vrijednost). Ovo nije globalni optimum ni optimizacija budućeg maksimuma. Inicijalni maksimum nasumičnog skupa −.70916335; optimizirani +.56380424. Srednji kandidat zamrznut iz početnog skupa, negativni je −u_severe (identična spektralna energija). U svim poljima puna NS dinamika iz t=0.

## Rezultati
Severe početno P=1.48391146,D=.92010722; negative P=−1.48391146,D isto. P−D=Z'/2. Maksimum Z (stvarni prihvaćeni korak): N24 7.87967548, N24 polovica 7.87968660, N32 7.94261994, N48 7.95175771. N48 do T=5, ostalih pet putanja do T=250. Maksimalni rubni enstrofijski udio severe N24≈.2156,N32≈.0884,N48≈.01454: stroga prostorna konvergencija NIJE certificirana. Nema H² readbacka kroz punu putanju.

| Polje | N | Prvi prihvaćeni U≤.01 | U≤.0001 | U(250) | prva spremljena ≥90% λ=1 mase |
|---|---:|---:|---:|---:|---:|
| severe | 24 | 22.8529 | 118 | 4.48517e−7 | 95 |
| negative | 24 | 27.8893 | 111 | 3.13804e−7 | 120 |
| median | 24 | 23.3578 | 111 | 3.60789e−7 | 80 |
| severe pola | 24 | 22.8141 | 117.75 | 4.48518e−7 | 95 |
| severe | 32 | 23.5414 | 120.5 | 5.05888e−7 | 49 |

Dugotrajno preživljavanje relativnog oblika nije isto što i preživljavanje energije. Severe u ovom skupu ubrzava ranu disipaciju; kasnije ostavlja veći λ=1 koeficijent nego obrnuta i srednja putanja na N24. Vremenska i prostorna kontrola kasnog oblika nisu isto; veliki pomak prvog 90% vremena između N24 i N32 ostaje sačuvan.

## Egzaktan kontrolni primjer
u(y,t)=√2 Σ_{j=1}^3 √p_j sin(jy) exp(−νj²t)e_x,
p=(ε,.6−1.6ε,.4+.6ε) za 0≤ε≤.375. U₀=1,Z₀=6; N(u)=0 egzaktno. U(t)=Σp_j exp(−2νj²t). Na ε>0 najniži mod je λ=1, a uvjet da on nosi ≥90% relativne energije zahtijeva t≥log(9p₂/ε)/(6ν), pa ne postoji uniforman rok relativne normalizacije za sva ta početna polja. Numeričko određivanje egzaktne formule daje 46.1974 pri ε=.02 i 244.3118 pri ε=10⁻¹². Pri t=250 U=9.07999e−7 odnosno 4.79489e−17; drugi fluid je apsolutno gotovo nestao, ali relativna masa λ=1 je tek .946839. Pri ε=0 ide u λ=4, ne λ=1. Egzaktni višemodni oblik NIKADA ne dosegne čisti konačni oblik u konačnom vremenu; svaki fiksni pozitivni prag dosegne konačno. Za svaki globalni glatki mean-free periodički fluid energijska jednakost i Poincaré daju U(t)≤U₀ exp(−2νt). Ta uniformna ograda ne prenosi se automatski na ℝ³ bez Poincaréove spektralne praznine. Nikakav dokaz sloma ili nesloma.

## Reprodukcija
Izvorni FP64 Galerkin `flow.hpp` iz 45e779e7 uz pinned pocketfft, isti kao shift_feedback. `search.py` reproducira početna polja; spremljene tekstovne Fourierove koeficijente koriste numeričke integracije. `run.cpp` primjenjuje Strangovo razdvajanje egzaktne topline i RK4 za nelinearni Galerkin član, bez renormaliziranja fizičke energije. CFL=.18/(K*vmax), najveći korak .5; kontrola .09 i .25. Izravno zbrajamo gubitke toplinskog podkoraka, a odstupanje nelinearnog RK4 podkoraka je spremljeno; to nije neovisni kontinuumski certifikat energije.

    g++ -O3 -std=c++17 -pthread -I <jni> -I <pocketfft_dir> run.cpp -o run
    python3 search.py
    ./run severe.txt 24 .5 250 .18 > severe-24.csv
    ./run negative.txt 24 .5 250 .18 > negative-24.csv
    ./run median.txt 24 .5 250 .18 > median-24.csv
    ./run severe.txt 24 .25 250 .09 > severe-half.csv
    ./run severe.txt 32 .5 250 .18 > severe-32.csv
    ./run severe.txt 48 .5 5 .18 > severe-48early.csv

Spremljene CSV sadrže početne, zajedničke vremenske i kasne rezove. U izračunu vremena oblika ne interpoliramo skrivene prijelaze. `results.json` sadrži sažetak svih točaka. Dodatna stvarna prostorno-vremenska kompatibilnost i uniformna ograda prema malim skalama otvorene.
