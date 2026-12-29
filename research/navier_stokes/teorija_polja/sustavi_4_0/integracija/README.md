# DRNAS 4.0.1 · Od opažanja do sljedećeg rekorda

[Hrvatski rukopis, 16 stranica](sustav.pdf) · [LaTeX](sustav.tex) · [Graf i registar tvrdnji](REGISTAR.md) · [Zaključani protokol](PROTOKOL.md) · [Rezultati](results/) · [Manifest s otiscima](manifest.json)

**FIELD-SYS40 · 29. 12. 2026. · RESEARCH_ONLY.** Razmatra se puna nestlačiva 3DNS bez vanjske sile, uz $\nu>0$. Na glatkim prefiksima fizikalno stanje određuje polje brzine. Tlak se rekonstruira iz polja. Maksimum enstrofije, pomični pragovi i memorija služe opažaču. U svim novim računima sačuvana je cijela rezerva $3D_3/4$. Pitanja globalne regularnosti i konačnog sloma za opće podatke ostaju otvorena.

## Tri glavna rezultata

**Opažljivost.** Na torusu postoje dva početna polja s istim svim prostorno usrednjenim korelacijama brzine drugog i trećeg reda, istim prvim derivacijama onih drugog reda i istim spektrom tlaka. Pri $\nu=35/5631$ oba imaju $Z'=0$, ali $Z''_+\simeq14.864608$ i $Z''_-\simeq-3.135392$. Razlika $Z''_- - Z''_+=-18$ je egzaktna. Faza četiriju modova ih razlikuje. Time je oborena zatvorenost tih opažanja. Minimalnost punog polja među svim koordinatama ostaje otvorena.

**Nelinearna povratna veza.** U računu ostaju tlak, vrtložnost, deformacija i viskozni gubitak. Član četvrtog reda u spektralnoj bilanci može se egzaktno prenijeti na vremenski rub. Ako su $M=\max_{s\le t} Z(s)$, $k=M/\nu^2$, $\ell=\log(M/Z_0)$ i $a_M=\nu^4 A_2/M^3$, tada na istom intervalu vrijedi

$$
\Delta\mathcal V_B=\int\mathcal J_s\,dt+\int\mathcal C\,d\ell+\Delta(a_M/3).
$$

Ovdje je $\mathcal J_s$ potpisani rad sa simbolom $b_k=\rho(1+(\rho/k)^3)^{-1/3}$, uključujući viskoznost, a $\mathcal C=\nu^{-2}\langle u,(\partial_\ell b_k)(D)u\rangle\ge0$. Na padu se prvi integral nastavlja. Usporedne bilance istog rada ne zbrajaju se.

**Prijelaz.** Na prvom dosegu $Z(t_j)=2^jZ_0$ čuvaju se puni profil, skala, fizičko i reskalirano vrijeme te memorija. [Sections.advance](sections.py) provjerava podrijetlo i profil te na trima arhivskim nizovima vraća jedini dokumentirani prijelaz. Promjena predznaka polja odbija se. Povratna vrijednost None znači da sljedeći doseg nije dokumentiran. Opća definicija parcijalnog operatora, slučajevi pada i uvjet na divergentne težine su na str. 7–8. [Evolucija novih podataka](evolve.py) zasebno pronalazi prve dosege i sprema profile.

**Prva otvorena univerzalna nejednakost.** Na hipotetskoj grani konačnog sloma traži se neograničen podniz indeksa $j$ na kojem vrijedi

$$
\int_0^{t_j}\mathcal J_s\,dt+\int_0^{t_j}\mathcal C\,d\ell\le C_{\rm pod},
$$

s konstantom koja može ovisiti o podacima i viskoznosti. Na prvim dosezima $a_M$ je omeđen pod pretpostavkama str. 6. Na $\mathbb R^3$ iz ove bi ograde slijedio nastavak u klasi podataka iz [Sereginova teorema 1.1](https://arxiv.org/abs/1104.3615). Na str. 8 izdvojen je dio koji se obnavlja po pojasevima. Dokaz sumabilnosti naslijeđenog dijela ne daje ogradu za obnovu.

## Devet faza i trag provjere

| Faza | Izvod i izvršena provjera |
|---|---|
| 1 · povezivanje | [Registar](REGISTAR.md), str. 10–11 i 15. [Ponovljene kontrole](results/replay.json) uključuju LYAP, P4, NS-SAT, JF, Tao i arhivske putanje. |
| 2 · stanje | Str. 2, 9 i 11. Projekcija, Poissonova jednadžba, tangenta i unutarnji prijenos. [Neovisni račun](verify.py). |
| 3 · opažljivost | Str. 3. [Prilog](results/attached.txt) ponovljen bajt po bajt. [Pretraga](search.py) sa sjemenom 413 dala je novi par u pokušaju 10900. [Racionalna konvolucija](exact.py) daje [obje razlike](results/exact.json), 7 i −18. |
| 4 · rekord | Str. 4. [Promjene sata i profila](results/sections.json), [bilance na svim mrežama](results/runs.json). Na reskaliranom torusu mijenja se period. |
| 5 · pohrana | Str. 5–6. [Eliminacija i certifikati](certify.py), [tri nenegativnosti i protuprimjer globalnoj konveksnosti](results/nhc.json). Pozitivan početni izvod pri maloj viskoznosti ruši monotonost. |
| 6 · povratna veza | Str. 8–11 i 16. [Gramove matrice i križni članovi](results/dyadic.json), [odstupanje prognoze MIX](results/mix_remainder.json). Metode stabilnosti navedene su s potrebnim pretpostavkama. |
| 7 · prijelazi | Str. 7–8 i 12. [45 provjerenih polja i rubovi](results/transition.json), [presjek s neovisnim auditom](results/audit_49f96b9.json). Jedna etapa ne određuje univerzalne konstante. |
| 8 · obaranje | Str. 12–16. [Prognoze](results/predictions.json), [testovi](results/verification.json), [dotjerivanje mreže](results/convergence.json), [3D povratak](results/return_paths.json), [svi završni rezovi](results/return_ledger.json). |
| 9 · integracija | Rukopis, [slike](figures.py), [provjera spremljenih podataka](check_saved.py) i [naredbe](reproduce.sh). |

## Granice rezultata i izmjerene pogreške

- Puni početni 3DNS račun za parove koristi konačne trigonometrijske podatke i sve izlazne modove. Neovisni račun preko Hessiana tlaka i vrtložnosti na mrežama 24, 32 i 48 daje najveći apsolutni defekt druge derivacije $2.14\cdot10^{-14}$. Za četiri fazna polja nakon dodatnog dotjerivanja najveća završna relativna razlika u $H^2$ je $9.19\cdot10^{-8}$ u prostoru i $4.45\cdot10^{-11}$ u vremenu.
- Nove vremenske integracije su periodičke Fourierove Galerkinove aproksimacije. Na osnovnoj usporedbi 24 prema 32 sva četiri druga slučaja, P4, rang tri, Taylor–Green i MIX, prelaze prostorni prag $10^{-6}$. Za P4 je provjerena aritmetika arhivskih granica i dodatnog koraka. Izvorni intervalni dokaz za 2273 koraka nije ponovno izveden. Za N384/N448, visoke rezolucije TG/MIX i Tao zadržan je doseg dostupnih arhivskih sažetaka. Taoovi članovi nisu uneseni u 3DNS.
- Prva prognoza preokreta Taylor–Greena bila je 0.017981, mjerenje 0.018044. Prognoza za MIX u 0.322921 promašila je. Do 0.4 nema opaženog preokreta. Na mreži 48 razlika od linearizacije pri 0.4 uključuje −0.325356 iz proizvodnje i −0.262072 iz viskoznog člana. Integral ostatka slaže se do $2.4\cdot10^{-9}$. To je naknadna analiza.
- N320 pri $\nu=10^{-8}$ daje $t_1=0.06079715862989426$, $\nu^2\Delta\mathcal V_B=116.69803233$, Simpsonov potpisani rad 116.69838713 i odbitak oko $5.38\cdot10^{-109}$ u istoj skali. Rezidual iznosi −0.000354795. Odbitak se računa izravno. [Neovisni audit](../activation_audit/README.md) potvrđuje sve uspoređene stupce na 15 primarnih polja.
- Na 3D povratku u 12.8 završna prostorna razlika u $H^2$ iznosi 1.319023, a na novom paru 1.408274 uz prag $10^{-6}$. **FAIL ostaje.** Nakon te provjere na istoj putanji half uspoređena su dva pomaka s po 651 zapisom i po tri vremenska razmaka. Promjena predznaka defekta JF2 pri zgušnjavanju ostaje u tablicama control i shift. U [računu](returns.py) ostaju skok, oba traga i posljednji rub. Međutočke su Hermiteove interpolacije. Nema certifikata kontinuumske konvergencije.

## Reprodukcija

U cijelom repozitoriju korišteni su Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, Matplotlib 3.10.8, Bash, unzip, curl i pdfLaTeX s hrvatskim jezičnim paketom. Nativna kampanja koristi i alate iz korijena repozitorija. Ostaviti uključene provjere assert. Za provjeru spremljenih mjerenja bez preuzimanja velikih arhiva pokrenuti

~~~bash
cd research/navier_stokes/teorija_polja/sustavi_4_0/integracija
export WORK=$(mktemp -d)
./reproduce.sh check
~~~

Usporedba izlaza priloga je bajtna, pa verzije biblioteka i zapis brojeva mogu utjecati na nju. Za novu izvedbu sljedeće naredbe pokrenuti u zasebnoj radnoj kopiji. Ponovno stvaraju tablice, prognoze i slike. Prva preuzima tri [izvorne arhive](https://github.com/Frane12/DRNAS-GENESIS/releases/tag/drnas-accepted-first-doubling-52281715495) od ukupno oko 281 MiB i provjerava SHA-256. Velika polja ostaju u WORK.

~~~bash
./reproduce.sh fields
./reproduce.sh trajectories
./reproduce.sh pressure
./reproduce.sh campaign
./build.sh
~~~

Za [nativni profil full](results/campaign.json) pokrenuti su CORE, GENESIS, NEMESIS, CAPTURE i NHC. CAPTURE je zabilježio 45 pogodaka u 81 uzorku. CORE je provjerio konačne CNF instance, NHC polinomne tvrdnje. Kampanja je završila kao RESEARCH_ONLY bez upisa u dokaznu memoriju. [Rezultati](results/results.json), [teorija](results/theory.json) i [memorija](results/memory-physics-first.json) čuvaju izvorno podrijetlo. Apsolutne putanje tog pokretanja su privremene. Nova kampanja piše u WORK/campaign.

**Jedinice.** Na torusu su skalarni produkti sredine, na cijelom prostoru integrali. $U=2E$ i $Z=\|\nabla u\|_2^2$. U [common.spectral](common.py) članovi V, D, J, Jsoft, J4, costSoft, transfer, visc i half te odgovarajući integrali bilance spremljeni su pomnoženi s $\nu^2$ u odnosu na bezdimenzijski zapis rukopisa. Za half se time dobiva fizički kvadrat kritične polunorme. Stupci aM, price, vremena i izvorni U, Z, A2, P nemaju taj dodatni faktor. Izvorni ispisi priloga slijede svoje konvencije.

**Povijest.** Polazni main je fd084baac50380fdbc3a938238142e165fa9bc28, nakon c41772e dodana su samo tri priloga zadatka. Protokol je u a85d15a, zaključane prognoze u a9e193d, mjerenja u acab30f. Tijekom izvedbe pristigao je 49f96b9. Nakon spajanja ponovno su provjereni njegovi koeficijenti redova 0–5 i N320. Poznati arhivski ishodi odvojeni su od novih prognoza. Izvorni negativni nalazi ostaju dostupni.
