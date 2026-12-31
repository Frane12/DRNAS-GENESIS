# NEMESIS · trojke smicanja s trodimenzijskom smetnjom

**NUMERICAL** · [analitički izvodi](../THETA_SIGNED_REGENERATION.md) · [rezultati](summary.json) · [obnove](C_5e-05.json)

Jedan neforsirani tok po razlučivosti, prostorni prosjeci na $[0,2\pi]^3$, $\nu=0.0008$, $0\le t\le3.6$,
$$
 u_0=(\sin(2y)+0.002\cos(z+0.4)+0.02\sin y,\quad
      0.002\sin z,\quad 1.25\cos(2x)+0.002\cos y).
$$
Ovo je ciljano izabran protivnik blizak smicanju. Nositelji na radijusu 2 ostaju iznad prva tri reza. Smetnja uključuje niske donore i daje promjenjiv tlak. Izveden je [postojeći](../h_regeneration/spectral.py) dealiased pravokutni Fourier–Galerkin s punom Lerayevom projekcijom u svakoj fazi RK4. Nema pretpostavke da su neaktivni modovi zauvijek nula. Ne primjenjujemo konstantu s ℝ³ na ovu normalizaciju.

## Potpisani računi

Na C, uz $K_j=2^{0.4j}$, povijest od 0 sa zamrznutim rezom. Zbog cjelobrojnih kvadrata radijusa iste maske daje redom 1, 1 i 1.5. Stupac J je integral $J'(v_j)/R^2$ na samom $I_j$.

| j | prvi kraj | $S_j$ | $\Theta_j$ | J | $S_j$ uz K=2 | $\Theta_j$ uz K=2 |
|---|---:|---:|---:|---:|---:|---:|
|0|0.91663747|0.99989719|0.54728259|0.55967460|−0.010291|−0.006998|
|1|1.61127891|0.99989596|0.28447201|0.08851373|−0.036873|−0.011354|
|2|2.58039586|0.99989114|0.10015210|0.03133311|−0.130018|−0.013891|

K=2 je zasebna osjetljivost, izvan osnovnog niza. Na istoj putanji $\Theta_j(0,0)$ iznosi 0.547339, 0.284502, 0.100163. Puni odgovor nije velik u apsolutnim jedinicama i pada po rekordima. Za proizvoljno velike konačne vrijednosti na ℝ³ služi [zaseban argument](../THETA_FINITE_COHERENT_PREFIX.md). Do kraja nema četvrtog dosega. E strogo pada na uzorcima od 0.640728 do 0.561243. Z raste od 2.562603 do 31.295351 nakon početnog pada. Hermiteova interpolacija nalazi minimum 2.56258148 pri 0.002624 i povrat na početni rekord pri 0.005248. Oba su unutar prvog razmaka uzoraka. To su interpolacijske procjene.

[Račun](analyze.py) zadržava stvarni maksimum na ovom tipu putanje i prekida se kod drukčijeg broja interpoliranih ekstrema. Za Z koristi kubični Hermite s Y, za ostale stupce kubične splajnove. Gauss s 12 točaka na komadima rezanim i u minimumu i pri povratu. Negativni dio je integral min(f,0), predznačen. U summary.json svaki par za integrale sadrži neto vrijednost i negativni dio. Zadnji uključuje i gubitke koji su već u netu. Maksimalna razlika $\Theta$ iz tri izravne zamjene i viskoznog člana prema rubnoj formuli na C za osnovni niz iznosi $6.38\,10^{-8}$ ili manje. Ni splajn ni Gauss ne isključuju nevidljive kratke promjene znaka.

Na cijelom C prefiksu integrali četiri člana (5) redom su +20.540561, +0.00077215, +4.193165 i −1.309275. Tlačni dio sadrži negativni integral $-1.995\,10^{-7}$. Maksimum $\|\nabla p\|_2$ je 0.014065. Negativni integrali Y i Y′ su −0.00002152 i −2.62358. Nelinearni primitak kinetičke energije iznad 2 je +0.355430 s negativnim dijelom −0.096621. Povrati prema donjem pojasu traju približno [1.20551,1.92331] i [2.77657,3.53312]. Primitak iznad 1 je −0.000027854. Širina $\|\Delta u\|_2/\|\nabla u\|_2$ raste između rubova od 2.000 do 12.089, a $\langle|\omega|^4\rangle/\langle|\omega|^2\rangle^2$ od 1.262 do 2.016.

[Prostorna provjera](zones.py) računa dvije komplementarne pohrane $\langle(1\pm\cos4y)|\nabla v|^2\rangle/4$ za $K=2^{0.8}$, uz puni projicirani izlaz. Na C udio prve raste od 0.598 do 0.715. Simpsonovi integrali u prvoj zoni su +26.022284 konvekcija, −0.00003426 tlak, −5.190179 viskoznost. Prirast je +20.832071, tlačni rad u drugoj zoni suprotan. Oznake su fiksne i test uključuje njihov gradijent. Dvije pohrane ne identificiraju materijalnu putanju pojedinog vrtloga.

## Obnova, zamjena i kontrola izostavljenih trojki

[phase.py](phase.py) izdvaja sve modove s vršnom normom kompleksne brzine iznad praga na barem jednom uzorku cijele povijesti. Skup se zatvara pod konjugacijom i ostaje fiksan. To je naknadni odabir. U njemu se obrađuju sve potpune trojke s osam heličkih kombinacija. Ponavljani vektori tvore kolinearne trojke s nultim radom. Za svako mjesto koriste se stvarni $a,\dot a$ iz cijelog rješavača. Privremeni NPZ sadrži bazu, valne vektore, koeficijente, tangente, vremena i indekse potpunih trojki. U CSV-u p, neg, amp, dp, heat, angular, source, normI su redom zbrojevi $\Re T$, $\min(\Re T,0)$, $|T|$, $\Re T'$, izravnog toplinskog dijela, $|\Im(\bar T T')|$, $|T'+\nu\sigma T|$ i $|\int T|$ (zadnji je konstantan u vremenu). Ovdje je $\sigma=\sum |k_i|^2$. Nema dijeljenja faze u nuli.

Na C i $K=2^{0.8}$ tijekom cijelog vremena, trapezi po uzorcima. Broj grupa prije reza uključuje obje konjugirane grupe. $\tau=\sum|\int T|/\int\sum|T|$, $\xi=\int\sum\Re T/\int\sum|T|$ na odabranim heličkim kanalima.

| prag | modovi | grupe | $\tau$ | $\xi$ | $\int|P_{\rm sel}-P|$ | gornja ocjena izostavljene apsolutne mase |
|---|---:|---:|---:|---:|---:|---:|
|0.0005|356|4750|0.91987|0.89460|0.002095|7.6343|
|0.0002|516|9992|0.91968|0.89356|0.000700|5.8436|
|0.00005|1254|70792|0.91941|0.89178|0.000097|1.6318|

[Neovisna kontrola](coverage.py) za **sve zadržane Galerkinove modove** koristi $a(k)=\mathbf1_{|k|>K}\sum_\sigma|a^\sigma_k|$. Iz Hadamardove nejednakosti za determinantu jediničnih heličkih vektora i svih šest poredaka, izostavljena apsolutna masa na presjeku ne prelazi
$$
 B(a)-B(a_{\rm sel}),\quad
 B(a)=\sum_{k+p+q=0}|k|^2|q|a(k)a(p)a(q).
$$
Razlika zbraja samo izostavljene poretke. Računa se bez aliasinga kao sredina produkta tri inverzna transformata. Za C na najnižem pragu odabrana apsolutna masa je 39.39860. Za sve kanale procjena odozdo za $\tau$ iznosi 0.88284, za $\xi$ 0.85630. U prvom brojniku koristimo odabrani zbroj modula vremenskih integrala, u drugom puni trapezni P, u oba nazivnika odabranu masu uvećanu za ocjenu izostavljene. To su numeričke ocjene na uzorcima uz FP64, bez intervalnog certifikata. Pojedinačni životi ispod praga nisu rekonstruirani. Na najnižem pragu odabrani potpis je +35.13471 s negativnim dijelom −2.00827. Integrirani stvarni nelinearni izvor u derivaciji rada je +20.53904, izravni toplinski dio −4.41616.

Za život pojedine veze ponovno se zbroji osam kanala. Aktivnost traži realni rad iznad većeg od $10^{-5}$ i 1 % vršnog modula te grupe. Na C trojka $(-2,4,0),(0,2,0),(2,-6,0)$ ima konstruktivne uzorke [0.475,2.55] i [3.225,3.6], neto +1.40400, negativni dio −0.10489. Trojka $(-2,8,0),(0,2,0),(2,-10,0)$ traje od 1.225 do kraja, a $(-2,10,0),(0,2,0),(2,-12,0)$ od 1.65. Na B prvi navedeni povrat počinje na uzorku 3.25. Krajevi na 3.6 su otvoreni. To dokazuje samo uzorkovanu obnovu i preklapanje. U JSON-u signs, peak, phase, rate, E i Z opisuju najjači helički kanal grupe u času vršnog modula tog kanala, ne cijeli grupni saldo.

## Rezidual i konvergencija

[evolve.py](evolve.py) rekonstruira konvekciju, gradijent tlaka i sve kvadratne izlaze na mreži strogo većoj od četiri puta zadržanog radijusa po osi. Prostorni rezidual je $\|f+(u\cdot\nabla)u+\nabla p-\nu\Delta u\|_2$ s Galerkinovom tangentom f. [residual.py](residual.py) dodaje ortogonalni zadržani dio iz centrirane sekante između susjednih uzoraka umjesto f. Uzorci su svaka dva koraka, sekanta postoji na unutrašnjim čvorovima. Stupci pogrešaka su maksimumi po vremenu.

| niz | poluširine x,y,z | dt | $t_3$ | prostorni rezidual | sekanta prema f | puni rezidual | (5) prema $Y'+2D'$ |
|---|---|---:|---:|---:|---:|---:|---:|
| A | 8,28,3 |0.025|2.58039650|0.004116|0.001648|0.004254|0.002951|
| B | 12,40,5 |0.025|2.58039597|0.001398|0.001648|0.002041|0.000478|
| half | 12,40,5 |0.0125|2.58039588|0.001398|0.000412|0.001424|0.000478|
| C | 16,54,7 |0.0125|2.58039586|0.000349|0.000412|0.000510|0.000034|

Na C izravni (6) za K=0 i neovisna derivacija Y iz tangente slažu se unutar $3\,10^{-13}$. Razlika prema (5) uključuje izostavljene Galerkinove izlaze. Ostaci E i Z na C su $1.18\,10^{-10}$ i $-6.71\,10^{-8}$. Mali ostaci unutarnjih bilanci sami ne kontroliraju prostorni rep. Kontrola je konačna i anizotropna. Nije provjerena univerzalna stabilnost na druge početne geometrije ili migracija na beskonačno mnogo zona.

## Reprodukcija

U ovom direktoriju s Python 3, NumPy 2.3.5 i SciPy 1.17.0 pokrenuti `python -B check.py` za provjeru spremljenih tablica, uključujući racionalne eksponente (9). Za punu obnovu u radnoj kopiji slijede naredbe koje prepisuju izlazne tablice. Put za privremena polja je slobodan izbor. Zadnji NPZ po nizu odgovara posljednjem pragu.

```bash
set -eu
fields=$(mktemp -d)
for tag in A B half C; do
  python -B evolve.py "$tag" "$fields"
  python -B phase.py "$tag" "$fields" .0005
  python -B zones.py "$tag" "$fields"
done
for tag in half C; do
  python -B phase.py "$tag" "$fields" .0002
  python -B phase.py "$tag" "$fields" .00005
done
python -B coverage.py "$fields"
python -B residual.py "$fields"
python -B analyze.py
python -B check.py
```
