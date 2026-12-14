# VORTEX-DECAY09 · Provjera pondera i fizičkog vremena

[Glavna lema](VORTEX-DECAY09.md) · [Podaci i kod](../evidence/VORTEX-DECAY09/) · 14. prosinca 2026.

## 1. Može li cijena rasti, a ukupno vrijeme ostati konačno?

Može, ako raste samo cijena s težinama iz glavne leme. Sljedeća krivulja glatkih bezdivergentnih polja zadovoljava obje skalarne bilance i ima trošak traženog reda uz konačno fizičko vrijeme. **Ne zadovoljava lokalnu Navier–Stokesovu jednadžbu.** Provjerava što se može zaključiti iz nekoliko nužnih uvjeta.

### Prostorni profili

Uzmimo glatko kompaktno podržano bezdivergentno polje $v$ za koje je $p=P[v]>0$. Postojanje se vidi iz [primjera DECAY08](VORTEX-DECAY08-CHECKS.md). Za $f=\exp[-(x^2+y^2+z^2)]$ ono Gaussovo polje jest rotacija vektorskog potencijala $(yz/4,-xz/4,-1/2)f$. Najprije potencijal pomnožimo s glatkom odsječnom funkcijom koja je jedan u kugli polumjera $R$ i nula izvan $2R$, pa uzmemo rotaciju. Kako $R\to\infty$ dobivamo konvergenciju u $H^2$ i time konvergenciju kubnog integrala $P$. Zato je za dovoljno velik fiksni $R$ predznak pozitivan.

Označimo $e=E[v]$, $y=Y[v]$, $x=X[v]$ i uzmimo dvije disjunktne translacije $v_1,v_2$ u fiksnoj ograničenoj regiji. Polje

$$
v_\theta=\cos\theta\,v_1-\sin\theta\,v_2
$$

ima ista $e,y,x$ i $P[v_\theta]=p(\cos^3\theta-\sin^3\theta)$. Daleko od ishodišta stavimo statičnu pozadinu $u_b$, još jednu translaciju $-v$, s $P_b=-p<0$. Glavni dio će se sužavati prema ishodištu pa nosači ostaju disjunktni na dovoljno kasnom intervalu.

### Vrijeme i energija

Radimo u bezdimenzijskim jedinicama. Za veliki $s$ zadajmo $z(s)=2^s$ i

$$
t'(s)=z(s)^{-5/4}\log(2+s),\qquad
h(s)=h_*+\nu\int_s^\infty(z(r)+Y_b)t'(r)\,dr,\qquad h_*>0 .
$$

Ovdje je $h$ energija glavnog dijela. Oba su integrala, za preostalo vrijeme i za preostali gubitak energije, konačna. Stavimo

$$
B=\sqrt{h/e},\qquad L=\sqrt{ez/(yh)},\qquad
u(\cdot,t(s))=u_b+B L^{3/2} v_{\theta(s)}(L\,\cdot).
$$

Izravno slijedi

$$
E=E_b+h,\quad Y=Y_b+z,\quad X=X_b+\frac{exz^2}{y^2h},\quad
P=P_b+p B^3L^{9/2}(\cos^3\theta-\sin^3\theta).
$$

Po definiciji $h$ vrijedi $E'=-\nu Y$. Za drugu bilancu dovoljno je zadati

$$
\cos^3\theta-\sin^3\theta=
\frac{(\log2)z/(2t'(s))+\nu X-P_b}{p B^3 L^{9/2}}.
$$

Nazivnik je reda $z^{9/4}$, a desna je strana pozitivna i teži nuli kao $O(1/\log(2+s)+z^{-1/4})$. Na $(0,\pi/4)$ postoji jedinstvena glatka grana za dovoljno velike $s$. Time je $Y'/2=P-\nu X$ točno zadovoljeno. Početkom računanja uzimamo takav fiksni trenutak. Nije potrebno iznova zadavati podatke pri svakom udvostručenju.

### Zašto je ovo relevantno

Puni moment $F$ glavnog dijela ima faktor $B^{6/5}L^{(5/2)(6/5)-3}=B^{6/5}$ koji ostaje omeđen. I $X/Y^2$ je omeđen pa je $\Phi_0$ omeđen. Kritična norma $\|u\|_3$ divergira zbog faktora $B L^{1/2}$ i pozitivne donje ograde za $\|v_\theta\|_3$. Pozadina daje nenulti slabi završni trag, dok se energija glavnog dijela koncentrira u ishodištu.

Za udvostručenja ukupnog $Y$ u kasnom nizu parametar $s_i=\log_2(Y_i-Y_b)$ raste po $1+o(1)$ po koraku. Stoga, s konstantama neovisnima o $i$,

$$
\Delta t_i\asymp 2^{-5i/4}\log(2+i),\qquad
\Delta E_i\asymp 2^{-i/4}\log(2+i).
$$

Oba su reda sumabilna. Istodobno su $Y_i^{5/4}\Delta t_i$ i $Y_i^{1/4}\Delta E_i$ reda $\log(2+i)$, a i $\Delta\tau_i$ je istoga reda. Na bloku s $n$ usporedivim s $m$ i dovoljno velikim, primjerice $n=10m$, $4^m\le R_n$ vrijedi za velike $m$ i dobiva se red $m\log m$ za oba normalizirana zbroja. Na kasnijim blokovima s $n\gg m$ trošak može biti još veći. To ne utvrđuje optimalnost glavne ograde za prava rješenja.

**Lokalna provjera odbacuje putanju.** Uzmimo fiksnu okolinu nosača pozadine odvojenu od ostatka toka, s poljem nula uz rub. Integracijom lokalne jednadžbe vrtložnosti u toj okolini moralo bi vrijediti $0=Y_b'/2=P_b-\nu X_b<0$. Kontradikcija ne uključuje nikakvu procjenu tlaka. Stoga primjer isključuje dokaz koji bi samo iz tih skalarnih bilanci, ograničenog profila, koncentracije i reda ponderiranog troška zaključio da fizičko vrijeme mora divergirati.

## 2. Pet izračuna na torusu

Početno polje iz DECAY08 je $u_0=(\sin y,0{,}001\sin z,\sin x)$ na kocki stranice $2\pi$. U svim pokusima vanjska sila je nula i kraj simulacije je $t=9$. Računamo puni periodički Fourier–Galerkinov sustav u očuvanoj klasi neparnosti pod središnjom inverzijom. Koristimo strogi rez $3|k_i|<n_i$, Lerayevu projekciju, RK4 i prostorne sredine. Vremena prelaska dobivena su lokalnom kubičnom Hermiteovom interpolacijom koristeći $Y'=2(P-\nu X)$ u prvom opaženom intervalu prelaska. Energija na granicama intervala interpolirana je pomoću $E'=-\nu Y$. Interpolacija ne isključuje kraće neopažene prijelaze.

| Viskoznost | Mreža za tablicu | Broj prijeđenih razina do 9 | Vrijeme prelaska $16Y(0)$ | Gubitak od početka do tog prijelaza | $Y(9)$ |
|---:|---|---:|---:|---:|---:|
| 0,001500 | 36 × 144 × 30 | 3 | nije dosegnut | — | 12,30528 |
| 0,000750 | 36 × 144 × 30 | 4 | 8,98444 | 9,1154 % | 16,03095 |
| 0,000375 | 48 × 192 × 48 | 4 | 8,21414 | 3,8708 % | 18,41897 |

U DECAY08 iznos 9,15 % računat je do prvog spremljenog uzorka $t=9$. Vrijednost 9,1154 % ovdje se odnosi na procijenjeni trenutak prijelaza. Dodatna dva pokusa pri najmanjoj viskoznosti na mreži 36 × 144 × 30 s koracima 0,025 i 0,0125 služe usporedbi s finijom mrežom i provjeri osjetljivosti na vremenski korak. U tri glavna pokusa korak je 0,025.

### Pri najmanjoj viskoznosti

| Prijelaz | Trajanje u fizičkom vremenu | Gubitak energije | Trajanje u $\tau$ | Prosječni $\eta$ u $\tau$ | $\log2/\Delta\sigma$ |
|---|---:|---:|---:|---:|---:|
| 1 → 2 | 2,00654 | 0,001003 | 3,63 | 0,09588 | 345,02 |
| 2 → 4 | 1,48351 | 0,001621 | 9,95 | 0,03517 | 213,07 |
| 4 → 8 | 1,90650 | 0,004201 | 35,62 | 0,01003 | 81,71 |
| 8 → 16 | 2,81760 | 0,012528 | 139,69 | 0,00274 | 26,94 |

Prva dva intervala izravno pokazuju razliku među vremenima. Drugi traje kraće u fizičkom vremenu i dulje u $\tau$. Četvrti interval gubi 12,48 puta više energije od prvoga. Pri dvostrukoj viskoznosti taj omjer iznosi 15,61. To su odabrani glatki tokovi bliski smicanju, bez statističkog zaključka za opće podatke.

### Kontrole i ponavljanje

Za najmanju viskoznost usporedba dviju mreža do $t=9$ daje najveću razliku $Y$ od $2{,}53\cdot10^{-7}$ ili manje. Pri polovljenju koraka na srednjoj mreži razlika je ispod $7{,}17\cdot10^{-8}$, a interpolirana vremena prijelaza promijene se za manje od $1{,}92\cdot10^{-8}$. Najveći ostatak integrala $d\log Y$ po svim prijelazima iznosi približno $2{,}05\cdot10^{-9}$, a bilance energije $2{,}96\cdot10^{-11}$ ili manje. To nisu stroge ograde pogreške kontinuiranog rješenja.

U svakom koraku neovisno se provjeravaju spektralna varijanca $\operatorname{Var}(|k|^2)=X/(2E)-[Y/(2E)]^2$ i identitet za $P$ s centriranim valnim brojem. Integralni prosjeci u tablici računati su iz cijele vremenske serije. Polje cost u JSON-u koristi nazivnik $E_i^{3/4}$ svakog pojedinog intervala, odnosno blok duljine jedan. Za cijeli blok iz glavne leme treba upotrijebiti isti $E_n$ za sve članove. Ovdje se ne tvrdi da četiri udvostručenja dosežu asimptotski režim te leme na $\mathbb R^3$.

[Simboličke provjere](../evidence/VORTEX-DECAY09/block09.py) potvrđuju skaliranje, eksponente i algebraičku drugu bilancu. U testu s 500 umjetnih putanja i 419 029 diskretnih pomaka provjereni su redoslijed i ponderiranje posljednjih prelazaka. U [izlazu](../evidence/VORTEX-DECAY09/block09.json) vremenski faktori izolirani su bez pozadine. To su provjere računice, bez tvrdnje da simuliraju Navier–Stokesovu dinamiku.

U [direktoriju pokusa](../evidence/VORTEX-DECAY09/) u radnoj kopiji pokrenuti `bash reproduce09.sh`. Korišteni su Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0 i susjedni [solver](../evidence/VORTEX-DECAY07/flow07.py). CSV sadrži svaki četvrti uzorak tri glavne putanje. Račun provjera koristi sve korake svih pet evolucija.

[Podaci o prijelazima](../evidence/VORTEX-DECAY09/audit09.json) · [Vremenske serije](../evidence/VORTEX-DECAY09/physical09.csv) · [Izvod](VORTEX-DECAY09.md)
