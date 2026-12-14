# SELF45 · Procjena kubične proizvodnje iz solenoidalne strukture pogreške

Radimo na normiranom torusu $[0,2\pi]^3$ s mjerom $dx/(2\pi)^3$. Neka je $e$ glatko solenoidalno polje nulte sredine, $A=-\Delta$, $b=\|\nabla e\|_2$, $D=\|Ae\|_2$ i $S=\operatorname{sym}\nabla e$. [Prethodni izvod](../RAW-STRAIN-POWER35/DERIVATION.md) daje

$$
P(e)=-\frac43\int\operatorname{tr}(S^3),\quad
|P(e)|\le \frac4{3\sqrt6}\int |S|_F^3,\quad
\|S\|_2^2=b^2/2,\qquad \|\nabla S\|_2^2=D^2/2 .
$$

Ovdje izvodimo sljedeću procjenu kao kandidata za neovisnu stručnu provjeru. Za $b>0$ i $x=D/b\ge1$ vrijedi

$$
\boxed{|P(e)|\le C_\Pi b^3(x^2+1)^{3/4},\qquad C_\Pi=\frac{2\pi}{3\sqrt{15}}.}
$$

Za $b=0$ lijeva je strana nula. U računu koristimo $22/7$ umjesto $\pi$ i gornje zaokruživanje korijena. Koeficijent koji ulazi u kod iznosi približno 0,54098815. Član $+1$ unutar zagrade mora ostati u ovoj procjeni.

## 1. Dvije dopuštene komponente po modu

Na prostoru kompleksnih simetričnih matrica bez traga uz Frobeniusov skalarni produkt uzmimo $n=k/|k|$, $k\ne0$, i

$$
t=(I-nn^\top)Mn,\qquad \Pi_k M=n\otimes t+t\otimes n .
$$

Ovo je ortogonalna projekcija. Na matrici oblika $n\otimes v+v\otimes n$ s $v\perp n$ djeluje identično, a razlika $M-\Pi_k M$ je ortogonalna na sve takve matrice. Budući da je $k\cdot\widehat e_k=0$, vrijedi $\Pi_k\widehat S_k=\widehat S_k$. Nadalje

$$
|\Pi_k M|_F^2=2\left(|Mn|^2-|n^\top Mn|^2\right).
$$

Za $t>0$ pišimo

$$
G(t)=\sum_{k\ne0}e^{-t|k|^2},\qquad
U(t)=\sum_{k\ne0}e^{-t|k|^2}\frac{k_1^2k_2^2}{|k|^4},
\qquad H(t)=(\pi/t)^{3/2}.
$$

Zbog predznaka i permutacija osi miješani neparni momenti nestaju. Za drugu potenciju $n_1$ dobivamo $G/3$, a za četvrtu $G/3-2U$. Na dijagonalnom dijelu matrice bez traga zbroj $|n^\top Mn|^2$ s tim težinama iznosi $(G/3-3U)|M|_F^2$, na izvandijagonalnom $2U|M|_F^2$. Stoga su dva koeficijenta za sumu kvadrata projekcija

$$
L_{\rm d}=6U,\qquad L_{\rm o}=\tfrac23G-4U.
$$

## 2. Kontrola pogreške rešetke

Neka je $\theta(s)=\sum_{m\in\mathbb Z} e^{-sm^2}$. Poissonova sumacija Gaussove funkcije daje $\theta(s)=\sqrt{\pi/s}\,\theta(\pi^2/s)$. Imamo $G\le H$. Za $t\ge\pi$ svaki član $t^{3/2}e^{-t|k|^2}$ pada, a $G(\pi)\le(1+2/19)^3-1<1$ jer je $e^\pi>20$. Za $t<\pi$ slijedi $G(t)=H(t)(1+G(\pi^2/t))-1\le H(t)$.

Integriranjem pozitivnih članova dobivamo

$$
U(t)=\int_t^\infty(s-t)\theta'(s)^2\theta(s)\,ds,
\qquad \frac{H(t)}{15}=\int_t^\infty(s-t)\frac{H(s)}{4s^2}\,ds.
$$

Za $s\le\pi$ stavimo $y=\pi^2/s$, $\alpha=\theta(y)$, $\beta=-2s\theta'(s)/\sqrt{\pi/s}$. Deriviranjem Poissonova identiteta izlazi

$$
\beta=1-2\sum_{m\ge1}(2ym^2-1)e^{-ym^2},
\qquad 0\le\beta\le1-(\alpha-1).
$$

Omjer dvaju integranada bez faktora $s-t$ je $\alpha\beta^2$. Iz $\alpha\le2-\beta$ slijedi $\alpha\beta^2\le1$ za $0\le\beta\le1$. Za $s\ge\pi$ isti omjer je $4s^{7/2}\theta'(s)^2\theta(s)/\pi^{3/2}$ i pada. Naime, kvadrat derivacije daje eksponente $m^2+n^2\ge2$ pa svaki član nakon množenja sa $s^{7/2}$ pada već za $s\ge\pi$.

Preostaje ograničiti razliku. Za $s\le\pi$ vrijedi

$$
0\le 1-\alpha\beta^2\le2(1-\beta)
\le 8y\sum_{m\ge1} m^2e^{-ym^2}\le10y e^{-y}.
$$

Zadnji korak koristi $m^2\ge m$ te $\sum m^2q^m=q(1+q)/(1-q)^3\le5q/4$ za $q=e^{-y}\le1/20$. Razliku integrala povećamo zamjenom $s-t$ sa $s$ i proširenjem na cijelu poluos. Iznad $\pi$ dovoljan je integral $H(s)/(4s)$, a ispod $\pi$ promijenimo varijablu u $y$. Budući da je $y^{3/2}\le y^2/\sqrt{\pi}$, dobivamo

$$
0\le H(t)/15-U(t)
\le \tfrac16+\frac{5}{2\pi^{3/2}}\int_\pi^\infty y^{3/2}e^{-y}\,dy
\le \tfrac16+\tfrac18(1+2/3+2/9)=\frac{29}{72}.
$$

Time oba koeficijenta zadovoljavaju $L_{\rm d},L_{\rm o}\le(2/5)H+29/18$. Množenjem s $t^2e^{-\lambda^2t}/2$ i integriranjem slijedi za svaki $\lambda>0$

$$
\sum_{k\ne0}\frac{|\Pi_k M|_F^2}{(\lambda^2+|k|^2)^3}
\le L_\lambda |M|_F^2,\qquad
L_\lambda=\frac{\pi^2}{10\lambda^3}+\frac{29}{18\lambda^6}.
$$

## 3. Od jedne matrice do cijelog polja

Za tenzorsko polje $F$ razmotrimo na konačnom skupu nenultih frekvencija analitičku familiju

$$
(T_z F)_k=(\lambda^2+|k|^2)^{-3z/2}\Pi_k\widehat F_k.
$$

Na $\Re z=0$ Parseval i ortogonalnost daju normu $L^2\to\ell^2$ najviše jedan. Na $\Re z=1$ trokutna nejednakost za integral i prethodna procjena u svakoj točki daju normu $L^1\to\ell^2$ najviše $\sqrt{L_\lambda}$.

Za potpunost, uzmimo jednostavno polje s $\|F\|_{3/2}=1$ i stavimo $F_z=(F/|F|)|F|^{3(1+z)/4}$ izvan nula, inače nula. Na prvom rubu njegova $L^2$ norma iznosi jedan, na drugom $L^1$ norma iznosi jedan. Na $z=1/3$ vraća se $F$. Primjenom leme o tri pravca na skalarni produkt $T_z F_z$ s fiksnim jediničnim nizom dobivamo normu $T_{1/3}$ najviše $L_\lambda^{1/6}$. Gustoća i rast konačnih skupova daju rezultat za puni spektar.

Sada u sparivanju $S$ s $F$ koristimo $\Pi_k\widehat S_k=\widehat S_k$, zatim Cauchyjevu nejednakost s težinom $\lambda^2+|k|^2$. Dualnost daje

$$
\|S\|_3\le\left(\frac{\lambda^2 b^2+D^2}{2}\right)^{1/2}L_\lambda^{1/6}.
$$

Za $\lambda=x=D/b$ iz toga slijedi jača međuprocjena

$$
|P(e)|\le\frac4{3\sqrt6}b^3
\sqrt{\frac{\pi^2}{10}x^3+\frac{29}{18}} .
$$

Funkcija $(x^2+1)^{3/2}-x^3$ raste za $x\ge1$ i na jedinici iznosi $2\sqrt2-1>145/81>145/(9\pi^2)$. Odatle slijedi uokvirena tvrdnja. Konačne sume u [lattice45.py](lattice45.py) provjeravaju algebru projektora i konstante. Beskonačan rep obuhvaćen je izvodom iz drugog odjeljka.

## 4. Prijenos u usporedbu za punu jednadžbu

Zadržavamo oznake i sve ograde [BLOCK43 i LAP44](../RAW-H12-BLOCK43/DERIVATION.md). Za $b<R$ maksimiziramo $C_\Pi R s^{3/4}-\nu s+\nu$ na $s\ge0$, što je nadskup potrebnih $s=x^2+1$. Dobivamo

$$
P(e)-\nu D^2\le k_\Pi(R)b^2,\qquad
k_\Pi(R)=\frac{27(C_\Pi R)^4}{256\nu^3}+\nu .
$$

[Račun](prop45.py) uzima minimum ove i izvorne ograde POWER35. Nova procjena s $+1$ dominira svaku lokaliziranu varijantu iz [SELF42](../RAW-H12-TRANSFER41/DERIVATION.md) jer su im i koeficijent i pomak veći. Za tangentu koristimo isti izvod kao ondje uz $d=1$, $c=C_\Pi$. Ostaje dostupna i izvorna tangenta s $d=0$, $c=6/7$.

U izračunu $Z'$ uzima se $\max(0,k(B_i))B_i^2$ za gornju ogradu samointerakcije s disipacijom, gdje je $B_i$ ograda gradijenta pogreške na cijelom podkoraku. Predznak se testira za puni periodički problem. Kao i prije, zaključak o kontinuiranom rješenju ovisi o ispravnosti izvoda i računalnih ograda.
