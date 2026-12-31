# Tlačna akcija uz male svojstvene vrijednosti

**DRNAS / GENESIS · 3DNS · nastavak 161c07cf · izvod za neovisnu provjeru**

## Rezultat za fiksni terminal

Neka je $T>0$ i neka je $u$ jako rješenje neforsiranog 3DNS na $\mathbb R^3$ ili $\mathbb T^3$, $\nu>0$, solenoidalno, u $C([0,T];H^s)$, $s>5/2$. Dovoljno je imati regularan interval. Za podatke iz [prethodnog kriterija](https://github.com/Frane12/DRNAS-GENESIS/blob/161c07cf832cca569c45a1d35993d2c7d6e3e92d/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/p3_large_data_gram/nastavak.md) možemo izabrati svaki konačan $T$. Konstante u nastavku smiju ovisiti o putanji, sondama i $T$.

Pišimo $K=U(T,t)$ za pasivni transport s difuzijom po $u$, $a=Ku$, $b=\nabla p$, $Q$ za gradijentnu projekciju. Sonde $A_i$ su fiksne linearne kombinacije
$$
 QK^*\nabla\Psi(a),\qquad Q\nabla\Psi(u)
$$
za realne polinome $\Psi$ bez linearnih članova. Obuhvaćeno je prvih 49 sondi iz skripte block.py, uključujući razliku dviju sondi. Dvije dodatne sonde s $|v|v$ zahtijevaju zaseban argument. Koristimo izvornu težinu
$$
 F=(\|u\|_4^4-\|a\|_4^4)/4+c_0\|\nabla u\|_2^2,\qquad
 c_0=2(149/25-269/300)\nu^2 .
$$
Definirajmo $S_t x=\sqrt{F/\nu}\sum x_i A_i$, $B=-\sqrt{\nu/F}\,b$, $g=S_t^*S_t$, $j=S_t^*B$. Na $F=0$ uzmimo $B=0$. Budući da $F\ge c_0\|\nabla u\|_2^2$ i $\|b\|_2\le\|u\|_\infty\|\nabla u\|_2$, imamo $M_B=\sup_t\|B(t)\|_2<\infty$.

U ortonormiranoj svojstvenoj bazi $g$ pišimo $\lambda_i,j_i$ za svojstvene vrijednosti i komponente rada. Udio svake višestruke vrijednosti zbrajamo preko cijelog svojstvenog prostora. Neka je $\Lambda=\sup_t\|g(t)\|_{\rm op}>0$ (inače je rad nula). Za $0<x<1$ tvrdimo
$$
 P(x):=\int_0^T\sum_{0<\lambda_i\le x\Lambda}
 \frac{|j_i|^2}{\lambda_i}\,dt
 \le \frac{C_T}{\log(1/x)} . \tag{1}
$$
Nema pretpostavke stalnog ranga ni dodatnog uvjeta na izvor $j$. Dokaz ima tri koraka. Kompleksno vrijeme daje kontrolu minora na diskovima koji dodiruju krajeve intervala. Jednodimenzionalna lema ograničava duljinu skupa na kojem je minor malen. Ortogonalnost pretvara duljinu u akciju.

\newpage

# Kompleksno vrijeme do rubova intervala

## Rješenje i pasivna evolucija

Koristimo kompleksifikaciju $H^2$ i disk $D_R=\{z:|z-R|<R\}$. Za $z\in D_R$ vrijedi $|z|^2<2R\operatorname{Re}z$. Toplinski multiplikator i činjenica da je $H^2$ algebra u tri dimenzije daju
$$
 \|e^{\nu z\Delta}\operatorname{div} H\|_{H^2}
 \le C(\nu\operatorname{Re}z)^{-1/2}\|H\|_{H^2},
 \qquad \|vf\|_{H^2}\le C\|v\|_{H^2}\|f\|_{H^2}.
$$
Ista ocjena vrijedi uz Lerayevu projekciju. U blagoj jednadžbi iz realnog vremena $t_0$ integriramo po $t_0+\theta z$, $0<\theta<1$. Bilinearni član u supremumskoj normi omeđen je produktom normi puta
$$
 C\frac{|z|}{\sqrt{\nu\operatorname{Re}z}}\int_0^1(1-\theta)^{-1/2}d\theta
 \le C'\sqrt{R/\nu}.
$$
Za dovoljno mali $R$ Picardova iteracija kontrahira na kugli polumjera $2(1+\sup_{[0,T]}\|u\|_{H^2})$ ograničenih holomorfnih funkcija na $t_0+D_R$. Holomorfnost integrala slijedi lokalnom dominacijom. Na realnoj osi dobivamo zadano rješenje po jedinstvenosti. Time imamo lijevi tangentni disk na $0$ i otvorenu okolinu svake točke $(0,T]$, birajući $t_0$ malo ranije.

Za kompleksnu dionicu od $z$ do $w$, $d=w-z$, $\operatorname{Re}d>0$, pasivnu jednadžbu rješavamo duž $z+\theta d$. Za transponiranu evoluciju idemo od $w$ do $z$ u obrnutom parametru s obrnutim predznakom transporta i istim toplinskim faktorom. Na realnoj osi to daje $U(w,z)^*$ zbog nestlačivosti. Obje iteracije imaju linearnu konstantu najviše
$$
 C\sup\|u\|_{H^2}\,|d|/\sqrt{\nu\operatorname{Re}d}.
$$
Kad je ona manja od $1/2$, evolucije su ograničene na $H^2$ i holomorfne u promjenjivom kraju za svaki fiksni ulaz. Isto vrijedi za holomorfan ulaz po lokalnoj ograničenosti. Fiksne realne dionice možemo sastaviti iz kratkih.

## Koje dionice koristimo

* Blizu nule uzmemo $z\in D_R$ i $w=2R<T$. Tada je i $d\in D_R$. Koeficijent je holomorfan duž otvorene dionice, a u $w$ imamo realni trag. Sastavimo s fiksnom evolucijom od $w$ do $T$.
* Blizu $T$ uzmemo $z\in T-D_R$, $w=T$, unutar okoline holomorfnosti brzine. U unutrašnjosti uzmemo kratku dionicu do fiksnog kasnijeg realnog $w$ i mali disk oko početka.

Svaki put po potrebi smanjimo $R$. Sva sparivanja u $g$ produžujemo **bilinearno**, uključujući $\int(v\cdot v)^2$ i $\int\nabla v:\nabla v$. Tako je $g_{ij}=(F/\nu)\langle A_i,A_j\rangle$ ograničeno holomorfan na tim diskovima. Ne treba kompleksni korijen težine.

\newpage

# Koliko dugo minor može biti malen

## Lema o radijusu diska

Neka je $f$ holomorfna na jediničnom disku, $|f|\le1$, $f(0)\ne0$, $H=-\log|f(0)|$. Za $L>0$ vrijedi
$$
 |\{0<r<1:-\log|f(r)|\ge L\}|\le 32H/L . \tag{2}
$$
Najprije primijenimo dokaz na $f(\rho z)$ za $\rho<1$ bez nula na rubu. Izdvojimo konačan produkt Blaschkeovih faktora za nule $a$ s kratnostima. Preostali kvocijent ima modul najviše jedan po principu maksimuma i nema nula. Negativni logaritam njegova modula je nenegativna harmonijska funkcija $h$. U središtu
$$
 h(0)+\sum_a (1-|a|)\le h(0)+\sum_a -\log|a|=H .
$$
Za $s=1-r$, $d=1-|a|$ Harnack daje $h(r)\le 2h(0)/s$. Svaki faktor doprinosi najviše
$$
 \log\left|\frac{1-\bar a r}{r-a}\right|
 \le\log\frac{s+d}{|s-d|}.
$$
Maksimum za fiksni modul postiže se na pozitivnom realnom polumjeru, što slijedi iz $|1-\bar a r|^2-|r-a|^2=(1-r^2)(1-|a|^2)$. Za $d\le s/2$ doprinos je najviše $4d/s$, a za $d\ge2s$ najviše $4s/d\le4d/s$. Zbroj udaljenih doprinosa i $h$ zato je najviše $4H/s$. Na preostalom dijelu svaki faktor ima integral najviše
$$
 d\int_{1/2}^2\log\frac{1+y}{|1-y|}\,dy\le 6d .
$$
Skup na kojem udaljeni dio doseže $L/2$ ima mjeru najviše $8H/L$. Za bliski dio Markov daje $12H/L$. To je dovoljno za (2). Vraćanjem na radijus $(0,\rho)$ i puštanjem $\rho\uparrow1$ dobivamo tvrdnju. Isti dokaz vrijedi na suprotnom radijusu.

## Primjena na Gram

Neka je $r$ najveći rang u $(0,T)$ i $D(t)$ zbroj glavnih minora reda $r$ matrice $g/\Lambda$. Za $r=0$ sve je trivijalno. Inače $D$ nije identički nula i jednak je produktu pozitivnih svojstvenih vrijednosti normaliziranog Grama kad je rang $r$. Pri nižem rangu je nula. Svaki faktor je najviše jedan. Stoga postojanje $0<\lambda_i\le x\Lambda$ povlači $D\le x$.

\newpage

# Od minora do tlačnog rada

Realni interval pokrijemo konačnim brojem promjera diskova sa str. 2, uključujući dva tangentna diska. Središta $c_k$ biramo s $D(c_k)\ne0$. To je moguće jer su unutarnje nule izolirane. Tangentne diskove možemo smanjiti, a na preostalom kompaktu malo pomaknuti središta i smanjiti radijuse uz očuvanje lokalnog pokrivanja. Neka su $R_k$ radijusi i $M_k=\max(1,\sup_{\text{disk }k}|D|)$. Primjenom (2) na $D/M_k$ u oba smjera dobivamo
$$
 |\{D\le x\}|\le
 \frac{64\sum_k R_k\log(M_k/|D(c_k)|)}{\log(1/x)}.
$$
Za svojstvene vektore $v_i$ s pozitivnim vrijednostima vektori $S_t v_i/\sqrt{\lambda_i}$ su ortonormirani. Besselova nejednakost daje $\sum_{\lambda_i>0}|j_i|^2/\lambda_i\le M_B^2$. Množenjem prethodne mjere s $M_B^2$ dobivamo (1). Konstanta može biti velika i traži podatke o minorima.

## Posljedica za vremenske intervale

Neka je $I_{\rm loc}=\int j^\top g^\dagger j$ i $D_e=I_{\rm loc}-\int j^\top(g+eI)^{-1}j$. Za $0<e<\Lambda$ stavimo $x=\sqrt{e/\Lambda}$. Spektralni faktor gubitka je $e/(\lambda+e)$, pa
$$
 0\le D_e\le P(x)+x I_{\rm loc}
 \le \frac{2C_T}{\log(\Lambda/e)}+\sqrt{e/\Lambda}\,I_{\rm loc}. \tag{3}
$$
Za $I_\ell$ maksimiziramo $\int(2c^\top j-c^\top gc)$ po vektorima konstantnim na dijelovima particije najveće širine $\ell$. U regulariziranom problemu uzmemo srednjake od $\alpha=(g+eI)^{-1}j$. Dovršavanje kvadrata i Poincaré daju
$$
 I_{\rm loc}-I_\ell\le D_e+
 \frac{\ell^2(\Lambda+e)}{\pi^2e^2}
 \left(\|j'\|_{L^2}+\frac{M_B}{2\sqrt e}\|g'\|_{L^2}\right)^2 .
$$
Ovdje je $\alpha'=(g+eI)^{-1}(j'-g'\alpha)$ i $\|\alpha\|\le M_B/(2\sqrt e)$. Konačnost normi izvoda slijedi iz [prethodne procjene](https://github.com/Frane12/DRNAS-GENESIS/blob/161c07cf832cca569c45a1d35993d2c7d6e3e92d/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/p3_large_data_gram/nastavak.md) na regularnom intervalu. S $e=\Lambda\sqrt{\ell/T}$ drugi član je $O_T(\sqrt{\ell/T})$. Zato
$$
 I_{\rm loc}-I_\ell=O_T(1/\log(T/\ell))\qquad(\ell/T\downarrow0).
$$
Ovo je stopa za vremenski gubitak. Akcija okomita na sve sonde ostaje zaseban član u (14) izvornika.

\newpage

# Granica zaključka i numerička kontrola

## Zašto je važno ponašanje na krajevima

Na svakom kompaktnom podintervalu $(0,T)$ ima konačno mnogo nula funkcije $D$. Ako je najveći red nule $q$, Taylorov razvoj i pozitivni minimum dalje od nula daju mjeru $O(x^{1/q})$. Ako nula nema, rep je za dovoljno malen prag prazan. Isti argument daje potencijsku ogradu na cijelom intervalu ako je kod oba kraja dokazana donja ograda oblika $D\ge c\,\mathrm{dist}(t,\{0,T\})^q$ uz dovoljno velik $q$. To je dodatni uvjet.

Za apstraktnu jednu sondu $S_t=e^{-1/t}$ i $B=1$ na $(0,1]$ vrijedi $g=e^{-2/t}$, $j=e^{-1/t}$ i $|j|^2/g=1$. Uz nulu u ishodištu sve su realne derivacije ograničene, a nastavak sonde je ograničen za $\operatorname{Re}t>0$. Ipak je
$$
 P(x)=\frac{2}{2+\log(1/x)} .
$$
Stoga samo iz dokazane vrste holomorfnosti i ograničenosti $B$ ne slijedi potencijska stopa. Taj model nije primjer rješenja 3DNS. Također, množenje svih sondi konstantom mijenja svojstvene vrijednosti. U (1) zajedničku promjenu skale uklanja $\Lambda$, dok pojedinačno skaliranje stupaca može promijeniti rezultat.

## Pokus na 49 sondi

Periodički 2D3C primjer iz prethodnog rada, $T=1$, $\nu=0{,}02$. Uzimamo SVD matrice sa stupcima $\sqrt{F/\nu}\,A_i$ bez normalizacije pojedinih sondi. Za singularnu vrijednost $s_i$ i lijevi singularni vektor $w_i$ računamo $\lambda_i=s_i^2$ i akciju $|\langle w_i,B\rangle|^2$. Nema dijeljenja malim numeričkim svojstvenim vrijednostima. Tablica koristi **apsolutni** prag $e=x\Lambda$. Svi stupci s postocima prikazuju postotak ukupne akcije $\int\|B\|_2^2$, uključujući u nazivniku i dio okomit na sonde.

| $e$ | Rep, $I=128$ | Rep, $I=256$ | Gubitak $D_e$, $I=128$ | Gubitak $D_e$, $I=256$ |
|---:|---:|---:|---:|---:|
| $10^{-4}$ | 22,611 | 22,924 | 23,590 | 23,856 |
| $10^{-6}$ | 13,251 | 13,280 | 13,287 | 13,554 |
| $10^{-8}$ | 6,893 | 7,256 | 7,138 | 7,392 |
| $10^{-10}$ | 3,187 | 3,386 | 3,217 | 3,449 |
| $10^{-12}$ | 0,564 | 1,377 | 0,859 | 1,308 |
| $10^{-14}$ | 0,094 | 0,294 | 0,131 | 0,254 |
| $10^{-16}$ | 0,000 | 0,051 | 0,006 | 0,033 |

Mreže $(K,N,I,M)$ su $(12,1024,128,145)$ i $(12,2048,256,161)$. Rezultati su stabilni na relativne SVD pragove $10^{-10}$ i $10^{-12}$, ali najmanji repovi ovise o mreži. Na $10^{-12}$ razlika je 0,813 postotnih bodova. Ovo nije potvrda konvergencije ni mjerenje asimptotske stope.

**Reprodukcija.** Uz NumPy i SciPy pokreni `OPENBLAS_NUM_THREADS=1 python spectrum.py` i zatim `python check_spectrum.py`. Provjera uključuje dijagonalni model s promjenom ranga i usporedbu ukupne akcije s tri prethodne mreže.

**Otvoreno.** Ograda (1) ne daje uniformnu konstantu kad $T$ raste ili se približava mogućoj singularnosti. Opća regularnost 3DNS ostaje otvorena.
