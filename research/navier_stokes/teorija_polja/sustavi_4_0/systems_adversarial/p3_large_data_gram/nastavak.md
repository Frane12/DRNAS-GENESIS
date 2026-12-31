# Veće kugle oko dugih vrtloga

**DRNAS / GENESIS · 3DNS · p3 · nastavak 35530605**

Polazište je [izvod na mainu](https://github.com/Frane12/DRNAS-GENESIS/commit/35530605cfd946347a58c87802260ccf3a240d4d). Brojevi u zagradama upućuju na njegov PDF. Ovo je analitički prijedlog za neovisnu provjeru. Preuzimamo (6) i nastavak iz izvornika. Sve tvrdnje o globalnosti odnose se na neforsirani sustav na $\mathbb R^3$, $\nu>0$, solenoidalne podatke u $H^s$, $s>5/2$.

## 1. Miješani tlak kao jedan operator

U (7) pojavljuje se refleksija $2Q-I$, gdje $Q$ ima simbol $n\otimes n$, $n=\xi/|\xi|$. Za $L^3$ vektorskih polja s euklidskom normom tvrdimo
$$
\|2Q-I\|_{3\to3}\le 7^{2/3},\qquad
\|\Pi\|_{3\to3}\le 4^{2/3},\qquad \Pi=I-Q .
$$

**Lema.** Za konstantnu linearnu mapu $A$ na matricama s Frobeniusovom normom uvedimo multiplikator $M_A(n)v=A(v\otimes n)n$. Njegova $L^4$ norma je najviše $3\|A\|$.

**Dokaz.** Za Schwartzovo polje $f$ uzmimo $P_s=e^{s\Delta/2}$ i Brownovo gibanje $X_t=x+W_t$. Martingal $M_t=P_{R-t}f(X_t)$ ima integrand $D_t=\nabla P_{R-t}f(X_t)$. Za $N_t=\int_0^t A(D_s)\,dW_s$ vrijedi $d[N]\le\|A\|^2d[M]$ u smislu zbroja kvadratnih varijacija komponenti, a $N_0=0$. Wangova nejednakost za diferencijalno subordinirane Hilbertove martingale daje
$$
\int \mathbb E_x |N_R|^4\,dx\le (3\|A\|)^4\|f\|_4^4.
$$
Sparimo $N_R$ s $h(X_R)$ i integrirajmo po $x$. Itôova izometrija i invarijantnost Lebesgueove mjere daju
$$
\int_0^R\int A(\nabla P_s f):\overline{\nabla P_s h}\,dx\,ds .
$$
Fourierov simbol je $(1-e^{-R|\xi|^2})M_A(n)$. Hölder i prijelaz $R\to\infty$ u sparivanju daju lemu. Kompleksni slučaj koristi realni Hilbertov prostor realnih i imaginarnih komponenti s istom mapom na oba dijela.

## 2. Izbor matrica

Uzmimo $A(D)=-D+(4D^\top+2\,\mathrm{tr}(D)I)/3$ i $B(D)=D-(D^\top+2\,\mathrm{tr}(D)I)/3$. Na simetričnom dijelu bez traga, antisimetričnom dijelu i skalarima svojstvene vrijednosti su redom
$$
 A:(1,-7,7)/3,\qquad B:(2,4,-4)/3 .
$$
Na $D=v\otimes n$ dobivamo $M_A=2Q-I$, $M_B=\Pi$. Plancherel daje obje norme na $L^2$ jednake jedan. Kompleksna interpolacija s udjelom $2/3$ na $L^4$ dokazuje tvrdnju.

\newpage

# Ulazni test i konkretni polumjeri

Neka je $V=e^{\nu t\Delta}V_0$, $w=u-V$, $y=\|w\|_3$, $f=\|\Pi((V\cdot\nabla)V)\|_3$. Za $m=7^{2/3}$ stavimo
$$
H(t)=m\int_0^t\|\nabla V(s)\|_{\infty,\mathrm{op}}\,ds .
$$
Uz $H(\infty)<\infty$ dovoljan uvjet glasi
$$
 e^{H(\infty)} y(0)+\int_0^\infty e^{H(\infty)-H(t)} f(t)\,dt
 =:\mathcal Y_{\rm new}<R_*\nu,\qquad R_*=4.9921998199\ldots
$$
Naime, u (7) primijenimo prvu ocjenu na $(w\cdot\nabla)V$ i sparimo s $|w|w$. Iz (6) slijedi
$$
 (y^3)'/3+(\nu-y/R_*)D(w)\le H'y^3+fy^2.
$$
Do prvog dosega praga integrirajući faktor daje $y\le\mathcal Y_{\rm new}$, uz regularizaciju $(y^3+\delta^3)^{1/3}$ na nulama. Time je doseg isključen. Integriranjem dobivamo $\int D(w)<\infty$ zbog pozitivne margine i integrabilnosti $H',f$. Iz $D(w)\ge 2D_m(w)$ i Soboljevljeve nejednakosti slijedi $w\in L^3_t L^9_x$. Za $V$ isto slijedi testom toplinske jednadžbe s $|V|V$. Nastavak i ograde (10)–(13) sada slijede istim računom kao na str. 5–6 izvornika. Prag za $V_0=0$ ostaje isti.

## Dugi vrtlog iz (16)

Za $V_0=\eta\nu(-y,x,0)e^{-x^2-y^2-z^2/L^2}$, $L\ge1$, $\|w_0\|_3\le\varepsilon\nu$, stavimo $k=m\eta/4$, $a=1+4\nu t$. Iz str. 8 slijedi $H(\infty)-H(t)\le k/a$. U $f$ ostaje samo projicirana aksijalna derivacija, pa je $f\le 4^{2/3}\pi^{1/3}(\eta\nu)^2 a^{-8/3}/(6 L^{2/3})$. Uz $x=1/a$ dobivamo
$$
\frac{\mathcal Y_{\rm new}}{\nu}\le e^k\varepsilon+
\frac{4^{2/3}\pi^{1/3}\eta^2}{40L^{2/3}}\Phi(k),\qquad
\Phi(k)=\frac53\int_0^1 x^{2/3}e^{kx}dx
=\sum_{n\ge0}\frac{5k^n}{(5+3n)n!}.
$$

| $\eta$ | $L$ | $\varepsilon$ | Gornja ograda za $\mathcal Y_{\rm new}/\nu$ |
|---:|---:|---:|---:|
| 2 | 125 | 0,79 | 4,98 |
| 4 | 1 000 | 0,12 | 4,88 |
| 10 | 10 000 000 | 0 | 0,32 |
| 1 | 1 000 | 1,99 | 4,98 |

Za prvi red granična vrijednost za $\varepsilon$ iz (16) iznosi približno $0{,}020083$. Usporedba se odnosi na dovoljne ograde za istu referencu. Skripta koristi racionalne majorante i geometrijski rep od člana 81.

\newpage

# Promjena Grama iz dinamike sondi

**Tvrdnja unutar prethodne klase.** Za svaki terminal $T$ i fiksnu konačnu obitelj središnjih sondi iz (13), neposrednih sondi $Q\nabla\Psi(u)$ i njihovih razlika vrijedi
$$
 \|g\|_\infty+\|j\|_\infty+\|g'\|_{L^2(0,T)}+\|j'\|_{L^2(0,T)}
 \le C(u_0,V_0,\nu,\{\Psi_i\})
$$
s konstantom neovisnom o $T$. Koristimo izvorni $g_{ij}=(\mathfrak F/\nu)\langle A_i,A_j\rangle$, $j_i=-\langle b,A_i\rangle$ i $b=\nabla p$. Matrične norme su operatorne. Slijedi dokaz za $C^2$ funkcije s rastom iz (13), $p\ge3$.

## Terminalni podatak koji ovisi o vremenu

Iz str. 5, 6 i 10 imamo $u\in L^\infty_t H^2_x$, $\|u\|_\infty\in L^2_t$, $b,u_t,b_t\in L^2_tL^2_x$ i $b\in L^\infty_t L^2_x$. Ovdje je $u_t=\nu\Delta u-\Pi c(u)$ i $\|c(u)\|_2\le\|u\|_\infty\|\nabla u\|_2$. Neka su $K=U(T,t)$, $a=Ku$, $h(t)=\nabla\Psi(a(t))$. Kontrakcija i $a'=-Kb$ daju
$$
 \|h'\|_2\le C\|u\|_\infty^{p-2}\|b\|_2,\qquad
 \|h'\|_{L^1_tL^2_x}+\|h'\|_{L^2_tL^2_x}\le C .
$$
Za $q(t)=K^*h(t)$ diferenciramo oba faktora. U obrnutom vremenu $\tau=T-t$, s $r=-K^*h'$, slijedi
$$
 \partial_\tau q=u\cdot\nabla q+\nu\Delta q+r,\qquad
 q|_{\tau=0}=\nabla\Psi(u(T)).
$$
Početna $H^1$ norma je jednoliko ograničena lančanim pravilom. Kontrakcija daje $\|r\|_2\le\|h'\|_2$. Test s $-\Delta q$ daje
$$
 \partial_\tau\|\nabla q\|_2^2+\nu\|\Delta q\|_2^2
 \le (2/\nu)(\|u\|_\infty^2\|\nabla q\|_2^2+\|r\|_2^2).
$$
Gronwall i sama jednadžba daju $\sup\|\nabla q\|_2+\|\Delta q\|_{L^2_tL^2_x}+\|q'\|_{L^2_tL^2_x}\le C$. Račun se opravdava najprije za glatke podatke, zatim po gustoći u $H^1$ za terminal i $L^2_tL^2_x$ za izvor. Projekcija $A=Qq$ nasljeđuje ogradu izvoda i jednoliku $L^2_x$ ogradu iz kontrakcije. Za neposredne sonde dovoljno je $\|D^2\Psi(u)u_t\|_2\le C\|u_t\|_2$.

## Težina i rad

Pišimo $X=\|\nabla u\|_2^2$, $c_0=2(\beta-d)\nu^2$. Iz $\mathfrak F=(\|u\|_4^4-\|a\|_4^4)/4+c_0 X$ slijedi
$$
 |\mathfrak F'|\le \|u\|_6^3(\|u_t\|_2+\|b\|_2)+2c_0\|\Delta u\|_2\|u_t\|_2 .
$$
Dakle $\mathfrak F$ je ograničena i $\mathfrak F'\in L^2_t$. Pravilo za derivaciju produkta u $g,j$ dovršava dokaz. Nigdje ne dijelimo s najmanjom svojstvenom vrijednošću Grama.

\newpage

# Cijena vremenskog ograničenja

Za particiju najveće širine $\ell$ označimo s $I_\ell$ optimum po koeficijentima konstantnim na svakom dijelu. Neka su $g_e=g+eI$, $e>0$, $\alpha_e=g_e^{-1}j$ i $D_e=\int j^\top(g^\dagger-g_e^{-1})j\,dt$. Iz (15) slijedi
$$
0\le I_{\rm loc}-I_\ell\le D_e+
\frac{\ell^2(\|g\|_\infty+e)}{\pi^2 e^2}
\left(\|j'\|_{L^2_t}+
\frac{\|B\|_{L^\infty_t L^2_x}}{2\sqrt e}\|g'\|_{L^2_t}\right)^2 .
$$
Doista, za $B=-\sqrt{\nu/\mathfrak F}\,b$ s nulom na nulpolju vrijedi $\|B\|_2\le\sqrt{\nu/c_0}\|u\|_\infty$. Iz $j=T_t^*B$, $g=T_t^*T_t$ i $\max_{s\ge0}s/(s^2+e)=1/(2\sqrt e)$ slijedi ograda za $\alpha_e$. Deriviramo $g_e\alpha_e=j$ i primijenimo (15). Time je drugi član $O(\ell^2 e^{-3})$ za $0<e\le1$ jednoliko po terminalu.

**Što ostaje otvoreno.** Za fiksni terminal $D_e\to0$ po dominiranoj konvergenciji s majorantom $\|B\|_2^2$. Za stopu treba kontrolirati akciju uz male svojstvene vrijednosti. Primjerice, ako je $j=g^{(1+\sigma)/2}z$, $0<\sigma\le1$, $\int|z|^2\le C$, tada $D_e\le e^\sigma C$ jer $\lambda^\sigma e/(\lambda+e)\le e^\sigma$. Izbor $e=\ell^{2/(3+\sigma)}$ u bezdimenzijskim varijablama daje red $\ell^{2\sigma/(3+\sigma)}$. Ova dodatna pretpostavka nije dokazana za opće sonde. Rezerva ¾ iz izvornika ostaje netaknuta.

## Jedan terminal i 49 sondi

Periodički 2D3C pokus iz izvornika, $T=1$, $\nu=0{,}02$. Udio ponderirane akcije u postocima. Drugi izbor dopušta koeficijente oblika $\lambda(t)=(\nu/\mathfrak F(t))c_J$ na intervalu $J$. Isti tlak i ista težina ostaju u oba računa. Analitička ocjena gore odnosi se na prvi izbor.

| Broj intervala | Stalni po dijelovima | Prilagođeni po dijelovima |
|---:|---:|---:|
| 1 | 36,51 | 53,33 |
| 2 | 53,63 | 70,18 |
| 4 | 67,15 | 78,84 |
| 8 | 78,26 | 85,50 |
| 16 | 86,70 | 90,51 |
| 32 | 92,09 | 93,89 |

Mreža $(K,N,I,M)=(12,2048,256,161)$. Prema $(12,1024,128,145)$ sve razlike su ispod 0,008 postotnih bodova. Broj slobodnih koeficijenata raste s brojem intervala. Simpsonova kvadratura na svakom dijelu i izravni SVD s relativnim pragovima $10^{-10}$ i $10^{-7}$ daju numeričku kontrolu, bez certifikata kontinuuma.

**Reprodukcija.** U mapi paketa pokreni `python verify_extension.py` bez optimizacije. Za ponovni račun s NumPyjem i SciPyjem pokreni `OPENBLAS_NUM_THREADS=1 python windows.py` pa ponovi provjeru. U datoteci `windows.json` retci su dva izbora koeficijenata, stupci dva praga.

**Izvor za lemu.** G. Wang, *Differential subordination and strong differential subordination for continuous-time martingales and related sharp inequalities*, Annals of Probability 23 (1995), 522–551.
