# Koliko se vremenskog kvadrata mora vratiti

[Polazište dd82ad3](https://github.com/Frane12/DRNAS-GENESIS/commit/dd82ad32ce7e5d3ef9b24e389387aba0b21a2672) · [JF1–JF4](../JERK_FEEDBACK.md) · [CORE (1)](../CORE.md) · [Mjerenja](README.md)

Radimo na jednoj glatkoj putanji punog neforsiranog 3DNS na $\mathbb R^3$, do svakog $T<T_*$ na konačnom horizontu, uz regularnost iz JF1–JF4 i fiksne pozitivne baze pragova. Svi troškovi odnose se na istu povijest. Rezerva $3D_3/4$ ostaje cijela.

**Rezultat.** Označimo s $\mathcal Q$ iznos vremenskog kvadrata u JF2, s $\mathcal P$ povrat iz trzaja, konvekcije, migracije i ruba, nakon pomaka praga iz (1). Precizne su definicije u (R1). Na bilo kojoj hipotetskoj grani s $X(T)\to\infty$ vrijedi
$$
 \boxed{\quad
 \frac{\mathcal Q(T)}{\nu^2 X(T)}\longrightarrow\infty,\qquad
 \frac{|\mathcal P(T)-\mathcal Q(T)|}{\nu^2} = O(\sqrt X),\qquad
 \frac{\mathcal P(T)}{\mathcal Q(T)}\longrightarrow1 .
 \quad}
$$
To vrijedi do proizvoljnih rezova, bez uvjeta tipa I ili donje granice brzine rasta. Druga tvrdnja slijedi iz izravne ocjene pohrane i vrijedi na svakom glatkom prefiksu. Za prvu je bitan prijenos vremenske promjene **punog** $G$ u razliku dvaju toplinskih integrala. Zajednički povrat nužno nadoknađuje gotovo cijeli veliki kvadrat. Za sam član $\langle J,V_F\rangle$ nema takve tvrdnje. Ograda reda $\sqrt X$ za njihovu razliku i dalje je mnogo veća od tražene.

## 1. Što se vraća u materijalni račun

Pišemo $R_{\rm rem}=\mathscr K-m$ za preostalu potpisanu gustoću iz [CORE](../CORE.md). Neka su $L=-\Delta$, $H_r=e^{-\nu r L}$, $G=(u\cdot\nabla)u$, $g=|G|$, $e=G/g$, $N=-\mathbb P G$, $v=u_t$, $J=u_{tt}$. Tada
$$
 v=N-\nu Lu,\qquad G_t=(v\cdot\nabla)u+(u\cdot\nabla)v,
 \quad J=-\mathbb P G_t-\nu Lv,\qquad
 \nabla p_t=-(I-\mathbb P)G_t.
$$
U $G_t=-J-\nu Lv-\nabla p_t$ ostaje cijeli tlak. U materijalnoj jednadžbi
$$
 (D_t+\nu L)G=-(\nabla^2 p)u-(\nabla u)\nabla p-(\nabla u)G
 -2\nu\sum_i(\partial_i\nabla u)\partial_i u
$$
svi su predznaci isti kao u (1). Transport nestaje u prostornom integralu s testom $\phi=e l$, $l=\log_+((g+b)/(F+b))$. Zato je
$A_F=\langle G_t,\phi\rangle=q_F-D_{r,F}-D_{a,F}$. Integracijom po dijelovima na solenoidalnom polju $J$ vrijedi
$\langle DG(u)[J],\phi\rangle=-\langle J,V_F\rangle$, $V_F=\mathbb P[(\nabla\phi+(\nabla\phi)^\top)u]$.

Pišimo $W_0(t)=\int_0^t w$, $C_v=\langle(v\cdot\nabla)v,\phi\rangle$, $S_F=\int(g-F)_+$, $h_F=S_F/(F+b)$, $v_F=F'h_F$. Uz oznake iz JF1 stavimo
$$
 \begin{aligned}
 Q_{\rm time}&=\int_{g>F}\Big(\frac{g_t^2}{g+b}+g l |e_t|^2\Big),&
 M_{\rm time}&=\frac{F'}{F+b}\int_{g>F}g_t,\\
 \mathcal Q(T)&=\int_0^T W_0 Q_{\rm time}\,dt,&
 \mathcal D(T)&=\int_0^T w d_F\,dt,\\
 \mathcal P(T)&=[W_0 A_F]_0^T+
 \int_0^T W_0(\langle J,V_F\rangle-2C_v+M_{\rm time})\,dt
 -\int_0^T w v_F\,dt .
 \end{aligned}                                                    \tag{R1}
$$
Budući da $G_{tt}=DG(u)[J]+2(v\cdot\nabla)v$, a $\langle G_t,\phi_t\rangle=Q_{\rm time}-M_{\rm time}$, dobijemo JF1. Prva derivacija testa nema atom na $g=F$. Integracijom JF1 protiv $W_0$ dobivamo JF2 s pozitivnim završnim rubom i $W_0(0)=0$. Ključan je drugi redak
$$
 \begin{aligned}
 \Gamma(T)&=\int_0^T w\int R_{\rm rem}\,dt+w(T)(E_F-E_{\bar F})(T)
 =\mathcal P-\mathcal Q+\mathcal D-P_m,\\
 \mathcal P-\mathcal Q
 &=\int_0^T w(A_F-v_F)\,dt
 =w(T)E_F(T)-E_F(0)-\int_0^T E_F\,dw\ \ge -E_F(0).
 \end{aligned}                                                     \tag{R2}
$$
Dakle negativni vremenski kvadrat može **neto** pokriti najviše $E_F(0)$ iz $\mathcal D$ nakon uključivanja svih navedenih povrata. Memorija je nenegativna. Na nepotpunom povratu prvi redak vrijedi jer $dw$ živi na $Z=M$ i početna razlika je nula. Dodavanje $w(T)(E_F-E_{\bar F})$ na desnu stranu ponovno bi naplatilo isti rub. Na intervalu $[a,T]$ uzima se razlika vrijednosti na oba kraja, uključujući $-W_0(a) A_F(a)$ u (R1) i $-w(a)E_F(a)$ u drugom retku (R2).

Provjera s drugim rubom daje $\int_0^T w A_F=W_0(T)A_F(0)+\int_0^T(W_0(T)-W_0)A_F'$. Tu je predznak uz $Q_{\rm time}$ pozitivan. To je alternativni račun istog integrala.

## 2. Donja cijena iz dvaju susjednih toplinskih intervala

Za ovaj odjeljak uzmimo jedinice $k_0=Z_0/\nu^2$, $t_d=1/(\nu k_0^2)$, brzinu $\nu k_0$ i akceleraciju $\nu^2 k_0^3$. U njima su $\nu=Z_0=1$, $M=X$, $Q_{\rm time}$ u jedinicama $\nu^2/t_d^2$ i $\mathcal Q$ u jedinicama $\nu^2$. Konstante su uniformne po rezu. Uzmimo proizvoljno velik prvi doseg $Z(t)=X$. U cijeloj prošlosti vrijedi
$$
 \|G\|_1\le\sqrt{U_0 X},\qquad
 \|G\|_{3/2}\le C X,\qquad
 b+F\le C_{\rm data} X^{3/2}.
$$
Za zadnju procjenu na dosegu je $Z'\ge0$, pa $A_2\le C X^3$ po interpolaciji iz [CORE §2](../CORE.md). Slijedi $U(s)\ge U(t)\ge X^2/A_2(t)\ge c/X$ za $s\le t$. Eksponenti u F daju $7/5$ i $5/4+1/4$. Nema pretpostavke o donjoj granici $U_*$.

**Dva prošla vremena.** Fiksirajmo mali $\alpha>0$. Postoji $h\in[\alpha/X,2\alpha/X]$ za koji je
$$
 Z(t-h)+Z(t-2h)=o_\alpha(X).
$$
Naime, sredina lijeve strane u h najviše je $\frac{3X}{2\alpha}\int_{t-4\alpha/X}^{t}Z(s)ds=o_\alpha(X)$ zbog kinetičke jednakosti. Za velike dosege oba su vremena pozitivna. Oduzmimo Duhamelove formule na dva intervala iste duljine. Dobivamo egzaktno
$$
 u(t)=(I+H_h)u(t-h)-H_hu(t-2h)
 -\mathbb P\int_0^h H_r\,[G(t-r)-G(t-h-r)]\,dr.                    \tag{R3}
$$
Prva dva člana u normi gradijenta daju $o_\alpha(\sqrt X)$. Prema tome integral mora dati barem $(1-o_\alpha(1))\sqrt X$ u toj normi. Leray komutira s toplinom i gradijentom, pa ga pri gornjoj procjeni držimo ispred cijelog integrala i primjenjujemo kontrakciju u $L^2$.

**Visoke akceleracije.** Neka $\lambda=2\sup_{s\le t}(F(s)+b)$ i neka je $0\le\chi\le1$ glatka, nula do 1 i jedinica od 2. Na oba intervala držimo $\lambda$ fiksnom. Stavimo
$$
 B_\lambda=\chi(g/\lambda)\sqrt g\,e,\qquad
 G=|B_\lambda|B_\lambda+G_{\rm lo}.
$$
Nula se proširuje kroz $g=0$. Na nosaču derivacije je $g\ge\lambda$, $l\ge\log2$ i $g+b\le 2g$. Radijalna derivacija amplitude po g je $O(1/\sqrt g)$, uključujući odsječak $[\lambda,2\lambda]$. Stoga
$$
 \|\partial_s B_\lambda\|_2^2\le C Q_{\rm time}(s),\qquad
 \|G_{\rm lo}\|_2^2\le 2\lambda\|G\|_1\le C X^2 .
$$
Druga ocjena uz $\|\nabla H_r\|_{2\to2}\le C r^{-1/2}$ daje najviše $C X\sqrt h\le C\sqrt{\alpha X}$ za niski dio u (R3).

Neka $B_*=B_\lambda(t-h)$ i
$$
 D(x)=\sqrt{2h}\left(\int_{t-2h}^t|\partial_s B_\lambda(s,x)|^2 ds\right)^{1/2},
 \qquad q=h\int_{t-2h}^t Q_{\rm time}(s)\,ds.
$$
Vrijedi $\|D\|_2^2\le Cq$, $\|B_*\|_3\le C\sqrt X$. Razlika dvaju visokih dijelova u (R3) u svakoj je točki najviše $C(|B_*|D+D^2)$ jer se oba B razlikuju od $B_*$ za najviše D.

**Dijagonala.** Za $0<r<r_0=\eta/X^2$ koristimo izravno $\||B_\lambda| B_\lambda\|_{3/2}\le C X$ i $\|\nabla H_r\|_{3/2\to2}\le C r^{-3/4}$. Trošak je najviše $C\eta^{1/4}\sqrt X$. Za velike X vrijedi $r_0<h$. Na ostatku za $D^2$ koristimo $\|\nabla H_r\|_{1\to2}\le C r^{-5/4}$, pa je doprinos najviše $C\eta^{-1/4}\sqrt X q$. Za $|B_*|D$ integriramo najprije apsolutnu jezgru. Ako je $p_r$ toplinska jezgra, onda
$$
 \int_0^\infty |\nabla p_r(y)|dr=C|y|^{-2},\qquad
 \||y|^{-2}*(|B_*|D)\|_2
 \le C\||B_*|D\|_{6/5}\le C\sqrt X\sqrt q .
$$
To je Hardy–Littlewood–Soboljevljeva nejednakost reda jedan u tri dimenzije. Zajednička prostorna majoranta izbjegava logaritamski gubitak koji bi proizvela integracija operatorske norme $r^{-1}$.

Dijeljenjem s $\sqrt X$ dobivamo
$$
 1\le o_\alpha(1)+C\sqrt\alpha+C\eta^{1/4}
            +C\sqrt q+C\eta^{-1/4} q .
$$
Prvo fiksiramo dovoljno mali $\eta$, potom bilo koji dovoljno mali $\alpha$, zatim pustimo X rasti. Slijedi $q\ge c>0$ s istim c za sve te $\alpha$. Na tim intervalima $W_0$ je odozdo omeđen pozitivnom konstantom iz fiksnog ranog prefiksa. Dakle $\liminf\mathcal Q(t)/X\ge c'/\alpha$. Možemo poslati $\alpha\downarrow0$. Na svakom kasnijem rezu T uzmemo prvi doseg $X(T)$ i koristimo monotonost $\mathcal Q$. Time se dobiva prva tvrdnja i usred pada.

### Kratki interval prije brzog kontakta

Na kasnom rastućem rekordu s $d=\nu^3 Z'/(2Z^3)\ge\delta>0$ dobivamo jaču lokalnu tvrdnju
$$
 \int_{t-R_\delta/(\nu k^2)}^t Q_{\rm time}(s)\,ds
 \ge c_\delta\nu^3 k^2,\qquad k=Z(t)/\nu^2 .
$$
Posebno je $\mathcal Q(t)/\nu^2\ge c_{\delta,\rm data}X(t)^2$ na tim kontaktima. Ovdje $\delta$ ostaje fiksan.

Za provjeru uzmimo **rekordne** jedinice s k umjesto $k_0$ i terminalnim vremenom 0. Tada je $\|\nabla u(0)\|_2=1$, $d=\langle Lu(0),v(0)\rangle$. Za bilo koji fiksan $R\ge1$ i dovoljno velik X uniformno su omeđeni $\|v(-R)\|_2$, $\|G\|_\infty$, $\|Lu\|_2$, $\|L^2u\|_2$ na potrebnim vremenima. To slijedi iz [zaglađivanja](../../record_price/README.md#uniform-analytic-radius-in-record-units) restartom na kratkom intervalu prije svakog vremena, uz $\|\nabla u\|_2\le1$. Konstante su iste za sva R kad stane potrebna prošlost. U tim jedinicama $\lambda=O(X^{-3/2})$. Rastavimo G kao gore i zovimo visoki dio $G_{\rm hi}$. Tada
$$
 \|G_{\rm lo}\|_2^2\le (2\lambda)^{1/2}\|G\|_{3/2}^{3/2},
 \qquad \|\partial_s G_{\rm hi}\|_2^2\le C Q_{\rm time}(s).
$$
Druga nejednakost slijedi iz $G_{\rm hi}=|B_\lambda|B_\lambda$ i ograde u supremumu. Sada sparimo
$$
 v(0)=H_R v(-R)-\int_{-R}^0 H_{-s}\mathbb P G_s\,ds
$$
s $Lu(0)$. Stari član je $O(R^{-1/2})$ pomicanjem gradijenta na toplinu. Za niski dio integriramo po s po dijelovima. Oba ruba i integral koštaju $O((1+R)\lambda^{1/4})$ uz testove $H_{-s}Lu(0)$ i $H_{-s}L^2u(0)$. Za visoki dio koristimo $\int_0^R\|H_r Lu(0)\|_2^2 dr\le1/2$ iz Fourierova množitelja. To je norma testa. Slijedi
$$
 \delta\le C R^{-1/2}+C(1+R)\lambda^{1/4}
              +C\left(\int_{-R}^0 Q_{\rm time}\right)^{1/2}.
$$
Sada fiksiramo dovoljno velik $R_\delta$, zatim dovoljno velik X. Vraćanje jedinica daje tvrdnju. Na tom kratkom intervalu ne pretpostavljamo da je svaki trenutak rekord.

## 3. Kolika pogreška može ostati

Vraćamo se u fizičke jedinice. Čak i bez hipotetske singularnosti vrijedi
$$
 -E_F(0)\le\mathcal P-\mathcal Q\le C_{\rm data}\nu^2\sqrt X,
 \qquad \Gamma(T)\le C_{\rm data}\nu^2\sqrt X+\mathcal D(T).       \tag{R4}
$$
Naime $E_F\le\int g\log(1+g/b)$. Uz $\mu=\int g$ upotrijebimo $1+x\le(1+\sqrt x)^2$ i Jensen s mjerom $g\,dx/\mu$. Dobivamo
$$
 E_F\le 2\mu\log\left(1+\frac{\int g^{3/2}}{\sqrt b\,\mu}\right)
 \le C_{\rm data}\nu^2\sqrt X(1+\log X).
$$
Prvi izraz raste po $\mu$ za fiksan brojnik, $\mu\le\sqrt{U_0 Z}$ i $\int g^{3/2}\le C Z^{3/2}$. Slučaj $\mu=0$ je neposredan. Za memoriju iz (R2) koristimo $-dw=w^2d\ell$ i $\int_0^{\log X}e^{y/2}(1+y)^{-1}dy\le2\sqrt X$. To dokazuje (R4), posebno
$$
 \left|\frac{\mathcal P}{\mathcal Q}-1\right|=o(X^{-1/2})
$$
na grani iz §2. Ovaj relativni rezultat uključuje $-\int wv_F$. Izostavljanje tog člana mijenja tvrdnju.

Za puni ostatak vrijedi i sljedeća **gruba** ocjena na svakom prefiksu. Po [CORE §4](../CORE.md) zamijenimo F u entropijskoj gornjoj usporedbi s $C_0=b_1X^{2/5}+b_2(U_0/U)^{1/4}$. Upravo u prijelazu
$$
 \int w q_{C_0}\ \le\int w|q_{C_0}|
 \le C\nu^2\int(a^{1/4}+\sqrt a)\,d\tau
$$
gubi se predznak. Ovdje $a=\nu^4 A_2/Z^3$, $d\tau=Z^2dt/\nu^3$. Da ne izgubimo donji rub usred pada, stavimo $\theta=Z/(Z+Z_0)$ i $p_*=\nu^3\langle\Delta u,G\rangle/Z^3$. Tada $d\log(1+Z/Z_0)=2\theta(p_*-a)d\tau$. Zbog $p_*\le C a^{3/4}\le a/2+C'$ i početnog $\log 2$,
$$
 \int_0^T\theta a\,d\tau\le\log 2+C\int_0^T d\tau,\qquad
 \int_0^T\theta^{-1}d\tau=\int_0^T d\tau+\frac{Z_0}{\nu^3}\int_0^T Z\,dt .
$$
Cauchy za $\sqrt a=\sqrt{\theta a}/\sqrt\theta$, $a^{1/4}\le1+\sqrt a$ i kinetička jednakost daju za svaki T
$$
 \boxed{\Gamma(T)/\nu^2\le C_{\rm data,T_*}\left(1+\int_0^T Z^2\,dt/\nu^3\right).}
$$
Račun koristi samo prošlost. Na hipotetskoj grani iz §2 dominirana konvergencija uz $Z(s)^2/X(T)\le Z_0 Z(s)$ za $s\le T$ daje $\int_0^T Z^2dt=o(X(T))$. Iz (R2), $P_m\le C_{\rm data}$ i $\mathcal D\ge0$ slijedi $|\Gamma|+\mathcal D=o(\nu^2 X)$. Ovdje nema uniformne log-log ograde.

## 4. Pomak praga, skok na povratku i rez na samom skoku

Postoji i provjera bez razdvajanja $M_{\rm time}$. Entropija kao funkcija para $(G,F)$ ima na aktivnom skupu derivacije $(\phi,-(g-F)/(F+b))$. U smjeru $(G_t,F')$ njezin je integrirani Hessian
$$
 Q_{\rm rel}=\int_{g>F}\left[
 \frac{(g_t-(g+b)F'/(F+b))^2}{g+b}+g l |e_t|^2\right].
$$
Na kompaktnom glatkom prefiksu $F'$ ima ograničenu varijaciju. Doista $M(t)=\sup_{0\le r\le1} Z(rt)$ je semikonveksna jer sve druge derivacije u t u toj familiji imaju zajedničku donju ogradu. Glatka funkcija od $(M,Z,U)$ uz $U>0$ zato ima BV derivaciju. Kako je $S_F'=\int_{g>F}(g_t-F')$ gotovo svuda, u smislu mjera
$$
 d(A_F-v_F)=(-\langle J,V_F\rangle+2 C_v+Q_{\rm rel})\,dt-h_F\,dF'.
$$
S desno neprekidnim predstavnikom za $F'$ te unutarnjim atomima na $(0,T)$ dobiva se
$$
 \mathcal P-\mathcal Q=W_0(T)(A_F(T)-h_F(T) F'(T-))
 +\int_0^T W_0(\langle J,V_F\rangle-2 C_v-Q_{\rm rel})\,dt
 +\int_{(0,T)} W_0 h_F\,dF'.                                      \tag{R5}
$$
Ako je T povratak s pozitivnim $Z'$, skok je $\Delta F'=\partial_M F\, Z'(T)>0$ pri dolasku iz $Z<M$. Uključimo li atom na T u zadnji integral, koristimo $F'(T+)$ u rubu. Promjene $+W_0h_F\Delta F'$ i $-W_0h_F\Delta F'$ točno se poništavaju. Bez desnog nastavka koristimo napisanu verziju. Za rez usred pada ostaje stvarni $F'$ s $M'=0$. Dokaz iz §2 koristi izvorni $Q_{\rm time}$, ne zamjenjuje ga s $Q_{\rm rel}$.

## 5. Koliko ostane od Gramova člana u JF4

Za fiksan t neka su $Y(s)=L H_{t-s}u(s)$, $B(s)=L H_{t-s}N(s)$ i $C(s)=L H_{t-s}(N_t+\nu LN)(s)$. Tada $Y'=B$, $B'=C$. Ovdje je
$$
 N_t+\nu LN=-\mathbb P(G_t+\nu LG)
 =-\mathbb P\operatorname{div}
 \left[N\otimes u+u\otimes N-2\nu\sum_i\partial_i u\otimes\partial_i u\right].
$$
To je isti $G_t$ kao u §1. U ovom sparivanju test je solenoidalan. Samo se tu može ispustiti gradijent tlaka. Deriviranjem $Q(s,t)=\langle B,Y\rangle$ dobivamo JF3, a u JF4 je rub $+t Q(0,t)$.

Neka je $Y_0=Y(0)$ i $D_t^Y=Y(t)-Y_0$. Odvojimo dva dijela povrata već u JF3. Integracija po dijelovima daje
$$
 \begin{aligned}
 t Q(0,t)+\int_0^t(t-s)\langle C,Y_0\rangle\,ds
 &=\langle D_t^Y,Y_0\rangle,\\
 \int_0^t(t-s)\big[\|B\|_2^2+\langle C,Y-Y_0\rangle\big]ds
 &=\int_0^t\langle B,Y-Y_0\rangle ds=\tfrac12\|D_t^Y\|_2^2.
 \end{aligned}                                                    \tag{R6}
$$
Točno je i poništenje fluktuacije oko srednjeg donora. Za $t>0$ uz $R(s)=Y(s)-Y_0-sD_t^Y/t$ imamo $R(0)=R(t)=0$, $R''=C$, pa $\int_0^t(t-s)(\|B-D_t^Y/t\|^2+\langle C,R\rangle)ds=0$. Nema pretpostavke da je sam $\langle C,Y\rangle$ uvijek negativan.

Množenjem (R6) s $2\nu^4 Z(t)^{-3} d\ell(t)$ do istog reza dobivamo
$$
 \boxed{\left|\mathcal W(T)/\nu^2-
 \int_{[0,T]\cap\mathcal R}\frac{\nu^4}{Z^3}\|D_t^Y\|_2^2\,d\ell\right|
 \le\frac43 C_S^2\sqrt{a_0}+\frac23 a_0,\qquad
 a_0=\nu^4 A_2(0)/Z_0^3 .}                                         \tag{R7}
$$
Doista $a_{\rm in}\le a_0 e^{-3\ell}$ i $a\le C_S^4$ na rastućim rekordima. Apsolutna vrijednost miješanog člana po $d\ell$ omeđena je s $2\sqrt{a_{\rm in}}(\sqrt a+\sqrt{a_{\rm in}})$. Preko $\ell\ge\ell_0$ ista ograda ima faktore $e^{-3\ell_0/2}$ i $e^{-3\ell_0}$. Pretpostavljen je $A_2(0)<\infty$, a uz kasniji glatki početak čuva se raniji rub.

Dakle potpisana povratna sila i Gramov član nakon centriranja ostavljaju upravo kvadrat novog polja. Na rastućim rekordima miješani dio s početnim poljem ima konačnu apsolutnu cijenu. Po [(19)](../INCREMENTS.md) novi kvadrat nosi barem $c\sum_{j<J}B_j^{-4/3}-C_{\rm data}$. Trošak $\mathcal W$ ne pribraja se $\Gamma$.

## 6. Jedini preostali cilj za svaki T

Iz (R2) i ograničenosti $P_m$ tražena ograda za $\Gamma$ ekvivalentna je, do promjene podatkovne konstante, nejednakosti
$$
 \boxed{\quad w(T)E_F(T)+\int_0^T E_F w^2\,d\ell
           +\int_0^T w(D_{r,F}+D_{a,F}/4)\,dt
 \ \le\ C_{\rm data,T_*}\nu^2[1+\log(1+\log X(T))].\quad}       \tag{R8}
$$
Konstanta je neovisna o rezu, broju prolazaka i budućem rekordu. Ekvivalentno na lijevoj strani stoji $\mathcal P-\mathcal Q+E_F(0)+\mathcal D$. **Otvoreno.** Velik negativni kvadrat iz JF2 ima gotovo jednako velik zajednički povrat. Razlika ne daje proizvoljno velik negativni saldo za $d_F$. Čak i na samim rekordnim završecima (R4) ne doseže traženi red. Neovisna sublinearna ograda toplinskog rada također ostaje otvorena.
