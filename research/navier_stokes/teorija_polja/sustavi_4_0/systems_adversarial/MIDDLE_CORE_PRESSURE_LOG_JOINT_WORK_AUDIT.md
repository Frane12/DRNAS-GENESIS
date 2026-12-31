# DRNAS · Tlak, logaritamski saldo i zajednička obnova

**GLOBAL REGULARITY — OPEN.** Neovisni nastavak [5dea41df](MIDDLE_CORE_DIRECTIONAL_ALIGNMENT_RENEWAL_DEFICIT.md) i [168f8d20](MIDDLE_CORE_MAXIMAL_ALIGNMENT_PRESSURE_COMPATIBILITY.md), uz noviji [fiksni centar](MIDDLE_CORE_A_LOG2_FIXED_CENTER_BERNOULLI_GATE.md) i [suprotne faze iste sfere](MIDDLE_CORE_A_SAME_FLUID_OPPOSED_POISSON_PHASE.md). Prilozi iz zadatka nisu bili dostupni, pa su identiteti provjereni iz zadanih definicija. [Egzaktne i numeričke provjere](pressure_log_audit/README.md).

**Glavni rezultat pod uvjetom A.** Na svakoj hipotetskoj konačnoj singularnoj putanji s jednoliko omeđenim rekordnim satom $X_j=R_jm_j/\nu^3$ vrijedi $\Phi(t)\asymp_M\nu^2R_j$ na cijelom kasnom intervalu prvih dosega. Za njezin stvarni jedinstveni tlak slijedi strog prosječni jaz iznad $\log2$ te strogi prag $408611/5625+\delta_M$ na zajedničkom pozitivnom skupu. Iz punog 3DNS sustava **nije** izvedena tražena gornja ograda prosječnog rada. Posebno je važno da idealni geometrijski gubitak iz 5dea41df nije drugi raspoloživi račun disipacije.

## 1. Oznake i audit predznaka

Na stvarnom glatkom prefiksu neforsirane jednadžbe na $\mathbb R^3$, s $\nu>0$, koristimo definicije iz zadatka. Projekcija $\Pi$ je ortogonalna Lerayeva projekcija, $Q=I-\Pi$. Skalarni produkti su realni i prostorni. Za $[u]_\times x=u\times x$ te dovoljno glatka brzo opadajuća solenoidalna polja vrijedi
$$
\|Y\|_2^2=A/2,\quad \langle Y,T\rangle=-5P/4,\quad
\langle Y,H\rangle=-P/2,\quad
\boxed{\langle T,H\rangle=(\|c\|_2^2-G)/4.} \tag{1}
$$
Ovo su globalni identiteti. Zadnji vrijedi i točkasto. Prvi slijedi Parsevalom i $\operatorname{div}\omega=0$. Za treći trag $Y$ je nula, pa $\langle Y,H\rangle=\int Y_{ij}u_i\omega_j$. Jedan član nestaje po $\operatorname{div}u=0$, a integriranje drugog daje $-P/2$. Za drugi smo neovisno provjerili **svih šest permutacija generičke Fourierove trijade** s proizvoljnim valovima $p+q+r=0$ i transverzalnim amplitudama. [SymPy provjera](pressure_log_audit/triad_symbolic.py) dokazuje polinomski identitet na generičkoj trijadi, a gustoća daje integralni rezultat. [Drugi audit](pressure_log_audit/exact_audit.py) koristi dvije pune racionalne 3D Fourierove konfiguracije, bez odrezivanja generiranih međumodova. Negacija zadnjeg predznaka pada na oba primjera.

Za uvid u sve koeficijente uvedimo $C_0=\|c\|_2^2$ i $I=\langle c,g\rangle$. Integracijom po dijelovima i vektorskim identitetom $g-c=u\times\omega$ dobiva se
$$
 D=C_0+3G+W-4I,\qquad
 16\|T\|_2^2=15D-43G-13C_0-7W,
$$
$$
 4\|H\|_2^2=D-G+C_0+\tfrac53W,\quad
 4\langle T,H\rangle=C_0-G,\quad
 \langle b,g\rangle=-I,\quad \langle F,b\rangle=0. \tag{2}
$$
Član $W$ u prvoj jednakosti proizlazi iz $|u\times\omega|^2=|u|^2|\omega|^2-(u\cdot\omega)^2$. Njegovo ispuštanje kvari koeficijente kvadrata. Oznaka $D=\langle q,Lu\rangle=\int |u|^2|\nabla u|^2+2G$ je nenegativna. Ona nije zaštićeni $D_3$.

## 2. Egzaktni kvadrat i jedno polje

Neka su $s,\theta,d,\gamma,\ell,\eta,\beta,k$ kao u zadatku. Uvrštavanje (2) i Helmholtzovih ortogonalnosti daje za svaki $d\ne0$ identitet
$$
 D=8\theta\|T+sH\|_2^2+d\|F\|_2^2+\eta W
 +d\|b-\gamma g\|_2^2+\ell G. \tag{3}
$$
Pretpostavke $d>0,\ell\ge0,\eta\ge0$ potrebne su za nenegativnost članova, ne za samu jednakost. Simbolički je provjeren opći $s,\theta$, a zatim bez zaokruživanja
$$
 s=-\tfrac16,\quad\theta=\tfrac{93}{400},\quad k=\tfrac{14}{3},\quad
 d=\tfrac{269}{300},\quad\gamma=\tfrac{454}{269},\quad
 \ell=\tfrac{219}{6725},\quad\eta=\tfrac8{225},\quad\beta=\tfrac{149}{25}.
$$
Kod je sačuvao i točne razlomke na primjerima. Za $f=\Pi q$, $h=Qq$, $K=\|f\|_2^2$, $B=\|h\|_2^2$, $v=-c-\gamma g$ vrijedi $\langle q,g\rangle=0$, jer je $q\cdot g=u\cdot\nabla(e^2)$. Tako
$$
 \langle f,v\rangle=J,\qquad \langle h,v\rangle=-J,\qquad
 r=\frac{Bf-Kh}{K+B},\qquad \|r\|_2^2=\chi=\frac{KB}{K+B},\qquad
 \langle r,v\rangle=J. \tag{4}
$$
Ako je $K+B=0$, uzimamo $\chi=r=0$. Ako je jedan od $K,B$ nula, (4) prisiljava $J=0$ i $r=0$. Ne uvodi se zaseban tlak za dvije projekcije. Dovršavanje kvadrata daje
$$
 \mathscr J=J-d\nu\|v\|_2^2-\ell\nu G
 =\frac{\chi}{4d\nu}-d\nu\left\|v-\frac{r}{2d\nu}\right\|_2^2-\ell\nu G. \tag{5}
$$
### 2.1. Istodobne ortogonalnosti uklanjaju dodatni dio $\chi$

Iz $v=u\times\omega-(1+\gamma)g$, $\operatorname{div}u=\operatorname{div}\omega=0$ i $\int q\cdot c=\int q\cdot g=0$ imamo **istodobno**
$$
 \langle v,u\rangle=\langle v,\omega\rangle=\langle v,q\rangle=0,
 \qquad \langle r,q\rangle=0.
$$
Neka je $r_*=(I-P_{\operatorname{span}\{u,\omega,q\}})r$, $\chi_*=\|r_*\|_2^2$. Tada $J=\langle r_*,v\rangle$, $0\le\chi_*\le\chi$ i vrijedi jači **točan** kvadrat
$$
 \boxed{\mathscr J=\frac{\chi_*}{4d\nu}
 -d\nu\left\|v-\frac{r_*}{2d\nu}\right\|_2^2-\ell\nu G.} \tag{5a}
$$
Nije dodat novi gubitak na lijevu stranu. Raniji i novi kvadrat samo su dva prikaza iste veličine.

Za mjerljiv i degenerirano siguran izračun pišimo $Q_6=K+B=\|q\|_2^2$, $\sigma=(\langle q,u\rangle,\langle q,\omega\rangle)^T$ i
$$
 \mathsf M=\begin{pmatrix}\|u\|_2^2&\langle u,\omega\rangle\\
 \langle u,\omega\rangle&\|\omega\|_2^2\end{pmatrix}
 -\frac{\sigma\sigma^T}{Q_6}.
$$
Za $Q_6>0$ to je Gramova matrica projekcija $u,\omega$ na $q^\perp$. Ona je pozitivno semidefinitna i
$$
 \boxed{\chi-\chi_*=\left(\frac B{K+B}\right)^2\sigma^T\mathsf M^\dagger\sigma,\quad
 \sigma=\begin{pmatrix}4L_4\\\int |u|^2(u\cdot\omega)\end{pmatrix}.} \tag{5b}
$$
Ovdje $\mathsf M^\dagger$ znači Moore–Penroseov pseudoinverz. Vektor skalarnih produkata automatski leži u prostoru slike Gramove matrice, i pri višestrukim ili nultim svojstvenim vrijednostima. Na $Q_6=0$ obje su strane nula. Formula uključuje ukupni helicitet $\langle u,\omega\rangle$ i kubični helicitet u $\sigma$, bez dijeljenja determinantom. Egzaktno je provjerena na dva različita polja u [racionalnom auditu](pressure_log_audit/exact_audit.py). Čak i samo uklanjanje brzine daje
$$
 \chi-\chi_*\ge
 \frac{(4L_4)^2[B/(K+B)]^2}{\|u\|_2^2-(4L_4)^2/(K+B)}
$$
kad je nazivnik pozitivan. Kod nultog nazivnika vektor u projekciji je nula i cijeli se pribrojnik čita kao nula. Ovo pokazuje strogo poboljšanje ako je $B>0$ i polje je nenulto. Sama stroga točkasta razlika ne daje uniforman omjer ili kumulativni jaz.

**KONTRATEST uniformne frakcije.** Na torusu uzmimo stvarne solenoidalne podatke $u_\varepsilon=(\sin y,\varepsilon\sin x,0)$. Kod $\varepsilon=0$ kubično polje je $q=(\sin^3y,0,0)$ i $B=0$. Za mali nenulti $\varepsilon$ vrijedi $B=\Theta(\varepsilon^2)$ jer je prvi član $\operatorname{div}q=\varepsilon\sin x\sin2y+O(\varepsilon^2)$. Matrica $\mathsf M$ je u nuli pozitivno definitna. Zato je $(\chi-\chi_*)/\chi=O(\varepsilon^2)\to0$. [Egzaktne racionalne vrijednosti](pressure_log_audit/gram_counter.json) za $\varepsilon=10^{-1},\ldots,10^{-4}$ ne koriste plutajući zarez do prikaza omjera.

Isto ruši uniformnu frakciju nad glatkim kompaktno podržanim poljima na $\mathbb R^3$. Za fiksni $\varepsilon$ periodičko polje ima periodički potencijal. Uzmimo njegov spori kompaktni odsječak kao u §6.3, s prijelaznom ljuskom relativnog volumena $\delta$. Kubično periodičko polje ima konačan spektar odvojen od nule. Komutator njegove spore ovojnice s Lerayevim Fourierovim simbolom ima $L^2$ normu $O_\delta(\mathcal R^{1/2})$, dok su osnovne norme reda $\mathcal R^{3/2}$. Kvocijenti Grama zato pri $\mathcal R\to\infty$ odstupaju od periodičkih za $O_\varepsilon(\delta)$, a zatim dijagonalno možemo pustiti $\delta\downarrow0$ i $\varepsilon\downarrow0$. Svaki dobiveni podatak generira stvarnu lokalnu neforsiranu NS putanju. Ovo ne konstruira singularnost ni beskonačnu obnovu.

Iz (1), $\langle Y,T+sH\rangle=-kP/4$ i $\beta-d=\theta k^2$ slijedi
$$
 \Phi=L_4+4(\beta-d)\nu^2Z,\quad
 \mathcal D=8\theta\|T+sH+k\nu Y\|_2^2+\eta W,\quad
 \boxed{\Phi'+\nu\mathcal D=\mathscr J.} \tag{6}
$$
Pri širenju kvadrata član $-4(\beta-d)\nu^2Z'$ poništava derivaciju dodatka u $\Phi$. Disipacija se pojavljuje jednom, u egzaktnoj jednakosti. Stoga je na $\Phi>0$
$$
 (\log\Phi)'=\frac{J-d\nu\|v\|_2^2}{\Phi}
 -\frac{\nu(\mathcal D+\ell G)}{\Phi}. \tag{7}
$$

## 3. Uniformna $L_4$ ograda na cijeloj grani A

Neka je $a$ regularno početno vrijeme, $Z(a)>0$, $R_j=2^jZ(a)$, $t_j$ prvi doseg $R_j$, $I_j=[t_j,t_{j+1}]$, $m_j=\int_{I_j}Z$. Hipoteza **A** znači da za sve dovoljno velike $j$ vrijedi $X_j=R_jm_j/\nu^3\le M$ i da hipotetski $t_j\uparrow T_*<\infty$. Na bilo kojem trenutku cijelog $I_j$, uključujući padove,
$$
 c_M R_j\le Z(t)\le2R_j,\qquad |I_j|\le C_M\nu^3/R_j^2. \tag{8}
$$
Gornja ograda je iz prvog dosega. Za donju integriramo $(-1/Z)'\le C Z/\nu^3$ od proizvoljnog $t\in I_j$ do $t_{j+1}$. Poslije dovoljno ranog regularnog vremena vrijedi i stvarna zaglađujuća ograda
$$
\|u(t)\|_\infty\le C R_j/\nu,\qquad t\in I_j. \tag{9}
$$
Primjerice, prethodni rekord traje barem $c\nu^3/R_j^2$ po $Z'\le C\nu^{-3}Z^3$, a na prethodnom prozoru $Z\le2R_j$. Reskalirajmo taj prethodni prozor na jediničnu viskoznost i jednoliko omeđen $\|\nabla u\|_2$. Enstrofijska nejednakost na prozoru daje jednoliku integralnu ogradu na $A$. Izaberemo raniji presjek s omeđenim $A$, a zatim iz diferenciranja $A$ i procjene $\int|\nabla u||\nabla^2u|^2$ dobivamo $A'+\|\nabla\Delta u\|_2^2\le C Z^2 A$. Gronwall daje jednoliko omeđeni $A$ u kasnijem dijelu prozora. Agmonova nejednakost $\|u\|_\infty\le C\|\nabla u\|_2^{1/2}\|\Delta u\|_2^{1/2}$ i povratak fizičkih jedinica daju (9). Ovo je neovisna rekonstrukcija koraka iz [prethodnog izvoda](MIDDLE_CORE_SIGMA_PHASE_PRESSURE_COMMON_BLOCK_GATE.md). Ne koristi se buduća ograda ni pozitivnost $Z'$.

**DOKAZANO, pod A.** Postoje univerzalne po putanji konstante $0<c_M<C_M<\infty$ ovisne samo o $M$, te početni indeks $j_0$ koji može ovisiti o podacima, takvi da
$$
 \boxed{c_M\nu^2R_j\le\Phi(t)\le C_M\nu^2R_j
 \quad(t\in I_j,\ j\ge j_0).} \tag{10}
$$
Donja granica slijedi iz (8) i pozitivnog $4(\beta-d)$. Za gornju koristimo puni pasivni propagator $U(t,s)$ za $\partial_t+u\cdot\nabla-\nu\Delta$ i **cijeli** stvarni gradijent tlaka $b$:
$$
 u(t)=U(t,a)u(a)-\int_a^t U(t,s)b(s)\,ds,\quad
 \|U(t,s)f\|_4\le C[\nu(t-s)]^{-3/8}\|f\|_2. \tag{11}
$$
Ova $L^2\to L^4$ ograda slijedi iz $\operatorname{div}u=0$, skalarne energetske jednakosti i Nashove odnosno Soboljevljeve nejednakosti. Konstanta ne ovisi o driftu. Primjenjuje se komponentno. Stari podatak ima $\|U(t,a)u(a)\|_4\le\|u(a)\|_4$. Za $s\in I_i$ projekcija tlaka, (8) i (9) daju
$$
 \|b(s)\|_2\le\|c(s)\|_2
 \le\|u(s)\|_\infty\sqrt{2Z(s)}\le C R_i^{3/2}/\nu. \tag{12}
$$
Na cijelom ili djelomičnom $I_i$ integral jezgre $(t-s)^{-3/8}$ ne prelazi $C|I_i|^{5/8}$. Doprinos pojedinog kasnog izvornog intervala u (11) zato je najviše $C_M\nu^{1/2}R_i^{1/4}$. Geometrijski zbroj svih $i\le j$ daje
$$
 \|u(t)\|_4\le C_{a,\nu,M}+C_M\nu^{1/2}R_j^{1/4},\qquad
 L_4(t)=\tfrac14\|u(t)\|_4^4\le C_M\nu^2R_j
$$
za dovoljno kasne $j$. Rani regularni dio povijesti uključen je u $C_{a,\nu,M}$. Ta se fiksna vrijednost naposljetku apsorbira u rastući $\nu^{1/2}R_j^{1/4}$, pa konačni $c_M,C_M$ ne ovise o početnom podatku ni o $n$. Ekvivalentno, u (11) možemo započeti u prvom regularnom vremenu nakon kojeg vrijedi A i zadržati tu stvarnu staru brzinu. Ovo je jedinstvena PDE procjena pune putanje, ne pojedinačna pretpostavka o svakom $L_4(t_j)$.

## 4. Logaritamsko teleskopiranje i strogi jaz

Za pune intervale definirajmo upravo tražene $a_j,b_j,c_j$. Na uzastopnih $N$ kasnih rekorda integriranje (7) daje točno
$$
 \sum a_j=\log\frac{\Phi(t_{j+N})}{\Phi(t_j)}
 +\ell\sum b_j+\sum c_j
 =N\log2+O_M(1)+\ell\sum b_j+\sum c_j. \tag{13}
$$
Rani i završni rub jedinstveni su krajevi logaritma. Član $\ell$ mora ostati uz $b_j$. Uključeni su svi negativni povratci jer se integrira preko cijelog $I_j$.

Harmoničko-geometrijska sredina i skalarna Soboljevljeva nejednakost za $e=|u|^2/2$ daju
$$
 \chi\le\frac{K+B}{4}=\frac{\|u\|_6^6}{4},\qquad
 \|u\|_6^6\le C L_4^{3/4}G^{3/4}\le C\Phi^{3/4}G^{3/4}.
$$
Iz (5), Höldera i (8),(10) slijedi za svaki cijeli kasni interval, ili proizvoljan njegov mjerljivi podskup,
$$
 \left[\int_D\frac{J-d\nu\|v\|_2^2}{\Phi}dt\right]_+
 \le C\left(\int_D\frac{\nu G}{\Phi}dt\right)^{3/4}
 \left(\int_D\frac{\Phi^2}{\nu^7}dt\right)^{1/4}
 \le C_M\left(\int_D\frac{\nu G}{\Phi}dt\right)^{3/4}. \tag{14}
$$
Dimenzijski faktor je zadržan. Prvi $C$ uključuje $1/(4d)$ i Soboljevljevu konstantu. Iz (13), konkavnosti $x^{3/4}$ i (14) dobivamo
$$
 \liminf_{N\to\infty}\frac1N\sum_{j=j_0}^{j_0+N-1}b_j
 \ge \delta_M:=\left(\frac{\log2}{C_M}\right)^{4/3}>0,\qquad
 \liminf_{N\to\infty}\frac1N\sum a_j\ge\log2+\ell\delta_M. \tag{15}
$$
Konstanta $C_M$ može se povećati da pokrije sve rubove. Rezultat je uvjetna **nužnost** za hipotetsku singularnu granu A. Sam po sebi ne dokazuje da takva putanja postoji. Jednako vrijedi za podblokove s početkom na bilo kojem dovoljno kasnom rekordu, uz istu pogrešku $O_M(1)$.

### 4.1. Strogi prag na istim vremenima

Neka je $\Lambda=\{\mathscr J>0\}$ i pišimo $b_j^\Lambda=\int_{I_j\cap\Lambda}\nu G/\Phi$. Za blok $n-L\le j<n$, (6),(10) daju
$$
 \sum\int_{I_j\cap\Lambda}\frac{J-d\nu\|v\|^2}{\Phi}
 \ge\sum\int_{I_j}\frac{\mathscr J}{\Phi}
 =\log\frac{\Phi(t_n)}{\Phi(t_{n-L})}+\sum c_j
 \ge L\log2-C_0(M). \tag{16}
$$
Prvi prijelaz zadržava negativnu komplementarnu $\mathscr J$, i na $\Lambda$ također zadržava $\ell G$. Iz (14) na tim istim dijelovima i Jensena postoji fiksni $L_0(M)$ i $b_*(M)>0$ tako da za svaki $L\ge L_0$ i svaki dovoljno kasni $n$ vrijedi
$$
 \sum_{j=n-L}^{n-1}b_j^\Lambda\ge b_*L. \tag{17}
$$
Iz (5),(6), te $\mathscr J\le0$ na komplementu,
$$
 \int_{[t_{n-L},t_n]\cap\Lambda}\frac{\chi}{4d\nu}
 \ge\Phi(t_n)-\Phi(t_{n-L})+\nu\!\int_{t_{n-L}}^{t_n}\!\mathcal D
    +\ell\!\int_{[t_{n-L},t_n]\cap\Lambda}\!\nu G . \tag{18}
$$
Po (10),(17), posljednji član je barem $\ell c_Mb_*L\,2^{-L}\nu^2R_n$. Prvi rub je barem $4(\beta-d)\nu^2R_n$, drugi je najviše $C_M2^{-L}\nu^2R_n$. Zato odaberemo **jedan dovoljno velik, fiksan** $L=L(M)$ tako da $\ell c_Mb_*L>C_M$. Postoje $\delta_M'>0$ i $n_0(M,L)$ za koje je za svaki $n\ge n_0$
$$
 \boxed{\int_{[t_{n-L},t_n]\cap\Lambda}
 \frac{\chi\,dt}{\nu^3R_n}
 \ge16d(\beta-d)+\delta_M'
 =\frac{408611}{5625}+\delta_M'.} \tag{19}
$$
Može se uzeti $\delta_M'=4d2^{-L}(\ell c_M b_*L-C_M)$. Ako se dodano poveća $L$, treba iznova provjeriti izbor konstanti, a ne tvrditi ovaj strogi dodatak za proizvoljan prethodno zadan kratki $L$. U (18) je cijela $\mathcal D$ zadržana jednom, a točan negativni doprinos s $\Lambda^c$ nije odbačen u pogrešnom smjeru.

**Jača nužnost na istim vremenima.** U dokazu (18) i (19) može se svugdje zamijeniti $\chi$ s $\chi_*$ iz (5a), uz potpuno isti fiksni $L$ i $\delta_M'$. Dakle hipotetski slom traži da i nakon uklanjanja brzine, vrtložnosti i kubičnog polja ostane više od $408611/5625+\delta_M'$ ukupne normalizirane zajedničke obnove. Izvorni integral $\chi$ mora uz to pokriti i točnu nenegativnu Gramovu razliku (5b). Ova nužnost još nije gornja ograda i ne isključuje granu A.

## 5. Puni materijalni izvod i potpisani ostatak

Iz $D_tu=-b+\nu\Delta u$, bez lokalne aproksimacije tlaka, dobiva se
$$
 (D_t-\nu\Delta)q=
 -|u|^2b-2(u\cdot b)u-2\nu|\nabla u|^2u
 -4\nu\sum_i(\partial_i e)(\partial_i u)=:\mathcal R. \tag{20}
$$
Posljednji produktni član ne može se izostaviti. Stoga je $q_t=-u\cdot\nabla q+\nu\Delta q+\mathcal R=:\nu\Delta q+\mathcal N$. Projekcije su fiksne, pa
$$
 f_t-\nu\Delta f=\Pi\mathcal N,\quad h_t-\nu\Delta h=Q\mathcal N,\quad
 K'=-2\nu\|\nabla f\|^2+2\langle f,\mathcal N\rangle,\quad
 B'=-2\nu\|\nabla h\|^2+2\langle h,\mathcal N\rangle. \tag{21}
$$
Transport ukupnog $q$ ima nulti globalni rad, ali prijenos između $f$ i $h$ može imati oba predznaka. Za $K+B>0$ definirajmo $\alpha=B/(K+B)$. Tada
$$
 \chi'=\frac{B^2K'+K^2B'}{(K+B)^2},\quad
 \alpha'=\frac{KB'-BK'}{(K+B)^2},\quad
 r_t-\nu\Delta r=\alpha\Pi\mathcal N-(1-\alpha)Q\mathcal N+\alpha'q. \tag{22}
$$
Na nulama se (21) čita bez podjele, a (22) samo na otvorenim skupovima $K+B>0$, ili preko regulariziranih koeficijenata s limesom. Ne deriviramo indikatore povrataka. Promjena Helmholtzova udjela je posljednji član $\alpha'q$, uključujući oba ruba kad se integrira po dijelovima.

Za Bernoullijevo polje i iste $u,p$ vrijedi
$$
 -\Delta p=\partial_i u_j\,\partial_j u_i,\qquad
 J=2\int(p+\gamma e)\,u\cdot\nabla e,\qquad
 v=u\times\omega-(1+\gamma)\nabla e. \tag{23}
$$
Druga jednakost koristi $\int e\,u\cdot\nabla e=0$. I ovdje su pozitivan i negativan rad prostora sačuvani. Diferenciranje korelacije koristi $v_t=-(u_t\cdot\nabla)u-(u\cdot\nabla)u_t-\gamma\nabla(u\cdot u_t)$ i puni $u_t=F-\nu Lu$.

Za jedno konačno razdoblje $[s,T]$ definirajmo pravi adjungirani test $-\psi_t-\nu\Delta\psi=v/\Phi$, $\psi(T)=0$. Integracijom (22) bez pretpostavke predznaka
$$
 \int_s^T\frac{J}{\Phi}dt=\langle r(s),\psi(s)\rangle+
 \int_s^T\!\left\langle
 \alpha\Pi\mathcal N-(1-\alpha)Q\mathcal N+\alpha'q,\psi
 \right\rangle dt. \tag{24}
$$
Izvor $\mathcal N$ uključuje (20), puni stvarni transport i cijelu povijest. Na nepotpunom bloku s drugim testom mora se vratiti i završni rub. U (24) se dva polja i njihov prijenos ne tretiraju kao neovisni rezervoari.

**Točan neplaćeni član.** U dokazu gornje ograde nedostaje neovisna potpisana kontrola desne strane (24), nakon oduzimanja $d\nu\int\|v\|^2/\Phi$. Najmanji eksplicitni izvor je zajednički izraz
$$
 \left\langle\alpha\Pi\mathcal N-(1-\alpha)Q\mathcal N+\alpha'q,\psi\right\rangle,
$$
s rubom $\langle r(s),\psi(s)\rangle$. Nije opravdano izdvojiti samo tlak, samo transport ili samo $\alpha'q$ kao jedinu prepreku jer se međusobno mogu poništavati. Točan četverokut u (5) daje i drugi prikaz istog ostatka, ali bez nezavisne ograde.

Tražena gornja tvrdnja $\liminf_N N^{-1}\sum a_j\le\log2$ bila bi dovoljna za isključenje A uz (15). Ne proizlazi iz (13). Njihovo kombiniranje daje upravo kontradikciju, tako da uporaba te kontradikcije kao dokaza gornje tvrdnje bila kružna. Druga relevantna veličina iz 5dea41df je gubitak u usporedbi s idealnim poravnanjem. On sam ne ograničava nadoknadu iz (24).

**NUMERIČKI.** U zasebnoj [reprodukciji](pressure_log_audit/README.md) četiri pune Galerkinove kontrole imaju tri dovršena udvostručenja. Najgušća kontrola C daje $a_j=-0.01066083,-0.01688719,-0.04658548$. Potpisani rad tlaka je negativan na prvom, a pozitivan na drugom i trećem intervalu. Skup $\Lambda$ prazan je u pohranjenim presjecima i njihovom kubičnom interpolantu. Omjer $\chi_*/\chi$ na C kreće se od 0.71517 do 0.92279. Uključeni su $dt/2$, gušći spektar, pomak mreže i eksplicitna korekcija punog NS reziduala. Ovo su tri konačna rekorda na torusu, bez intervalnog certifikata i bez dokaza o hipotetskom singularnom repu.

## 6. NEMESIS · sedlo, konačni rekordi i cijena sata

Na torusu s prostornim srednjakom i periodom $2\pi$ koristimo puni neforsirani 2D3C predložak
$$
 u=(a e^{-\nu t}\sin y,\;a e^{-\nu t}\sin x,\;w),\qquad
 p=a^2e^{-2\nu t}\cos x\cos y,
$$
$$
 w_t+a e^{-\nu t}(\sin y\,\partial_x+\sin x\,\partial_y)w=\nu\Delta w.
$$
Poissonova jednadžba i obje horizontalne jednadžbe provjerene su simbolički. Za $w(0)=A(\cos x-\cos(x+y))$ nezavisni egzaktni izračun daje $Z(0)=a^2/2+3A^2/4$ i $J(0)=a^3A^2/8>0$. To je stvarni tlak, ne propisani izvor. Ovaj eksplicitni podatak sam ne dokazuje bilo koji broj budućih rekorda.

### 6.1. Zašto isti predložak ne daje zajednički $M$

Za **proizvoljno** periodičko glatko $w(0)$ neka $Z_h=a^2e^{-2\nu t}/2$ i $Z_v=\|\nabla w\|_2^2/2$. Horizontalna deformacija ima normu najviše $ae^{-\nu t}$, pa egzaktna jednadžba vertikalnog gradijenta i nenegativna viskoznost daju
$$
 Z_v'\le2ae^{-\nu t}Z_v,\qquad
 Z'=Z_h'+Z_v'\le2ae^{-\nu t}Z_v\le2aZ. \tag{25}
$$
Prvi Gronwall daje $Z(t)\le Z(0)e^{2a/\nu}$. Ako postoji $N$ dovršenih prvih udvostručenja, nužno je $a/\nu\ge N\log2/2$. Integriranjem zadnje ograde u (25) na **cijelom** $I_j$ vrijedi
$$
 m_j\ge R_j/(2a),\qquad
 R_{N-1}=2^{N-1}Z(0)\ge2^{N-2}a^2.
$$
Zato posljednji sat zadovoljava potpuno eksplicitnu nužnost
$$
 \boxed{X_{N-1}\ge2^{2N-5}(a/\nu)^3
 \ge 2^{2N-8}(N\log2)^3.} \tag{26}
$$
Vrijedi za sve amplitude vertikalnog polja, sve njegove faze, svaki broj padova i svaku pozitivnu viskoznost. Budući da raste u $N$, u ovoj klasi **ne postoji** obitelj s jednim fiksnim $M$ i proizvoljno velikim $N$. Ovo je toruski rezultat u srednjoj normalizaciji, uz fiksni period. Za prostorni integral mijenja se poznati faktor volumena. Nije dokaz za opća trodimenzionalna polja ni za druge 2D3C donore.

### 6.2. Konačno mnogo rekorda i proizvoljan tlačni rad

Na hipotetskom sedlu $(0,0)$ uvedimo $r=x+y$, $s=x-y$. U bezdimenzijskom vremenu $\tau=at$ Eulerov transport u maloj okolini ima $r'=r+O(|(r,s)|^3)$, $s'=-s+O(|(r,s)|^3)$. Za zadani konačni $N$ odaberemo vrlo malu okolinu, $r$-nosač s $r>0$, $|s|\ll r$ i glatku funkciju $w_0=\psi(r)\phi(s)\sin(ks)$, parnu $\phi$, dovoljno velike $k$. Nosač ostaje u $xy>0$ kroz zadani konačni interval, a početni gradijent dominira u stabilnom smjeru. Transport zato može povećati $\int|\nabla w|^2$ više od $2^{N+1}$. Odabirom dovoljno malog $\nu/a$ difuzijsko rješenje i njegovi gradijenti konvergiraju tom Eulerovu predlošku na cijelom fiksnom intervalu. Potpuna jednadžba ostaje linearna u okomitoj komponenti i ne forsira se.

U istom nosaču vrijedi $\sin x\sin y(\cos x+\cos y)>0$. Za $w=A w_\mathrm{ref}$, primjerice $A=a^2$, cijeli tlak daje na pozitivnom podintervalu
$$
 J(t)=a^3e^{-3\nu t}A^2\int w_\mathrm{ref}(t)^2
 \sin x\sin y(\cos x+\cos y)>0.
$$
Kako $dt=d\tau/a$ i $R_N\asymp A^2$ za fiksni $N$, normalizirani integral $\int J\,dt/(\nu^2R_N)$ postaje proizvoljno velik kad $a/\nu\to\infty$. Uzimaju se stvarni prvi dosezi i početna komponenta koja nije horizontalni rad ostaje u $w$. Po (26) ova konstrukcija ne drži $M$ zajedničkim za rastući $N$.

**NUMERIČKI.** Glatki paket na 384² u [reprodukciji](pressure_log_audit/README.md) ima dva dovršena dosega i pozitivne integrale $\int_{I_j}J/(\nu^2R_j)\approx40073$ i $47485$. Usporedba s 256², polovičnim vremenskim korakom i pomaknutom mrežom daje bliske vrijednosti. Prostorno grubi 128² rez pada na provjeri punog reziduala i sačuvan je. Ti konačni primjeri ne dokazuju asimptotski $N\to\infty$.

### 6.3. Spora modulacija na $\mathbb R^3$ i $R^6$

Odaberimo vertikalni predložak nulte srednje vrijednosti, pa cijelo periodičko polje ima glatki periodički vektorski potencijal $\mathcal A_1$. Za glatki kompaktni $\chi$ koji je jedan u velikoj unutarnjoj domeni i za prostorni odsječak $\mathcal R\to\infty$, podaci
$$
 u_{0,\mathcal R}=\nabla\times[\chi(x/\mathcal R)\mathcal A_1(x)]
 =\chi(x/\mathcal R)u_{\rm per}(0,x)
 +\mathcal R^{-1}\nabla\chi(x/\mathcal R)\times\mathcal A_1(x)
$$
su kompaktno podržani i egzaktno solenoidalni. Za svaki fiksni konačni $N$ uzmemo čitavu glatku periodičku 2D3C obitelj $U_\alpha$, $0\le\alpha\le1$, iz podataka $\alpha u_{\rm per}(0)$. Ona postoji na svakom fiksnom konačnom vremenu. Njezine potencijale biramo glatko u $\alpha$ i definiramo
$$
 V_{\mathcal R}(t)=\nabla\times\mathcal A_{\chi(x/\mathcal R)}(t,x),\qquad
 p_{\mathcal R}^{\rm app}=p_{\chi(x/\mathcal R)}(t,x).
$$
Svi članovi ostatka $\partial_tV-\nu\Delta V+V\cdot\nabla V+\nabla p^{\rm app}$ sadrže barem jedan spori izvod. Za svaki fiksni $m$ i $p>3$ njegove su $W^{m,p}$ norme $O(\mathcal R^{3/p-1})$. Lerayeva projekcija je omeđena na tom $L^p$. Lokalna mild stabilnost u $L^\infty$ s toplinskim kernelom za $\Pi\operatorname{div}$ i Gronwallovim argumentom s jezgrom $(t-s)^{-1/2}$ daju stvarnu glatku 3DNS putanju na cijelom zadanom intervalu i $\|u_{\mathcal R}-V_{\mathcal R}\|_\infty\to0$. $L^2$ i $H^1$ energetska usporedba daju pogrešku $O(\mathcal R^{1/2})$ u tim normama. Pri tome se ne pretpostavlja globalna regularnost općih podataka. Skupni volumen je reda $\mathcal R^3$, pa su normalizirane pogreške energije, enstrofije i tlačnog rada $o(\mathcal R^3)$. Za tlak koristimo $\nabla p=-Q(u\cdot\nabla u)$ i upravo istu $L^2/H^1$ usporedbu.

Odaberemo dovoljno tanku, ali fiksnu prijelaznu ljusku $\chi$ da početna masa u njoj ne uništi strogu marginu periodičkog rasta i pozitivnog integriranog rada. Zatim pustimo $\mathcal R\to\infty$. Kontinuitet stvarne enstrofije daje traženih $N$ dovršenih prvih dosega na $\mathbb R^3$. Različiti $N$ i tražene amplitude mogu zahtijevati različite podatke, cutoff i donju granicu za $\mathcal R$.

Provjera eksponenta $\mathcal R^6$ ne ovisi o pretpostavljenoj amplitudi rada. Po periodičkom usrednjavanju $R_0=Z(0)\asymp\mathcal R^3$ i $E(0)\asymp\mathcal R^3$. Gornju ogradu $m_0\le E(0)/(2\nu)=O(\mathcal R^3)$ daje jedna energetska jednakost. S druge strane početne $C^k$ norme su jednoliko ograničene po $\mathcal R$. Standardna lokalna glatka egzistencija daje fiksni $\tau>0$ i jednoliku $C^1$ vremensku neprekidnost. Na pozitivnom udjelu unutarnje domene gradijent polja ostaje omeđen odozdo, pa je $Z(t)\ge c\mathcal R^3$ za $0\le t\le\tau$. Smanjimo li $\tau$, iz $Z'\le2\|S\|_\infty Z$ slijedi i $t_1\ge\tau$. Dakle, čim prvi doseg postoji,
$$
 m_0\asymp\mathcal R^3,\qquad
 \boxed{X_0=R_0m_0/\nu^3\asymp\mathcal R^6}\quad
 (\nu\text{ i predložak fiksni}). \tag{27}
$$
Zajednička $C^1$ ograda gornje usporedbe na bilo kojem fiksnom konačnom intervalu daje istu razinu $\Theta(\mathcal R^6)$ i za svaki fiksni dovršeni rekord. Ovo opravdava oprez oko granice A. Iz (27) se ne smije zaključiti da svaka druga kompaktna realizacija ima takav sat.

## 7. Skalarnom algebrom ne može se zatvoriti cilj

Sljedeći je **kontraprimjer zaključivanju iz samih skalarnih veza**, ne NS rješenje. Uzmimo $\nu=1$, $0<t<1$, $\Phi=(1-t)^{-1/2}$, $0<\kappa<1$, $L_4=\kappa\Phi$, $Z=(1-\kappa)\Phi/[4(\beta-d)]$. Za fiksne $b_*,c_*>0$ stavimo $G=b_*\Phi^3$, $\mathcal D=c_*\Phi^3$ i $\chi=4d(1/2+\ell b_*+c_*)\Phi^3$. U apstraktnom Hilbertovu prostoru uzmemo $K=B=2\chi$, $r=(f-h)/2$, $v=r/(2d)$ i $J=\langle r,v\rangle$. Tada vrijede (4)–(7), uvjet $\chi\le C L_4^{3/4}G^{3/4}$ za prikladnu fiksnu konstantu $C$, te jednak konačni rekordni sat na svim udvostručenjima. Za svaki rekord vrijedi
$$
 b_j=2b_*\log2,\quad c_j=2c_*\log2,\quad
 a_j=(1+2\ell b_*+2c_*)\log2>\log2.
$$
Nema tvrdnje da apstraktni momenti potječu od jednog solenoidalnog polja. Konstrukcija pokazuje da čak i cijeli skalarni logaritamski lanac dopušta strogo pozitivnu obnovu, pa potrebna gornja ograda mora koristiti dodatnu PDE informaciju o istom tlaku i (22)–(24).

## 8. Prioritet sljedećeg napada

Raditi na jednom dovoljno dugom bloku istih prvih dosega. (i) Izračunati (24) s cijelim $\mathcal R$, oba transportna kanala, stvarnim $\alpha'$ i početnim rubom. (ii) Na istom bloku usporediti taj izraz s $d\nu\int\|v\|^2/\Phi$ i s nužnom donjom granicom (17), bez unošenja dodatne kopije $\mathcal D$. (iii) Na istim fizičkim vremenima provjeriti može li se komutator $[u\cdot\nabla,\Pi]q$ i Poissonova jednadžba povezati s [fiksnim središtem i Bernoullijevim tokom](MIDDLE_CORE_A_LOG2_FIXED_CENTER_BERNOULLI_GATE.md). Treba dokazati **nezavisnu** gornju ogradu cijelog potpisanog izraza u (24) s rastom najviše $N\log2$, nakon oduzimanja postojećeg kvadrata. Zasebna ograda apsolutnih veličina ili idealnog geometrijskog manjka ne zatvara ovaj korak.

Naknadno pristigli [izvod o konačnoj povijesti trijada](DRNAS_A_kumulativni_tlak_trijade_i_dotok.md) predlaže drugu gornju ogradu za idealni numerator $\mathcal I_j$ s nazivnikom $Z$. Naš $a_j$ ima drugi numerator i nazivnik $\Phi$. Njihove iste oznake $\log2$ ne dopuštaju poistovjećivanje. Potencijalna veza mora uključiti točne rubne članove, proizvodne komutatore i istu povijest. Taj naknadni izvod ovdje nije neovisno certificiran.

## 9. Statusi

**DOKAZANO.** Integralni tenzorski identiteti, opći kvadrat, racionalni koeficijenti, reducirani Gram (5a)–(5b), materijalni izvod $q$, potpuni rub u (24), ograda (26) za zadanu torusku 2D3C familiju i rast $\mathcal R^6$ za navedeni spori odsječak. Za egzistenciju proizvoljno dugih **konačnih** realizacija podatak se može mijenjati s traženim brojem rekorda.

**UVJETNO DOKAZANO.** Pod pretpostavkom hipotetskog konačnog sloma i kasne grane A vrijede (10), (13), strogi prosječni jaz (15) i nužnosti (19), uključujući jaču verziju s $\chi_*$. Takva pretpostavka nije tvrdnja da singularna putanja postoji.

**OPOVRGNUTO.** Uniformno uklanjanje fiksne pozitivne frakcije $\chi$ samom Gramovom projekcijom. Opovrgnut je i pokušaj izvođenja gornje ograde iz samih skalarnih veza, uz jasno označen apstraktni model. Grubi sedlasti rez nije prošao prostornu kontrolu.

**NUMERIČKI.** Četiri kontrole istog polja kroz tri prva dosega i šest sedlastih kontrola, sa svim CSV-ovima, potpisima, pomakom, korakom, repovima i punim rezidualom. Prije ispravka kvadrature sačuvani su pripadni rezultati. Nijedan od tih konačnih toruskih pokusa nije intervalni dokaz na $\mathbb R^3$.

**OPEN.** Nezavisna gornja ograda prosječnog $a_j$ iz pune dinamike, ili dovoljan strogi gornji jaz za iste blokove, te time isključenje grane A. I dalje su otvorene ostale grane i globalna regularnost.

**¾D₃ STROGO NETAKNUTO.** Globalna regularnost ostaje otvorena.
