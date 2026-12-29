# Dugi boravci • centrirani rad bez dijeljenja s malom razlikom

Koristimo [iste oznake i isti rez](CORE.md). U ovoj bilješci L označava $\Delta u$ kao u [NB1/NB2](../signed_tail/NEAR_BALANCE_CENTERED_FORCE.md), a ne pozitivni operator iz toplinskog testa. Neka su $h=\mathbb P G$, $d=p_*-a$ i $\lambda_2=\log 2$.

## 1. Dvije vrste ravnoteže

Na svakoj dovršenoj etapi $\int_{I_j\cap\mathcal R} d\,d\tau=\lambda_2/2$. Definirajmo
$$
 L_j=I_j\cap\mathcal R\cap\{0<d\le\lambda_2/B_j\}.
$$
Strogo veće vrijednosti troše barem $\lambda_2/B_j$ po jedinici svog sata. Stoga $\tau(L_j)\ge B_j/2$. Na $L_j\cap\{a\ge\epsilon\}$ relativna razlika zadovoljava $0<r-1\le\lambda_2/(\epsilon B_j)$ za $r=P/(\nu A_2)$. Na ostatku to ne slijedi. Općenito, za $\zeta>0$ na $L_j\cap\{r-1>\zeta\}$ imamo $a<\lambda_2/(\zeta B_j)$.

Iz (1) i ocjene materijalnog izvora na rastućim rekordima, gdje je $v_F\ge0$, slijedi
$$
 j_+\,dt\le C\nu^2(a^{1/4}+\sqrt a)\,d\tau .
$$
Zaista, $w\|l_F\|_\infty$ je omeđen zaglađivanjem iz prošlosti, a $\|R\|_1\lesssim Z^{5/4} A_2^{1/4}+\nu\sqrt{ZA_2}$. Zbog $a\le C_S^4$ na rekordima dobivamo novu gornju ocjenu
$$
 \int_{L_j\cap\{r-1>\zeta\}} j_+\,dt
 \le C_\zeta\nu^2 B_j^{3/4}.                                    \tag{10}
$$
Na dugoj etapi taj sektor ne može dati pozitivan rad proporcionalan cijelom $B_j$. To nije ograda reda $\log(1+J)$ nakon zbrajanja.

## 2. Stvarni NB1/NB2 i stabilna potpisana formula

Formule u nastavku vrijede za stvarni $f=F$ i za pomoćni prag iz [zbroja do reza](../signed_tail/net/README.md)
$$
 C=\min(F,b_1 X^{2/5}(1+X^{1/5})+b_2 r_U^{1/4}).
$$
Na rastućim rekordima vrijedi druga grana. Za opći f stavimo
$$
 V_f=\mathbb P[(B_f+B_f^\top)u],\quad B_f=\nabla(e l_f),\quad
 T_f=2\nu\int AA^\top:B_f,\quad D_f=D_{r,f}+D_{a,f},\quad
 \mathcal L_f=\int g l_f,\quad Q_f=q_f-T_f.
$$
S izrazom $B_f$ za matrični test nema promjene definicije sata $B_j$. Vrijedi $Q_f=\langle h,V_f\rangle$, $\nu\langle L,V_f\rangle=D_f-T_f$, $\langle u,V_f\rangle=-2\mathcal L_f$. Prvi identitet koristi nestanak $\int(G\otimes u):B_f$ integracijom transporta prostorne primitive s derivacijom $1_{g>f}g/(g+b)$. Drugi provjeriti prijenosom Laplacea s $u\otimes u$ na test, a treći integracijom divergencije $u\otimes u$.

Neka su $k=Z^2/(UA_2)$, $h_\perp=h-\nu rL$, $h_T=h-\nu r(L+(Z/U)u)/(1-k)$. Na $\mathbb R^3$ je $k<1$ jer bi jednakost za netrivijalno polje zahtijevala Fourierovu masu na sferi mjere nula. Po $\langle u,h\rangle=0$ tangencijalni donor je okomit i na u i na L. Za $\mathcal G_f=w(q_f-D_f+d_F-v_f)$ imamo dva točna računa
$$
 \begin{aligned}
 \mathcal G_f/w&=d_F+(r-1)(D_f-T_f)+\langle h_\perp,V_f\rangle-v_f,\\
 &=d_F+\left(\frac r{1-k}-1\right)(D_f-T_f)
   -\frac{2\nu r Z}{U(1-k)}\mathcal L_f+\langle h_T,V_f\rangle-v_f .
 \end{aligned}                                                    \tag{11}
$$
Za f=C ovo je na rekordima upravo stopa NB. Za prijenos bez gubitka do bilo kojeg reza
$$
 j=\mathcal G_F-w\int m
   =\mathcal G_C-w(E_C-E_F)'-w\int m.                              \tag{12}
$$
Pri padu je $v_C$ puni pomak, uključujući stvarni $Z'$ na grani $C=F$. Ne izbacujemo derivaciju na nepovezanoj maski.

**Novi oblik.** Na $\mathcal R$ je $r>1$. Riješimo formulu za $Q_f$ po $D_f-T_f$ i vratimo je u $q_f-D_f$. Uz $\beta=(1-k)/r$ dobivamo
$$
 \boxed{\mathcal G_f/w=d_F+
 \underbrace{\frac d{p_*}Q_f+\frac{k}{r}Q_f}_{\text{dva preostala dijela projekcije}}
 -\frac{2\nu Z}{U}\mathcal L_f+
 \beta\langle h_T,V_f\rangle-v_f.}                               \tag{13}
$$
Jednako se iz NB1 dobiva $d_F+(d/p_*)Q_f+r^{-1}\langle h_\perp,V_f\rangle-v_f$. Na $P=\nu A_2>0$ (13) ostaje regularna. Čak i pri malom $1-k$ može se formirati $\beta h_T=\beta h-\nu(L+(Z/U)u)$ bez dijeljenja s $1-k$. U $Q_f$ preostaju tlak i deformacija. Miješana viskoznost je sačuvana identitetom za $D_f-T_f$ i u izrazu za $\beta h_T$. Nije dopušteno dodati je još jednom. Nema dijeljenja s $Z'$.

## 3. Koliko projekcija može nositi na dugom satu

Bez miješane viskoznosti prethodni račun za R daje
$$
 w|Q_f|dt\le C\nu^2 a^{1/4}d\tau,\qquad
 w\mathcal L_f\le C\sqrt{UZ}.
$$
Za drugi dio projekcije važan je **samo kinetički gubitak na rekordima te etape**. Na $I_j\cap\mathcal R$ je $-d\log U=2ka\,d\tau$ i
$$
 \int_{I_j\cap\mathcal R}(-U')\,dt\le 2\nu^4 B_j/Z_j .
$$
Na kraju je $Z'(t_{j+1})\ge0$ po prvom dosegu, pa $U(t_{j+1})\ge\nu^4/(2 C_S^4 Z_j)$ i pri tangencijalnom dodiru. Ako je $R_j(s)=\int_{[s,t_{j+1}]\cap\mathcal R}(-U')dt$, tada $U(s)\ge U(t_{j+1})+R_j(s)$ i na nepovezanim rekordima. Integracijom logaritma ovog posljednjeg nazivnika dobivamo
$$
 \boxed{\int_{I_j\cap\mathcal R}ka\,d\tau\le
 \tfrac12\log(1+4C_S^4 B_j)=:b_j.}                               \tag{14}
$$
Tako gubici između rekorda ne ulaze s pogrešnim predznakom.

Vrijedi $a^{1/4}d/p_*\le d^{1/4}$, budući da je $p_*=a+d$. Također $a^{1/4}k/r\le(ka)^{1/4}$ i $(2\nu Z/U)w\mathcal L_f\,dt\lesssim\nu^2\sqrt{ka}\,d\tau$. Hölder daje na bilo kojem mjerljivom $E\subset I_j\cap\mathcal R$, uz $B_E=\tau(E)$,
$$
 \begin{aligned}
 \int_E w\left|\frac d{p_*}Q_f\right|dt
   &\le C\nu^2 B_E^{3/4}\left(\int_E d\,d\tau\right)^{1/4},\\
 \int_E w\left|\frac k r Q_f\right|dt
   &\le C\nu^2 B_E^{3/4} b_j^{1/4},\\
 0\le \int_E w\frac{2\nu Z}U\mathcal L_f\,dt
   &\le C\nu^2\sqrt{B_E b_j}.
 \end{aligned}                                                     \tag{15}
$$
Na $a\ge\epsilon$ prve dvije desne strane mogu se zamijeniti s $C\nu^2\epsilon^{-3/4}\int_E d\,d\tau$ i $C\nu^2\epsilon^{-3/4} b_j$. Dokaz koristi $p_*\ge a$, odnosno $k a^{1/4}\le ka\,\epsilon^{-3/4}$. Kinetički dio zadržava negativan znak u točnom računu.

Dakle na $L_j$ pri $B_j\to\infty$ sva tri kontrolirana dijela zajedno su $o(\nu^2 B_j)$ u apsolutnom integralu. I $\Delta P_m$ je ograničen. Ako pozitivan rad dugog boravka nosi fiksni dio tog sata u jedinicama $\nu^2$, nužan je takav doprinos iz
$$
 \int_{L_j} w\,[d_F+\beta\langle h_T,V_F\rangle-v_F]\,dt.          \tag{16}
$$
Ovo je tvrdnja o vodećem redu na dugom satu. Čak se ni pogreške iz (15) ne smiju zanemariti za cilj reda $\log(1+J)$. Sat sam ne određuje udio potpisanog rada. Ako $\tau(L_j\cap\{a\ge\epsilon\})$ nosi fiksan udio sata, (3) prisiljava proporcionalan **pozitivan entropijski trošak** u (1), ali za rad na izdvojenom skupu ostaje $\int_{L_j}wE_F'$ s oba predznaka.

## 4. Točan povrat na isti T

Neka $\mathcal D_T=\bigcup_{j<J(T),\,B_j>K} L_j$. Uključujemo samo dovršene duge etape, a sav ostatak, uključujući zadnju nedovršenu etapu, ostaje u komplementu. Za svaki T vrijedi
$$
 \boxed{\begin{aligned}
 \Gamma(T)={}&\int_{\mathcal D_T} w\left[d_F+\beta\langle h_T,V_F\rangle-v_F
 + (1-\beta)Q_F-\frac{2\nu Z}{U}\mathcal L_F\right]dt\\
 &+\int_{[0,T]\setminus\mathcal D_T} w(q_F-3D_{a,F}/4-v_F)\,dt-P_m(T).
 \end{aligned}}                                                    \tag{17}
$$
Za kontrolu preko C u prvom retku mora ostati $-\int_{\mathcal D_T} w(E_C-E_F)'$. Iznos iz (17) se mjeri jednom preko pune kontrakcije, drugi put preko (1). Ciljna otvorena ograda odnosi se na **zbroj** do $T=t_J$, uz $\nu^2[1+\log(1+J)]$ u nazivniku. Posebno se u drugom retku zadržava rad u svih $A_j^\tau-B_j$ jedinica sata izvan rastućih rekorda. Za njegov zaseban račun na etapi vrijedi
$$
 \int_{I_j\setminus\mathcal R}j(t)\,dt=
 [wE_F]_{t_j}^{t_{j+1}}-\int_{I_j} E_F\,dw-\int_{I_j\cap\mathcal R}w E_F'\,dt+
 \int_{I_j\setminus\mathcal R} w(d_F-\int m)\,dt .
$$
Čak i kad se skalarni prirasti $\log Z$ izvan rekorda ponište, ove se veličine ne poništavaju na temelju istog argumenta.

## 5. Što se može ograničiti između rekorda

Za $O_j=I_j\setminus\mathcal R$ dovršene etape neka $D_j^\tau=A_j^\tau-B_j$. Iz $\int_{O_j} d\,d\tau=0$ i $|p_*|\le C_S a^{3/4}$ slijedi $\int_{O_j} a\,d\tau\le C D_j^\tau$, pa i $\int_{O_j}|d|\,d\tau\le C D_j^\tau$. To kontrolira ukupnu varijaciju $\log Z$ u padovima i oporavcima, premda se njezin potpisani prirast poništava. Za stvarni F, $S_F\le\sqrt{UZ}$ i
$$
 (-v_F)_+\le \tfrac54 S_F\,(-Z'/Z)_+ .
$$
Oba preostala doprinosa logaritamskoj brzini praga, od M i U, imaju povoljan predznak. Uz ocjenu izvora iz §1 vrijedi
$$
 \int_{O_j} j_+\,dt\le
 C\left(\nu^2+\frac{\sqrt{U(t_j)Z_j}}{1+j\log2}\right)D_j^\tau .
$$
Ovo je gruba provjera troška, bez pretpostavke male duljine. Ne zamjenjuje potpisani drugi redak (17). Za zadnji nepotpuni dio ostaje $-\frac12\log(Z(T)/M(T))$ u računu $\int a=\int p_*-\int d$. Nikakav besplatni povratak nije uračunat.

Na istom rezu mogu se zbrojiti i donje cijene na disjunktnim dijelovima. Iz (1)–(4) slijedi za svaki fiksni $\epsilon>0$
$$
 \frac{\Gamma(T)}{\nu^2}+C_{K,\epsilon}
 \ge c_K N_K(T)+c_\epsilon\!
 \sum_{\substack{j<J(T)\\B_j>K}}
 \tau\big(L_j\cap\{a\ge\epsilon\}\big).
$$
Ovdje je nužna disjunktnost. Na sporim etapama s velikim satom i nemalim a ne može se sakriti ukupan entropijski trošak pukim poništenjem rada preko ranijih etapa. Član $\int_{L_j} w E_F'$ ipak ostaje za mjerenje samog udjela potpisanog rada. Ovo je dodatna zapreka ciljnoj gornjoj ogradi.


## 6. Gornja ograda do jednog reza s izdvojenim brzim kontaktima

U izravnoj formuli na rastućim rekordima već vrijedi $\int_{I_j\cap\mathcal R} j_+dt\le C\nu^2 B_j$. Između njih gruba cijena iz §5 može biti velika. Slijedi druga ocjena bez faktora $\sqrt{U(t_j)Z_j}$, nakon **jednog prijenosa na cijelom prefiksu**.

Uzmimo $T=t_J$, $\mathcal F=\bigcup_{j<J,\,B_j\le K}(I_j\cap\mathcal R)$ i $O=\bigcup_{j<J} O_j$. S izvornim $C_0,\mathcal O,\mathcal K$ iz (5) stavimo
$$
 \mathcal L=(\mathcal R\cap[0,t_J])\setminus\mathcal F,\qquad
 \mathcal H(T)=\int_{\mathcal L}\mathcal G_{C_0}\,dt+
     \int_{O\cap\mathcal O}\mathcal K\,dt
     -\int_{O\setminus\mathcal O}\mathcal K_-\,dt
     -\mathcal B(E_{C_0}-E_F)-P_m .
$$
Oznaka $\mathcal L$ bez indeksa je ovdje skup vremena. U prvom integralu koristi se (13) s $f=C_0$, kako na $\mathcal D_T$ tako i na $\mathcal L\setminus\mathcal D_T$. Za bilo koji f ta je formula posljedica iste prostorne integracije u (11). U drugom integralu ostaje korekcija pohrane $-\nu^2\mathcal S'$.

Na rekordima je $\mathcal K=\mathcal G_{C_0}\le w|q_{C_0}|$ jer je $v_{C_0}\ge0$ i $D_{C_0}\ge d_F$. Prema §4 u CORE i $a<C_S^4$, integral po $\mathcal F$ zato je najviše $C\nu^2 K N_K(T)$. Na ostatku smo izostavili jedino $\int_{O\setminus\mathcal O}\mathcal K_+$, omeđen po [izvornoj procjeni (9)](../combined_audit/ANALYSIS.md). Iz (5) i neovisne [(19)](INCREMENTS.md) slijedi
$$
 \boxed{\begin{aligned}
 \Gamma(t_J)&\le C_{\rm data}+C\nu^2 K N_K(t_J)+\mathcal H(t_J)\\
 &\le C_{\rm data}+C'K^{7/3}\big(\mathcal W(t_J)+\nu^2 C_{\rm in}\big)+\mathcal H(t_J).
 \end{aligned}}                                                     \tag{21}
$$
Umjesto drugog retka može se koristiti $C_{{\rm data},K}+C_K\nu^2\mathcal Y(t_J)+\mathcal H(t_J)$ iz (20). To su alternativne gornje ograde. U (21) su sva vremena izvan rastućih rekorda **svih** etapa u O, uključujući i dijelove brzih etapa. Na njima vrijedi $\int_{O\cap\mathcal O}\mathcal K\,dt\le C\nu^2\int_{O\cap\mathcal O}\min(\theta,\chi)\,d\tau$ s izvornim faktorima iz (9) u povezanoj bilješci. Za cijelu $\mathcal H$ to daje grubu gornju ocjenu s dodatnim $C\nu^2\sum_{B_j>K} B_j$ iz $\mathcal L$. Ne slijedi kontrola tog zbroja samim brojem brzih etapa.

**Mjesto gubitka.** U prvom retku (21) cijena po brzoj etapi na kontaktima je uniformna za fiksan K. U drugom retku nedostaje ograda zajedničkog rada u (18) kroz razne skale. Čak i uz logaritamski broj treba ocijeniti $\mathcal H$ s oba predznaka, ili izravno zbroj (17). Za proizvoljan T identitet (17) već uključuje krajnji dio. Ne primjenjujemo (21) s odbačenim $\nu^2\mathcal S(T)$ usred pada.
