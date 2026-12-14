# VORTEX-DECAY09 · Cijena uzastopnih udvostručenja u fizičkom vremenu

14. prosinca 2026. · [Prethodna lema](VORTEX-DECAY08.md) · [Primjer koji provjerava granicu zaključka i 3D pokusi](VORTEX-DECAY09-CHECKS.md) · [Reprodukcija](../evidence/VORTEX-DECAY09/)

**Glavni rezultat za stručnu provjeru.** Ako je normalizirani moment cijele vrtložnosti reda $6/5$ omeđen, dovoljno dugačak blok od $m$ udvostručenja na dovoljno visokim razinama mora imati ukupni **ponderirani** gubitak energije barem reda $m\log m$. Ista donja ograda vrijedi za zbroj prikladno ponderiranih trajanja u fizičkom vremenu. To pojačava zaključak DECAY08 za puni moment. Zbroj stvarnih sekundi i zbroj stvarnih gubitaka energije mogu ostati konačni uz te ograde. Nije dokazana opća regularnost.

## 1. Dvije mjerljive veličine za svaki rekord

Uzimamo glatko rješenje nestlačivih 3D Navier–Stokesovih jednadžbi bez sile na $\mathbb R^3$, s $\nu>0$ i netrivijalnim bezdivergentnim početnim podacima iz $C_c^\infty$. Oznake su

$$
\omega=\nabla\times u,\quad \rho=|\omega|,\quad
S=(\nabla u+\nabla u^\top)/2,\quad
E=\tfrac12\int |u|^2,\quad Y=\int\rho^2,\quad
X=\int|\nabla\omega|^2,\quad P=\int\omega\cdot S\omega .
$$

Po $E'=-\nu Y$ i $Y'/2=P-\nu X$, ako $\sigma(t)=\log(E(0)/E(t))$, vrijedi

$$
\frac{d\log Y}{d\sigma}=\mathcal R(q-1),\qquad
\mathcal R=\frac{2EX}{Y^2}\ge1,\qquad q=\frac{P}{\nu X}.
$$

Na intervalu od prvog dosezanja $Y_i=2^iY(0)$ u $t_i$ do prvog dosezanja $2Y_i$ u $t_{i+1}$ postavimo $E_i=E(t_i)$, $\Delta E_i=E_i-E_{i+1}$, $\Delta t_i=t_{i+1}-t_i$. Točna računica uključuje sva slabljenja između rekorda,

$$
\int_{t_i}^{t_{i+1}}\mathcal R(q-1)\,d\sigma=\log2,\qquad
0<\Delta E_i=\nu\int_{t_i}^{t_{i+1}}Y\,dt\le 2\nu Y_i\Delta t_i .
$$

Za razliku od omjera vrhova, $\log2/\log(E_i/E_{i+1})$ mjeri stvarni prosjek neto proizvodnje $\mathcal R(q-1)$ u odnosu na logaritamski gubitak energije. Omjer $q$ sam ne određuje taj prosjek.

Za blok $i=n,\ldots,n+m-1$ nazivnik računamo iz **iste** početne energije $E_n$. Definiramo

$$
R_n=\frac{(E_nY_n)^{1/4}}{\nu},\qquad
w_i=\frac{Y_i^{1/4}\Delta E_i}{\nu E_n^{3/4}},\qquad
W=\sum_{i=n}^{n+m-1}w_i,\qquad
D=\sum_{i=n}^{n+m-1}\frac{Y_i^{5/4}\Delta t_i}{E_n^{3/4}}.
$$

Sve su četiri veličine bezdimenzijske i $W\le2D$. U odnosu na DECAY08 koristimo izvorne vremenske razmake i stvarne razlike energija čak i kada se tok privremeno vrati ispod početne razine nekog intervala.

## 2. Tvrdnja za blok

Neka su $p=6/5$, $F=\int\rho^p$ i

$$
\Phi_0=F(X/Y^2)^{3/5},\qquad
M=\max\{1,\sup_{[t_n,t_{n+m}]}\Phi_0\}.
$$

Ovo je puna verzija momenta iz DECAY08, s pragom $h=0$. Nije dovoljno poznavati samo dio iznad nekog pozitivnog praga. Na glatkim intervalima konačnost slijedi iz interpolacije između $L^1$ i $L^2$ vrtložnosti. Ključno je koliko $M$ može narasti od bloka do bloka.

**Lema.** Za svaki $0<\alpha<1/5$ postoje $c_\alpha>0$ i $m_\alpha$ takvi da za svaki ostvareni blok s

$$
m\ge m_\alpha,\qquad 4^m\le R_n,\qquad M\le m^\alpha
$$

vrijedi

$$
\boxed{2D\ \ge\ W\ \ge\
 c_\alpha\frac{m\log m}{M^{5/4}}.} \tag{1}
$$

Ispod dajemo i eksplicitnu provjeru za konačne blokove koja ne koristi oznaku dovoljno velikog $m$. Uvjet $4^m\le R_n$ jedan je dovoljan izbor za duljinu bloka. Nije pretpostavka da se promatrani niz ikad ostvari.

**Primjena na mogući slom.** Pri prvom konačnom slomu $T$ vrijedi $Y(t)\to\infty$ po lokalnoj teoriji u $H^1$. Sereginov teorem 1.1 u upravo navedenoj klasi podataka zahtijeva $\|u(t)\|_3\to\infty$. Kako je $\|u\|_3\lesssim(EY)^{1/4}$, nužno je $R_n\to\infty$. Stoga možemo ispitivati sve dulje blokove s $4^m\le R_n$. Dokaz za pojedinačni blok ne koristi Sereginov rezultat.

## 3. Dokaz

### 3.1. Kontrola raspona i početnog volumena

Odaberimo $C_S\ge1$ koji vrijedi u obje ograde $\|\omega\|_6\le C_S\sqrt X$ i $\sqrt{2E}\le C_S\|\omega\|_{6/5}$. Prva je Soboljevljeva nejednakost. Za drugu se može primijeniti dualna Soboljevljeva nejednakost na $\|\omega\|_{\dot H^{-1}}=\|u\|_2$ uz bezdivergentnost. Budući da je $Y^2\le2EX$ i $\Phi_0^{5/3}=F^{5/3} X/Y^2$, na bloku vrijedi

$$
F\le 2^{3/5} M E_n^{3/5},\qquad X\le C_S^2 M^{5/3}\frac{Y^2}{2E}.
$$

Pišimo $t_f=t_{n+m}$. Ukupni relativni gubitak do $t_f$ je najviše $W/R_n$. Ako je $W>R_n/2$, ograda (1) već vrijedi za dovoljno velik $m$. Inače je $E\ge E_n/2$ i time

$$
X\le C_S^2 M^{5/3}Y^2/E_n. \tag{2}
$$

Za svaki $i$ uzmimo **zadnji** trenutak $r_i\in[t_i,t_f]$ s $Y(r_i)=Y_i$ i stavimo $r_{n+m}=t_f$. Iz neprekidnosti oni su strogo poredani, a na $[r_i,t_f]$ vrijedi $Y\ge Y_i$. Uvedimo

$$
A_i=\tfrac14 M^{-5/4} E_n^{-3/4} Y_i^{5/4},
\quad G_i=\{\rho(r_i)\ge A_i\},\quad V_i=|G_i|.
$$

Ispod $A_i$ leži najviše $A_i^{4/5}F(r_i)\le Y_i/2$. Po Hölderu $Y_i/2\le V_i^{2/3}\|\omega(r_i)\|_6^2$. Iz (2) slijedi

$$
V_i\ge\kappa M^{-5/2}(E_n/Y_i)^{3/2},\qquad
\kappa=(2 C_S^4)^{-3/2}. \tag{3}
$$

### 3.2. Zašto se energija ne broji dvaput

Neka je $\widetilde w_i$ isti izraz kao $w_i$ s gubitkom $E(r_i)-E(r_{i+1})$. Vrijedi $\sum\widetilde w_i\le W$. Zaista, u svakom vremenu broj razina koje su već posljednji put napuštene ne može prijeći broj već prvi put prijeđenih razina. Funkcija težine $Y_i^{1/4}$ za zadnje prijelaze zato je najviše funkcija težine za prve prijelaze. Prije $r_n$ prvu od tih dviju težina uzimamo kao nulu. Integriramo ih prema istoj pozitivnoj mjeri $-dE$.

Za uvjet na rastezanje iz [lokalne procjene DECAY08](VORTEX-DECAY08.md) koristimo $Y\ge Y_l$ na $[r_l,r_{l+1}]$. Tada $\int\sqrt Y\,dt\le[E(r_l)-E(r_{l+1})]/(\nu\sqrt{Y_l})$. Slijedi

$$
J_i=\frac1{\sqrt{2V_i}}\int_{r_i}^{t_f}\sqrt Y\,dt
\le\frac{M^{5/4}}{\sqrt{2\kappa}}
\sum_{l=i}^{n+m-1}2^{-3(l-i)/4}\widetilde w_l .
$$

Geometrijski red daje $\sum_iJ_i\le C_J M^{5/4} W$, gdje je $C_J=1/(\sqrt{2\kappa}(1-2^{-3/4}))$. Barem polovica indeksa ima

$$
J_i\le J_*=\frac{2 C_J M^{5/4} W}{m}.
$$

### 3.3. Difuzija i doprinosi na završnom presjeku

Za sve indekse uzmimo $b_i=A_i\exp[-4(1+J_*)]$. Po (2), $Y\le2^mY_n$ i $E_n-E(t_f)\le E_n W/R_n$ imamo

$$
\nu\int_{r_i}^{t_f}X\,dt
\le C_S^2 M^{5/3}\,2^mY_n W/R_n .
$$

S druge strane, $b_i^2 V_i\ge(\kappa/16)M^{-5}Y_i e^{-8(1+J_*)}$. Prema tome

$$
H_i=\frac{\nu\int_{r_i}^{t_f} X\,dt}{b_i^2 V_i}
\le H_*=\frac{16C_S^2}{\kappa}M^{20/3} e^{8(1+J_*)}\,2^m W/R_n .
$$

Ako je $H_*\le1/8$, na barem polovici indeksa možemo primijeniti procjenu (2) iz DECAY08. Ona slijedi iz jednadžbe vrtložnosti i transporta oznake fluida s difuzijom, uključujući oba člana s difuzijom. Dobivamo $|\{\rho(t_f)\ge b_i\}|\ge V_i/3$ za sve te indekse.

Uzastopni pragovi imaju omjer $2^{5/4}>2$. Integriramo raspodjelu vrtložnosti u međusobno disjunktnim rasponima $(b_i/2,b_i)$. Zato je $F(t_f)\ge (1-2^{-p})\sum_{\rm odabrani} b_i^p V_i/3$. Uvrštavanje (3) i usporedba s gornjom ogradom za $F$ daje izravnu konačnu implikaciju

$$
\boxed{
W\le R_n/2,\quad H_*\le1/8
\quad\Longrightarrow\quad
\frac{(1-2^{-p})\kappa}{6\cdot4^p}\,
m\,e^{-4p(1+J_*)}\le 2^{3/5} M^5 .
} \tag{4}
$$

Ta se implikacija može koristiti i kad je (1) preslaba za kraći eksperiment.

### 3.4. Prijelaz na red $m\log m$

Uzmimo $c_\alpha=(1-5\alpha)/(16p C_J)$ i pretpostavimo suprotno (1), odnosno $W<c_\alpha m\log m/M^{5/4}$. Tada je $J_*\le(1-5\alpha)\log m/(8p)$. Uz $4^m\le R_n$ slijedi $W/R_n\to0$, a $H_*\to0$ jer faktor $2^m/R_n\le2^{-m}$ množi izraz koji raste najviše polinomno u $m$. Za sve dovoljno velike $m$ vrijedi (4). Lijeva strana u (4) barem je pozitivna konstanta puta $m^{(1+5\alpha)/2}$, a desna najviše konstanta puta $m^{5\alpha}$. To je proturječje jer je $\alpha<1/5$. Dokaz završava s $W\le2D$.

## 4. Što se može zaključiti u fizičkom vremenu

Uzmimo $M\le M_0$ pri kraju pretpostavljenog sloma. Na svakom dovoljno dugom dopuštenom bloku vrijedi

$$
\max_{n\le i<n+m}\frac{Y_i^{5/4}\Delta t_i}{E_i^{3/4}}
\ge\frac{c_\alpha}{2M_0^{5/4}}\log m.
$$

Budući da $R_n$ teži u beskonačnost, za svako fiksno dovoljno veliko $m$ možemo sve dovoljno kasne indekse razdijeliti na takve blokove. Zamjena $E_n$ s $E_i$ samo povećava pojedine pribrojnike. Po donjoj ogradi na svakom bloku i zatim proizvoljno velikom izboru $m$ dobivamo

$$
\lim_{N\to\infty}\frac1N\sum_{i<N}
\frac{Y_i^{1/4}\Delta E_i}{\nu E_i^{3/4}}
=\infty,\qquad
\lim_{N\to\infty}\frac1N\sum_{i<N}
\frac{Y_i^{5/4}\Delta t_i}{E_i^{3/4}}
=\infty .
$$

Ovo nisu tvrdnje o monotonom rastu pojedinih troškova. Ako dodatno postoji $E_*=\lim_{t\uparrow T}E(t)>0$, tada $R_n\ge c2^{n/4}$. Za dovoljno veliki $n$ smijemo uzeti $m=\lfloor n/10\rfloor$. Na nekom podnizu rekorda slijedi

$$
(T-t_i)Y_i^{5/4}\ \ge\ c'\log i.
$$

Dakle, pod te dvije dodatne pretpostavke otpada i gornja ograda $Y(t)\le C (T-t)^{-4/5}$ na cijelom završnom intervalu. Rast brži od te ograde time nije isključen. [Provjera s krivuljom polja](VORTEX-DECAY09-CHECKS.md) pokazuje zašto se težine ne smiju odbaciti.

## 5. Gdje bi se morala koncentrirati energija?

Pretpostavimo samo $E_*>0$ i da na nekom nizu $s_j\uparrow T$ imamo $\Phi_0(s_j)\le M_0$. Ovdje nije potrebna uniformna ograda između tih presjeka. Pokazat ćemo da bi granična mjera energije morala imati atom, tj. **pozitivnu količinu energije u jednoj točki**. Koristimo mjeru $|u|^2dx$ bez faktora $1/2$.

Na svakom presjeku izostavljamo indeks vremena, uzimamo $\ell=\sqrt{E/Y}$ i $v(x)=\ell^{3/2}u(\ell x)/\sqrt E$. Tada $\|v\|_2^2=2$. Za $w=\operatorname{curl}v$ vrijedi

$$
\|w\|_2^2=1,\quad \|\nabla w\|_2^2=EX/Y^2\le C M_0^{5/3},\quad
\int |w|^{6/5}=E^{-3/5} F\le 2^{3/5} M_0 .
$$

Prve dvije procjene iz odjeljka 3.1 vrijede na pojedinom presjeku s njegovom energijom. Hölder daje

$$
1\le \left(\int|w|^{6/5}\right)^{5/8}
\left(\int|w|^{10/3}\right)^{3/8}.
$$

Zato je $\int|w|^{10/3}\ge c(M_0)>0$. Na svakoj jediničnoj kocki $Q$ standardne mreže vrijedi $\int_Q|w|^{10/3}\le(\int_Q |w|^2)^{2/3}\|w\|_{L^6(Q)}^2$. Soboljevljeva ograda na kocki i zbrajanje daju gornju ogradu $C\sup_Q(\int_Q|w|^2)^{2/3}\|w\|_{H^1}^2$. Slijedi postojanje kocke s $\int_Q|w|^2\ge c(M_0)>0$.

Uzmimo glatku nenegativnu funkciju $\psi$ jednaku jedan na $Q$, podržanu u dvostruko većoj koncentričnoj kocki i s uniformno omeđenim gradijentom. Sada

$$
c(M_0)\le\int\psi |w|^2
=\int v\cdot\operatorname{curl}(\psi w)
\le C(M_0)\|v\|_{L^2(2Q)} .
$$

Povratkom na fizičke koordinate na svakom presjeku dobivamo neku kuglu polumjera $C\sqrt{E/Y}$ s masom $|u|^2dx$ barem $c(M_0)E_*$. Polumjeri teže nuli.

**Limes u prostoru.** Na konačnom vremenskom intervalu energija i interpolacija daju $u\in L^3_{t,x}$, a Rieszove transformacije za tlak daju $p_{\rm tlak}\in L^{3/2}_{t,x}$. Po lokalnoj energetskoj jednakosti vremenska derivacija $\int\varphi |u|^2$ integrabilna je za svaki glatki kompaktni test $\varphi$, uključujući član s disipacijom. Slijedi postojanje granične mjere. Za vanjsku odsječnu funkciju koja nestaje na kugli polumjera $R$ i jednaka je jedan izvan $2R$, nakon odbacivanja nepovoljne disipacije dobivamo uniformnu gornju ogradu vanjske energije početnim repom uvećanim za

$$
C R^{-1}\int_0^T\!\int (|u|^3+|p_{\rm tlak}||u|)\,dx\,dt
+C\nu T E(0)R^{-2}.
$$

Vanjski se test može najprije dodatno odrezati na velikoj udaljenosti i zatim pustiti taj rez u beskonačnost. Stoga centri navedenih kugli ne mogu otići u beskonačnost. Izaberemo konvergentan podniz centara. Svaka okolina limesa nosi barem istu pozitivnu masu, što se vidi testiranjem funkcijom jednakom jedan na manjoj okolini. U limesu dobivamo atom.

**Posljedica.** Ako je $E_*>0$ i završna mjera nema atoma, mogući prvi slom zahtijeva $\Phi_0(t)\to\infty$ po svim vremenima, čak i bez pretpostavke o brzini udvostručenja. Jak $L^2$ limes brzine bio bi dovoljan za odsutnost atoma. Postojanje takvog limesa u mogućem trenutku sloma ne uzimamo zdravo za gotovo.

## 6. Što ostaje otvoreno

Nije dokazano da puni moment mora ostati omeđen ili da je uvijek dovoljno malen za (1). Čak i uz omeđen moment preostaje mogućnost dovoljno brzog rasta $Y$ uz koncentraciju energije. Fizičko vrijeme nije zbroj normaliziranih trajanja. Za zaključak o općem nastavku treba dodatna kontrola koncentracije ili bolja ograda koja daje nesumabilan trošak u izvornim jedinicama.

**Podloga.** G. Seregin, [A certain necessary condition of potential blow up for Navier-Stokes equations](https://arxiv.org/abs/1104.3615), teorem 1.1. T. Leslie i R. Shvydkoy, [The Energy Measure for the Euler and Navier-Stokes Equations](https://arxiv.org/abs/1705.04420), za pojam završne mjere energije. Prostorni argument, procjena bloka i ograničenja izloženi su radi neovisne stručne provjere bez tvrdnje o prvenstvu.
