# Obnova H na rekordnim blokovima · jedan račun za sve kasnije učinke izvora

**GLOBAL REGULARITY — OPEN.** Polazište [PRIORITY H, (1)–(4)](PRIORITY_H_REGENERATION_SIGNED_BLOCKS.md) na 9591c947. Uključene su dopune maina do d44fd97f. [NEMESIS i tablice](h_regeneration/README.md). U nastavku su izvedeni točni identiteti, neovisna ograda ponovnog korištenja izvora i uvjetni kriterij. Nema opće ocjene (4). Zaštićenih ¾D₃ ostaje netaknuto.

## CORE · normalizacija i izravni račun

Neka je $u$ glatka, neforsirana, solenoidalna putanja na $\mathbb R^3$, dovoljno regularna za navedene operacije, na svakom kompaktnom prefiksu od $a$ do mogućeg konačnog $T_*$. Uzimamo $Z>0$, $E=\|u\|_2^2/2$, $Z=\|\omega\|_2^2/2$, $E'=-2\nu Z$, $Y=Z'$, $H=Y/(2Z^2)$. Za puni Z i Y iz nekih ranijih tablica H bi bio upola manji. Sve se formule ovdje odnose na polunorme. Stavljamo $L=-\Delta$, $F=-\Pi\operatorname{div}(u\otimes u)$, $v=u_t=F-\nu Lu$ i $j=u_{tt}=DF[u]v-\nu Lv$. Tada

$$
Y=\langle Lu,v\rangle,\qquad
Y'=\|\nabla v\|_2^2+\langle Lu,j\rangle,\qquad
H'=\frac{ZY'-2Y^2}{2Z^3}.
$$

Oba pojavljivanja projekcije u $j$ su bitna. $H'/H=Y'/Y-2Y/Z$ koristimo samo na $H>h_0>0$. Na nuli Y ostaje prva aditivna formula. Za $L_X=\log(\max(X,h_0)/h_0)$ vrijedi $L_X'=\mathbf1_{X>h_0}X'/X$ gotovo svuda s vrijednošću nula na neaktivnom dijelu. Na skupu jednakosti derivacija apsolutno kontinuirane funkcije nula je gotovo svuda. Izolirani dodiri ne proizvode atomski član.

Tekući maksimum R je lokalno apsolutno kontinuiran. Izvan kontakta lokalno je konstantan. Na kontaktu je $(R-Z)'=0$ gotovo svuda na tom skupu, a $R'\ge0$. Tako $\rho'=\mathbf1_{\mathcal F}Y/Z$ za $\rho=\log(R/Z(a))$, $\mathcal F=\{R=Z,Y>0\}$. Nema pretpostavke o broju komponenti tog skupa.

Neka su $b=J\log 2$, $w=w_J$ iz prioriteta, $r=\rho(T)$, $T\le t_{2J}$, uz dopušten nedosegnut $t_{2J}$. Definiraj
$$
I_X(T)=\frac1b\int_{[a,T]\cap\{b<\rho<2b\}}L_X\,d\rho,\qquad
p_b(r)=
\begin{cases}
r,&0\le r\le b,\\
r-(r-b)^2/(2b),&b\le r\le 2b .
\end{cases}
$$
Na djelomičnom bloku masa mjere je $(r-b)_+/b$. Ovo još nije prosjek pune mase. Budući da $-dw=\mathbf1_{b<\rho<2b}d\rho/b$ i $\int_a^T w\,d\rho=p_b(r)$, Stieltjesova integracija daje

$$
I_H(T)=L_H(a)-w(T)L_H(T)
 +\int_{[a,T]\cap\{H>h_0\}}w\,\frac{ZY'-2Y^2}{ZY}\,dt. \tag{C1}
$$

To dokazuje (1) na dovršenom bloku. Uključuje cijeli raniji prefiks. Na izletu ispod rekorda w je konstantna, pa je doprinos razlika dviju rubnih vrijednosti $w L_H$. One ne moraju biti jednake čak ni pri povratku na isti Z. Ako su oba ruba pod pragom, potpisani doprinos cijelog izleta jest nula. Isto pravilo vrijedi za proizvoljno mnogo izleta po apsolutnoj kontinuiranosti na kompaktnom prefiksu.

## CORE · cijena bez dvostrukog knjiženja

Na dovršenom bloku pišimo $\mathbb E_b$ za prosjek po $d\rho/b$ i $C_b=\nu b/h_0$. Na fronti vrijedi $\nu d\rho/H=2\nu Z\,dt$. Točan rastav cijene glasi

$$
E(t_J)-E(t_{2J})=
2\nu\int_{[t_J,t_{2J}]\setminus\mathcal F}Z\,dt
+\nu b\,\mathbb E_b[1/H-e^{-L_H}/h_0]
+C_b(\mathbb E_b[e^{-L_H}]-e^{-I_H})
+C_b e^{-I_H}. \tag{C2}
$$

Sva su četiri člana nenegativna. Drugi koristi rez na $h_0$, treći Jensenovu nejednakost. To potvrđuje (2), uključujući moguću jednakost samo bez vremenskog gubitka izvan fronte, bez mase ispod praga i uz konstantan $L_H$ gotovo svuda po novim razinama. Pad energije na povratcima već je prvi član te jedne jednakosti.

Za $J=2^m$ tražena gornja ograda daje cijenu najmanje $\nu(\log 2)e^{-C}/[h_0(1+m\log 2)]$. Ti su blokovi disjunktni do rubova. Izostaje samo prvi konačni prefiks. I na podnizu treba divergencija odgovarajućeg reda. Dapače, uz $s_J=I_H-\log J-\log(1+\log J)$ hipotetski beskonačan niz mora imati $\sum_m e^{-s_{2^m}}/(1+m\log 2)<\infty$. To je nužnost, bez nove gornje ograde.

## CORE · puna materijalna derivacija i faktor 9/4

Neka su $n=\omega/\sqrt{2Z}$, $S=\operatorname{sym}\nabla u$, $\sigma=\langle n,Sn\rangle$, $\lambda=\|\nabla n\|^2$, $b_n=(S-\sigma)n$, $d=\Delta n+\lambda n$, $X=\|\Delta n\|$, $\alpha=Y/(2Z)=\sigma-\nu\lambda$ i $\mu=\sigma+\nu\lambda$. Koristeći $D_t n=b_n+\nu d$ i $D_t S=-S^2-\Omega^2-\nabla^2 p+\nu\Delta S$ dobiva se
$$
\sigma'=-\langle n,\nabla^2p\,n\rangle+\|b_n\|^2-\sigma^2+2\nu\langle b_n,d\rangle,\qquad
\lambda'=-2\langle b_n,d\rangle-2\nu\|d\|^2-2 C_0 .
$$
Ovdje $\Omega n=0$ i $\langle n,\Delta S\,n\rangle=0$ integralno jer $\Delta u=-\sqrt{2Z}\operatorname{curl}n$ i $\int\operatorname{curl}n\cdot(n\cdot\nabla)n=0$. Komutator je $C_0=\int S_{ij}\partial_i n_k\,\partial_j n_k$. U drugoj jednakosti prijevoz dolazi iz diferenciranja gradijenta, s predznakom minus. Tlak zadovoljava $-\Delta p=\partial_i\partial_j(u_i u_j)$. Nakon jednog poništenja miješanog rada, iz $X^2=\lambda^2+\|d\|^2$ i $\alpha\mu=\sigma^2-\nu^2\lambda^2$ slijedi

$$
R_{\mathrm{exact}}=\mu'+\alpha\mu
=-\langle n,\nabla^2p\,n\rangle+\|b_n\|^2-2\nu C_0-\nu^2 X^2-\nu^2\|d\|^2 .
$$

Za $A=\mu\sqrt Z/R^{3/2}$ i $\mathcal J=\{A>h_0\}$ stoga $(\log A)'=R_{\mathrm{exact}}/\mu-\tfrac32\rho'$ na $\mathcal J$. Na fronti je $A=H+D/Z^2$ s $D=\nu\|Lu\|^2=2\nu Z\lambda$. Razlika $\Delta(T)=I_A(T)-I_H(T)$ je nenegativna. Na $H>h_0$ njezin integrand po novim razinama je $\log(1+2D/Y)$, na $0<H\le h_0<A$ je $\log(A/h_0)$, inače nula. Time su uključeni dodiri i sve tri mogućnosti bez dijeljenja pri $Y=0$. Na povratcima se ne koristi usporedba A i H.

$$
I_H(T)=L_A(a)-w(T)L_A(T)
+\int_{\mathcal J\cap[a,T]}\!w R_{\mathrm{exact}}/\mu\,dt
-\tfrac32p_b(r)+\tfrac32\int_{[a,T]\setminus\mathcal J}w\,d\rho-\Delta(T). \tag{C3}
$$

Za $r=2b$ puna površina je $b+b/2$, pa je oduzeti član $9b/4$. Spori dio bez faktora 3/2 nije veći od $h_0 E(a)/\nu$ po istom dokazu iz (C2). Time je potvrđeno (3). U (C1) i (C3) početne vrijednosti ne treba brisati. U teorijskom cilju uzimamo $h_0\ge\mu(a)/Z(a)$, pa su obje nula.

## CORE · doseg (4) i provjera granice prethodne sile

Koristimo točno maske [MID-OUTPUT](MIDDLE_WINDOW_REMOTE_OUTPUT_RECEIVER_GATE.md), [MID-RENEWAL](MIDDLE_CORE_CAUSAL_THERMAL_RENEWAL_LEDGER.md) i koeficijente [MID-LEVERAGE](MIDDLE_CORE_HEAT_RATE_SIGNED_LEVERAGE_BRIDGE.md). Oslanjamo se na prethodne prostorne gornje procjene za $R_{\mathrm{exact}}$ iz tog lanca. Nisu identitet s $R_{\mathrm{fresh}}$. Ako je potpisana pogreška kontrolirana samo kao $\int_a^\tau e\le C$ na svim prefiksima, onda je $\int_a^T w e\le C(w(T)+\int_a^T(-dw))=C$, jer $w(a)=1$. Ovdje e uključuje izvornu aktivnu masku. Za integrabilnu nenegativnu majorantu dovoljno je $0\le w\le1$. Slijedi na dovršenom bloku

$$
I_H\le C+\int_{\mathcal J}w R_{\mathrm{fresh}}/\mu-\tfrac94 b-\Delta_J .
$$

Stoga je (4) **dovoljan otvoreni cilj**. Ne slijedi obrat i (4) se ne smije uvrstiti u (C3) kao jednakost.

Neovisna provjera [MID-TIME-IBP](MIDDLE_CORE_FULL_SOURCE_JERK_TIME_IBP.md) daje, uz trenutno zamrznute maske $P_t=P_{\mathrm{mid}}(t)$, $s=s(t)$, $\ell=t-s$,
$$
\mathcal H=F_t+\nu LF=j+2\nu Lv+\nu^2L^2u
=-\Pi\operatorname{div}(F\otimes u+u\otimes F-2\nu\sum_i\partial_i u\otimes\partial_i u).
$$
Označimo prva dva tenzorska člana nakon projekcije s $\mathcal H_N$, posljednji s $\mathcal H_\nu$. Integracija po povijesnoj varijabli r daje
$$
f=P_t\int_s^t e^{-\nu(t-r)L} F(r)dr=b_F+h_N+h_\nu,\quad
b_F=\ell P_te^{-\nu\ell L}F(s),\quad
h_i=\int_s^t(t-r)P_t e^{-\nu(t-r)L}\mathcal H_i(r)\,dr .
$$
Drugi izbor težine dao bi $\ell P_tF(t)-\int_s^t(r-s)P_te^{-\nu(t-r)L}\mathcal H(r)dr$. Završna sila u tom izrazu nije ocijenjena kao mala. Nema derivacije s ili $P_t$ po t u ovom koraku.

Za $D_R=2+R/Z_{\mathrm{ref}}$ i $s=t-8\log D_R/(\nu K^2)$ vrijedi
$\|\nabla b_F\|\le C\ell M^{5/2}D_R^{-8}\sqrt{R}=O(D_R^{-5})$.
Na grani $s=a$, poslije bilo kojeg fiksnog lokalnog vremena $\delta>0$ faktor $e^{-\nu\delta K^2}$ pobjeđuje svaki polinom trenutnog Z. Na ranom kompaktnom prefiksu sve je omeđeno. U procjeni miješanog rubnog rada najviša potencija je $M^3\sqrt{1+Z}\|\nabla b_F\|+\nu M^{3/2}N^2\|\nabla b_F\|$, uz moguć korijen logaritma iz grupiranja. To je $O(D_R^{-3/2}\sqrt{\log(2+D_R)})$ na prvoj grani, prije dijeljenja s $\mu\ge h_0 R$. Na drugoj je uniformno omeđeno. Član s dva $b_F$ je slabiji na repu. To provjerava apsolutnu integrabilnost rubne razlike na svim prefiksima do konačnog kandidata za slom. Dopušteno je zadržati je točno, što činimo u nastavku.

## GENESIS · jedna povijest izvora za cijeli blok

Neka su $B_t$ realna simetrična polarizacija preostale razlike kvadrata deformacije i Hessiana tlaka, $\ell_t$ preostali komutator s koeficijentom $-2\nu$. Obje forme sadrže iste maske uređenih parova donora, izlaza i primatelja kao u MID-OUTPUT. Zadržavamo puni $n$, stvarni $\sigma_{\mathrm{mid}}$ i upravo izvorni trošak
$$
D_0=\sigma_{\mathrm{mid}}^2+\nu^2(X^2/8-X_*^2/16-X^2/32+\|d\|^2)
\ge\nu^2 X^2/32,
$$
gdje je $X_*$ već izdvojeni rep iz MID-CROSS. U $R_{\mathrm{fresh}}=B_t(f,f)+\ell_t(f)-D_0$ zadržavamo $b_F$ i sve linearne članove. Za $U_i(r)=P_t e^{-\nu(t-r)L}\mathcal H_i(r)$ dobivamo

$$
\begin{aligned}
B_t(f,f)={}&B_t(b_F,b_F)+2B_t(b_F,h_N+h_\nu)
 + B_t(h_N,h_N)+B_t(h_\nu,h_\nu)\\
&+2\int_{s<r<q<t}(t-r)(t-q)
\big[B_t(U_N(q),U_\nu(r))+B_t(U_\nu(q),U_N(r))\big]\,dr\,dq .
\end{aligned}
$$

Simetrija zamjenjuje mjesta u formi. Ne zamjenjuje vremena dvaju različitih izvora. Dijagonala je nulte mjere. Niti jedan trokut nema dodijeljen predznak.

Za nastavak koristimo stvarni $f=b_F+h_N+h_\nu$ na jednom mjestu u formi, a na drugom izvorni Duhamelov integral. Na solenoidalnom $L^2$ uvedimo Rieszov vektor $g_t=g_{B,t}+g_{\ell,t}$ zadan s
$$
\langle g_t,z\rangle=B_t(f,P_tz)+\ell_t(P_tz).
$$
Ovo je kontrakcija jednog mjesta, zato nema faktora dva. Vektor postoji zbog konačnog reza na svakom kompaktnom prefiksu i procjena niže. Za dovršeni blok stavimo

$$
\begin{aligned}
\mathfrak D_J&=\tfrac94 b+\Delta_J+\int_{\mathcal J\cap[a,t_{2J}]}wD_0/\mu\,dt,\\
W_J(r)&=\int_{\mathcal J\cap[a,t_{2J}]}
\mathbf1_{\{s(t)\le r\le t\}}
\,w(t)e^{-\nu(t-r)L}g_t/\mu(t)\,dt .
\end{aligned}
$$

Premještanje toplinskog operatora na test i Fubini na kompaktnom prefiksu daju točno

$$
\mathrm{LHS}(4)=\int_a^{t_{2J}}\langle F(r),W_J(r)\rangle\,dr-\mathfrak D_J. \tag{G1}
$$

Svi prijemi istog izvora u trenutku r sabiru se prije ocjene. Pri svakoj pojavi drukčijeg J radi se o novom testu na istoj putanji. Testovi različitih J ne zbrajaju se kao troškovi. $W_J$ se može rekonstruirati poslije bloka, ne pretpostavljamo da je u trenutku r poznat. Nema prijenosa w s t na r, rezanja na zadnji uspon ili diferenciranja indikatora. Za prostornu provjeru $\langle F,W_J\rangle=\int(u\otimes u):S(W_J)$ jer je test solenoidalan. Particija jedinice u **tom** integrandu prati različita mjesta istog izvora. Pri lokalizaciji prije integracije po dijelovima ostaju članovi s gradijentima particije i lokalni tlak. Poništavaju se tek u punom zbroju. Usporedi [materijalne zone](MIDDLE_CORE_MATERIAL_ZONE_SOURCE_REPLAY.md).

## DOKAZANO · koliko košta izvor po ljuskama

Sve potencije frekvencija i usporedbe u nastavku koriste fiksne referentne jedinice, uključujući $Z_{\mathrm{ref}}$. Konstante smiju ovisiti o njima, $\nu$, podacima, početnom glatkom prefiksu i konačnom horizontu, nezavisno od J i reza prije $T_*$. Pišimo $P_m$ za oštru ljusku $[m,2m)$, $m=2^k$, $k\in\mathbb Z$. Tada

$$
a_m=m^{-1/2}\int_a^{T_*}\|P_m F(r)\|_2\,dr,\qquad
\sum_m a_m\le C\int_a^{T_*} Z\,dr\le C E(a)/(2\nu). \tag{G2}
$$

Za dokaz je dovoljno zbrojiti $m^{1/2}\|P_m(u\otimes u)\|_2$. Stavimo $x_l=l\|P_lu\|_2$ i uredimo ulaze $l\le p$. Ako je $l\le p/4$, izlaz je $m\asymp p$. Bernsteinova ocjena za niži ulaz daje najviše $C(l/p)^{1/2} x_lx_p$. Ako je $p/4<l\le p$, tada $m\le4p$. Ocjena iz $L^1$ u $L^2$ na ljusci daje najviše $C(m/p)^2 x_l x_p$. Oba geometrijska zbroja ograničena su s $C\sum_l x_l^2$ po Cauchyju. Lerayeva projekcija je kontrakcija u $L^2$. Konačne rezove uklanjamo konvergencijom produkta u $L^1$ na svakom vremenu, zatim Fatouom i Tonellijem. Ovo koristi samo istu običnu energiju. Ne dodaje se Jensenu kao drugi izvor energije.

## DOKAZANO · odgovori po vremenu, frekvenciji i udaljenosti od rekorda

Stavimo $z=1+Z/Z_{\mathrm{ref}}$, $\bar m=1+m$, $\lambda_N=\|\nabla P_{\le N}n\|^2\le\min(X,N^2)$. Za primljenu ljusku $K\le2m$, $m\le2M$ pa $c\bar m\le z\le C\bar m^{10/3}$. Na $\mathcal J$ vrijedi $\mu\ge h_0R\ge c z$. Imamo
$$
\|P_m g_{B,t}\|_2\le C m^{5/2}\sqrt z\,\lambda_N^{3/4},
\qquad \|P_m g_{\ell,t}\|_2\le C\nu m^{5/2}\lambda_N. \tag{G3}
$$

Doista, za jedinični test iz ljuske Fourierova $L^1$ norma gradijenta ne prelazi $C m^{5/2}$. U vrijednosti četverostruke kontrakcije primijenimo trokut na **Fourierove koeficijente**. Svaka uređena četvorka ulazi s ograničenim multiplicitetom, jer preostale maske samo odabiru članove. Hessian tlaka koristi množitelj reda nula na produktu dvaju gradijenata iz Poissonove jednadžbe. Sada se pozitivna majoranta smije proširiti na sve četvorke s oba primatelja do N. Drugi ulaz daje $\|\nabla f\|_2\le C\sqrt z$ po ocjeni starog dijela. Preostala konvolucija dviju apsolutnih Fourierovih amplituda primatelja ima $L^2$ normu najviše $C\lambda_N^{3/4}$. To je Plancherel i interpolacija $L^4$ između $L^2$ i $L^6$ na inverzu apsolutne amplitude. Za komutator konvolucija dvaju gradijenata primatelja u $L^\infty$ Fourierova prostora iznosi najviše $\lambda_N$ po Cauchyju. To dokazuje obje ocjene bez gubitka zbog broja maski.

Pišimo $d_J=\mathbf1_{\mathcal J}wD_0/\mu$, s nulom izvan bloka i njegova prefiksa. Iz (G3) i $\nu^2 X^2\le32D_0$ slijedi
$$
\mathbf1_{\mathcal J}w\frac{\|P_m g_{B,t}\|}{\mu}
\le C m^{5/2}\bar m^{-1/8} d_J^{3/8},\qquad
\mathbf1_{\mathcal J}w\frac{\|P_m g_{\ell,t}\|}{\mu}
\le C m^{5/2}\bar m^{-1/2} d_J^{1/2}.
$$
Na primjer, prvi preostali faktor je $\sqrt z/\mu^{5/8}$. Integracijom u t s toplinskim faktorom $e^{-\nu m^2(t-r)}$ čije su norme u $L^{8/5}$ i $L^2$ redom $C_\nu m^{-5/4}$ i $C_\nu m^{-1}$ dobivamo uniformno u r
$$
\begin{aligned}
m^{1/2}\|P_m W_{B,J}\| &\le C\bar m^{13/8}\mathfrak D_J^{3/8},\\
m^{1/2}\|P_m W_{\ell,J}\| &\le C\bar m^{3/2}\mathfrak D_J^{1/2}. \tag{G4}
\end{aligned}
$$

Ocjene vrijede i uz dodatne indikatore vremena prijema, ovisne o r i m. Obje koriste **veličinu** istog $D_0$ u ogradi norme. U (G1) $D_0$ se oduzima jednom.

**Posljedica.** U beskonačnom nizu dovršenih blokova $\mathfrak D_J\ge9J\log 2/4\to\infty$. Za svaki fiksni m obje desne strane podijeljene s $\mathfrak D_J$ teže nuli. Uniformno su omeđene do $m\le C_1\mathfrak D_J^{5/13}$ za kvadratni član i do $m\le C_1\mathfrak D_J^{1/3}$ za komutator, za svaki fiksni $C_1$. Iz (G2) i dominirane konvergencije ukupni doprinos tih dijelova je $o(\mathfrak D_J)$ čak u apsolutnoj procjeni po izvoru. Posebno, isti ograničeni skup frekvencija ne može beskonačnim ponavljanjem sam platiti traženi rast.

Na bilo kojem skupu prijema s $\nu\lambda\le C_2\mu$ (posebno gdje je $\sigma\ge0$, što uključuje $Y\ge0$) dobiva se više. U (G3) nakon dijeljenja s $\mu$ ostaje najviše $Cm^{5/2}z^{1/4}$ i $Cm^{5/2}$. S $L^1$ normom toplinske jezgre i faktorom $m^{1/2}$ to daje $C\bar m^{11/6}$ i $C\bar m$. Za te prijeme dopušteni rubovi rastu do $C_1\mathfrak D_J^{6/11}$ i $C_1\mathfrak D_J$ redom. Na povratima s negativnim rastezanjem i malim $\mu/(\nu\lambda)$ ostaje (G4).

**Veliko kašnjenje.** Uzmimo $\tau_m=5\log(2+m)/(\nu m^2)$. U (G3) sada koristimo $\lambda_N\le N^2\le C z^2$. Nakon dijeljenja s $\mu$ obje desne strane su najviše $Cm^{5/2}z$. Za $t-r>\tau_m$ zato vrijedi
$$
m^{1/2}\|P_m W_{J,\mathrm{far}}(r)\|\le C\bar m^{13/3}(2+m)^{-5}.
$$
Po (G2) ovaj dio ima cijenu **$O(1)$** istodobno za sve frekvencije, sve povratke i sve blokovne testove pojedinačno. Definicija po ljusci uklanja samo doprinos izvan danog kašnjenja u toj ljusci. Presjek sa stvarnim prozorom $s(t)\le r\le t$ ostaje.


## GENESIS · daljnje suženje na stvarno poravnati dio

Za $\Psi_{Jm}=P_m W_J-P_m W_{J,\mathrm{far}}$, $F_m=P_m F$ uvedimo **potpisani** koeficijent
$$
p_{Jm}(r)=\frac{\sqrt m\,\langle F_m(r),\Psi_{Jm}(r)\rangle}
{\mathfrak D_J\|F_m(r)\|_2},\qquad
d\gamma(m,r)=m^{-1/2}\|F_m(r)\|_2\,dr
$$
s m brojivim, $p=0$ pri nultom nazivniku ili iza $t_{2J}$. Mjera $\gamma$ je fiksna za cijelu putanju. Zbog (G2) konačna je i zbog (G4) $p\to0$ za svaki fiksni m uniformno po r. Ovo sprječava obnavljanje tražene cijene čak i pri velikom odzivu okomitom na stvarnu silu.

Odaberimo $c_m\ge1$ neovisno o J sa $\sum c_m a_m<\infty$. Uvijek možemo uzeti 1. Može se čak uzeti $c_m\to\infty$ grupiranjem repova zbroja (G2) od mjesta na kojima su manji od $2^{-k}$ s težinom k. To je egzistencijalni test, bez zahtjeva da takve repove znamo unaprijed. Neka

$$
\mathcal P_J=\mathfrak D_J\int_{\{|p_{Jm}|>c_m\}}p_{Jm}\,d\gamma,\qquad
\mathcal C_J=\mathfrak D_J\int_{\{|p_{Jm}|\le c_m\}}p_{Jm}\,d\gamma.
$$

Predznaci na obje strane reza ostaju. Dominirana konvergencija daje $\mathcal C_J=o(\mathfrak D_J)$. Za divergirajući izbor $c_m$ svaki niz preostalih izvora ima $m/\mathfrak D_J^{1/3}\to\infty$ po (G4). Ima i $r\to T_*$ jer se $t-r\le\tau_m\to0$, a na svakom ranijem kompaktnom prefiksu M je omeđen. Dakle $\gamma\{|p|>c_m\}\to0$ čak i kada se aktivno mjesto mijenja. Ovo ne zaključuje da rad na tom skupu teži nuli.

**Još jedan rez po kašnjenju.** Neka je
$$
V_{Jm}=\bar m^{13/8}\mathfrak D_J^{-5/8}+
\bar m^{3/2}\mathfrak D_J^{-1/2}.
$$
Za prijeme s $\nu m^2(t-r)>2\log^+(V_{Jm}/c_m)$ primijenimo (G4) s pola eksponenta u toplinskoj jezgri. Druga polovica daje faktor $\min(1,c_m/V_{Jm})$. Tako se taj dio nakon normalizacije majorira s $C c_m$ i za svaki fiksni m teži nuli. Može se izostaviti uz grešku $o(\mathfrak D_J)$ čak na prethodno odabranom skupu izvora. Time se za rubne frekvencije prozor još skraćuje. Taj mali član zadržavamo unutar $\mathcal P_J$ kada ispitujemo logaritamski rub.

## Što bi zatvorilo (4)

Iz (G1) slijedi
$$
\mathrm{LHS}(4)=\mathcal P_J+\mathcal C_J-\mathfrak D_J+O(1). \tag{G5}
$$
Na hipotetskoj singularnoj putanji iz CORE i $I_H\ge0$ nužno je
$\liminf_J\mathcal P_J/\mathfrak D_J\ge1$. Mora postojati stvarna koncentracija **neto** rada na skupovima izvora sve manje mjere. Ne može je nositi samo velik broj posjeta istom donoru. Nije isključena obnova iste strukture koja seli rad na sve više frekvencije.

**UVJETNO.** Dovoljno je $\limsup_J\mathcal P_J/\mathfrak D_J<1$. Neovisan jači uvjet je uniformna integrabilnost pozitivnih dijelova $p_{Jm}$ s obzirom na $\gamma$, primjerice $\sup_J\int(p_{Jm}^+)^{1+\epsilon}d\gamma<\infty$ za neki $\epsilon>0$. Na skupu koji nosi preostali rad Hölder daje faktor $\gamma\{|p|>c_m\}^{\epsilon/(1+\epsilon)}\to0$. Negativni dio ostaje u (G5). Dovoljna je i ograda norme $\sqrt m\,\|\Psi_{Jm}\|/\mathfrak D_J$ neovisna o m, r i J. Ti su uvjeti iskazi o odgovoru pune sile, a njihova univerzalna valjanost nije dokazana.

**OTVORENO.** Kod graničnog omjera jedan ne može se odbaciti $o(\mathfrak D_J)$ u odnosu na logaritam. Najmanji ovdje izolirani zadatak s točnošću do omeđene konstante glasi
$$
\mathcal P_J\le
\mathfrak D_J-\mathcal C_J+\log J+\log(1+\log J)+C. \tag{G6}
$$
Na desnoj strani $\mathcal C_J$ je stvarni poznati potpisani integral iz komplementa istog reza. Sama (G6) je redukcija, ne dokaz. Iz energijske mjere može se dokazati nestajanje mase izvora, ali u (G4) za $m\gg\mathfrak D_J^{1/3}$ nedostaje kvantitativna kontrola brzine rasta i orijentacije odgovora prema toj masi. Identiteti $\langle F,u\rangle=\langle F,\omega\rangle=0$ dopuštaju oduzimanje zajedničke kombinacije od cijelog $W_J$ prije razlaganja. To ne vrijedi pojedinačno na odabranim ljuskama. Pozitivnost jednoga vremenskog trokuta, mjerenje neto primitka pojasa ili slom numeričke rezolucije ne rješavaju (G6).

**GLOBAL REGULARITY — OPEN.** Sve ocjene stvarne putanje do (G5) zadržavaju isti početak, sve ranije prefikse i postojeće maske. Veza s (4) koristi navedene ranije prostorne procjene. Nema novog trošenja ¾D₃.


## GENESIS · drugi napad na (G6), koji ulaz može obnavljati rad

**DOKAZANO.** Možemo suziti i izvore *unutar* preostalog skupa. Neka je $V_m(r)$ bilo koji solenoidalni dio sile na izlaznoj ljusci m s
$$
\|V_m(r)\|_2\le B\sqrt{R(r)} .
$$
Za bilo koju mjerljivu funkciju $|\theta_m(t,r)|\le1$ definirajmo
$$
v_m(t)=\int_{s(t)}^t \theta_m(t,r) e^{-\nu(t-r)L}P_t V_m(r)\,dr,\qquad v_*=\sum_m v_m .
$$
Za svaki dovršeni blok vrijedi
$$
\int_{\mathcal J\cap[a,t_{2J}]}\frac{w}{\mu}
\big(|B_t(f,v_*)|+|\ell_t(v_*)|\big)\,dt
\le C B (1+\sqrt{\mathfrak D_J}). \tag{G7}
$$
Na lijevoj strani B s indeksom je forma, a B bez indeksa u ogradi veličina ulaza. Nema pretpostavke male amplitude ni konačnog broja prijema. Procjena vrijedi i za test ograničen indikatorom iz definicije $\mathcal P_J$ jer on ovisi samo o m i r.

**Dokaz.** Na svakom prijemu $\|\widehat{\nabla v_m}\|_1\le C_\nu B\sqrt{R(t)}\,m^{1/2}$ po integralu toplinske jezgre i volumenu ljuske. Zbroj do $2M$ za komutator daje $C B\sqrt{Rz}\lambda\le C B\sqrt{Rz}X$. Za kvadratni član nije dovoljno jednostavno uzeti M u tom zbroju. Postavimo $x=1+X$. Za $m\le\sqrt x$ zbrojimo $m^{1/2}$ geometrijski do $C x^{1/4}$ i primijenimo dokaz (G3) na drugi ulaz i primatelje. Dobivamo $C B\sqrt{Rz}\,x^{1/4}x^{3/4}$.

Za $m>\sqrt x$ barem jedan od tri druga faktora $f,n,n$ ima frekvenciju iznad $m/4$, jer se četiri frekvencije zbrajaju u nulu. Ovo vrijedi i za Hessian tlaka nakon obiju projekcija. Za f vrijedi
$$
\|\nabla P_{\ge m/4} f\|_2\le C\sqrt z\, x/m^2.
$$
Doista, za $P_tu$ to slijedi iz $\omega=\sqrt{2Z}n$ i dviju derivacija na n. Za o iz MID-RENEWAL imamo $M^2\|\nabla o\|_2\le C$ na svim prefiksima, jer je $M\lesssim 1+R$, a prigušenje $D_R^{-8}$ na prvoj grani nadjačava $\sqrt R$. Na grani $s=a$ koristimo eksponencijalno prigušenje izvan kratkog početnog prefiksa. Na tom prefiksu vrijedi lokalna ograda. Dakle procjena vrijedi i za $f=P_tu-o$. Za visoki primatelj koristimo
$$
\left\|\mathcal F^{-1}\big(\mathbf1_{|\xi|\ge m/4}|\widehat n|\big)\right\|_4
\le C m^{-5/4}X .
$$
Slijedi interpolacijom iz $L^2$ ograde $C X/m^2$ i gradijentne $C X/m$. Drugi primatelj ima $L^4$ ogradu $C x^{3/8}$. Zato u odnosu na ocjenu s $x^{3/4}$ na paru primatelja dobivamo faktor $(\sqrt x/m)^{5/4}$, a za visoki f faktor $(\sqrt x/m)^2$. Oba su dovoljna za sumiranje s $m^{1/2}$ od $\sqrt x$ do beskonačnosti, s rezultatom najviše $C x^{1/4}$. Trostruko prekrivanje ovdje je samo u majoranti apsolutnih Fourierovih amplituda. Potpisani račun ima svaki član jednom. Konačna ograda za brojnike je $C B\sqrt{Rz}(1+X)$. Integracija koristi
$$
\int_{\mathcal J} w\frac{R z}{\mu}\le C\int_a^{T_*} z\,dt<\infty,\qquad
\int_{\mathcal J} w\frac{(1+X)^2}{\mu}\le C(1+\mathfrak D_J).
$$
Ovo je Cauchyjeva procjena veličine, bez prebacivanja dijela $D_0$ na drugu stranu bilance.

**Fizički doseg.** Ako je jedan ulaz u stvarnom $u\cdot\nabla u$ ispod rubne frekvencije k, njegov cijeli doprinos zadovoljava pretpostavku (G7) s $B=C_E k^{3/2}$. Uzmemo disjunktno
$$
u_{\le k}\cdot\nabla u+u_{>k}\cdot\nabla u_{\le k}
$$
i primijenimo $-\Pi$. Prvi član koristi $\|u_{\le k}\|_\infty\le C k^{3/2}\sqrt{2E(a)}$, a drugi $\|\nabla u_{\le k}\|_\infty\le C k^{3/2}\sqrt{2Z(r)}$. Vrijedi za sve izlaze, čak kada visoki partner neprestano mijenja frekvenciju. Ovo uklanja kao jedini uzrok i isti niski ulaz koji iznova stvara silu na **različitim** visokim izlazima.

**Konačni rez.** Za svaki blok možemo izabrati, primjerice, $k_J=\mathfrak D_J^{1/6}$ i $B_J=\mathfrak D_J^{1/3}$ u fiksnim jedinicama. Unutar $\mathcal P_J$ odbijmo najprije prethodni dio s jednim niskim ulazom. Za ostatak stavimo
$$
V_{Jm}= -P_m\Pi(u_{>k_J}\cdot\nabla u_{>k_J}),\quad
\mathcal U_J=\sum_m\int_{\{|p_{Jm}|>c_m,\ \|V_{Jm}\|_2>B_J\sqrt{R(r)}\}}
\langle V_{Jm}(r),\Psi_{Jm}(r)\rangle\,dr .
$$
Rez po p i dalje je izračunan na **punoj sili**. Uklonjeni visoko-visoki dio sada zasebno zadovoljava (G7). Uz $\mathcal B_J=\mathcal P_J-\mathcal U_J$ dobivamo
$$
|\mathcal B_J|\le C(k_J^{3/2}+B_J)(1+\sqrt{\mathfrak D_J})=O(\mathfrak D_J^{5/6}).
$$
Općenito vrijedi $o(\mathfrak D_J)$ za $k_J=o(\mathfrak D_J^{1/3})$, $B_J=o(\sqrt{\mathfrak D_J})$. Na singularnoj povijesti zato mora vrijediti $\liminf\mathcal U_J/\mathfrak D_J\ge1$. Ako je taj omjer uzduž ijednog beskonačnog podniza odmaknut ispod 1, već to proturječi (G5) i $I_H\ge0$. Ovdje proturječje proizlazi iz negativnog iznosa reda $\mathfrak D_J$, pa nije potreban Jensenov divergentan podred. Za samu logaritamsku ogradu na rijetkom podnizu taj bi dodatni uvjet i dalje bio potreban.

**OTVORENO nakon drugog reza.** Ostaje rad dvaju rastućih ulaza, s jakim visokim izlazom, kratkom memorijom i stvarnim poravnanjem pune sile s budućim odzivom. U (G6) treba dokazati
$$
\mathcal U_J\le\mathfrak D_J-\mathcal C_J-\mathcal B_J+
\log J+\log(1+\log J)+C. \tag{G8}
$$
Ni $O(\mathfrak D_J^{5/6})$ nije dovoljno malen za ispuštanje potpisanog ruba na pragu. Nijedna procjena ne ograničava univerzalno taj zadnji visoko-visoki rad. Lokalni prostorni križni član također ne daje takvu ogradu, usporedi [korekciju granice](MIDDLE_CORE_SPATIAL_DONOR_EXACT_RK3_ADJOINT.md).


## Prostorna provjera istog ostatka · bez pretpostavke stalnog mjesta

Usporedba s [MID-ZONES-HARDY](MIDDLE_CORE_ALL_MATERIAL_ZONES_HARDY_HEAT_LEDGER.md) na mainu d44fd97f. Sljedeći korak radi izravno u (G8). Kritično je da (G7) vrijedi za proizvoljan solenoidalni ulaz s navedenom $L^2$ ogradom, uključujući projekciju lokaliziranog polja.

Stavimo $b_J=\mathfrak D_J^{1/3}$ u fiksiranim jedinicama, $v=u_{>k_J}$, $V=-\Pi(v\cdot\nabla v)$ i
$$
\Omega_J(r)=\{x: |u(r,x)|> b_J,\quad |\nabla u(r,x)|>b_J\sqrt{R(r)}\}.
$$
Na komplementu je ili $|v|\le b_J+C_E k_J^{3/2}$ ili $|\nabla v|\le (b_J+C k_J^{3/2})\sqrt R$ po Bernsteinu za odrezani dio. Koristeći $\|\nabla v\|_2\le\sqrt{2R}$ u prvoj zoni i $\|v\|_2\le\sqrt{2E(a)}$ u drugoj, dobivamo
$$
\|\Pi(\mathbf1_{\Omega_J^c}\,v\cdot\nabla v)\|_2\le C(b_J+k_J^{3/2})\sqrt R .
$$
Stoga u $\mathcal U_J$ smijemo **na već odabranim parovima $(m,r)$** rastaviti $V_{Jm}=P_m V$ na projekciju transporta iz $\Omega_J$ i njegova komplementa. Ne preračunavamo prag, $\Psi$, p ili test na lokaliziranoj sili. Neka je
$$
\mathcal T_J=
-\sum_m\int_{\{|p_{Jm}|>c_m,\ \|V_{Jm}\|>B_J\sqrt R\}}
\int_{\Omega_J(r)} (v\cdot\nabla v)(r,x)\cdot\Psi_{Jm}(r,x)\,dx\,dr.
$$
Test je već projiciran, pa izostanak ispisanog $P_m\Pi$ u zadnjem skalaru ništa ne uklanja. Puni tlak je i u odzivu i u izvornom odabiru. Ovo je lokalizacija transporta prije Lerayeve projekcije. Ne identificiramo je s $\mathbf1_{\Omega_J} V$, niti s tlakom stvorenim isključivo unutar zone. Ne deriviramo rub zone. Iz (G7)
$$
\mathcal I_J=\mathcal U_J-\mathcal T_J=O(\mathfrak D_J^{5/6}),\qquad
|\Omega_J(r)|\le 2/b_J^2 .
$$
Volumen slijedi iz $\|\nabla u\|_2^2=2Z\le2R$. Štoviše, $\int_a^{T_*}\int_{\Omega_J(r)}|\nabla u|^2\to0$ po dominiranoj konvergenciji i običnoj energiji. To nije ocjena rada protiv testa koji sam raste.

**Kontrola punog tlaka po mjestu.** Postoji i druga, zasebna varijanta. Budući da $\|V\|_1$ ne slijedi iz ograničenosti Lerayeve projekcije na $L^1$, koristimo $\|V\|_{3/2}\le CZ$ iz Soboljeva i ograničenosti projekcije na $L^{3/2}$. Za $\Lambda_J=b_J^4 R^2/Z^3$ imamo
$$
\|\mathbf1_{|V|\le\Lambda_J}V\|_2^2\le C\Lambda_J^{1/2}Z^{3/2}=C b_J^2 R .
$$
To omogućuje alternativnu primjenu (G7) na $P_m\Pi(\mathbf1_{|V|\le\Lambda_J}V)$ za istu $\mathcal U_J$. Dva različita potpisa ne smiju se presjeći ili zbrojiti bez korekcije projekcije. Posebno je tlak nelokalan. Prag $\Lambda_J$ ne mora rasti na svakoj putanji.

**Zadnja izolirana nejednakost.** Za prvu lokalizaciju potrebno je još samo ograničiti
$$
\mathcal T_J\le\mathfrak D_J-\mathcal C_J-\mathcal B_J-\mathcal I_J+
\log J+\log(1+\log J)+C. \tag{G9}
$$
Na bilo kojoj hipotetskoj singularnoj povijesti $\liminf\mathcal T_J/\mathfrak D_J\ge1$. Dovoljan bi bio i strogi manjak tog omjera duž beskonačnog podniza, kao u (G8). Ni sve manja mjera $\Omega_J$ ni mala masa izvora iz (G2) ne dokazuju takav manjak. Rez dopušta proizvoljne migracije, raspade, ponovne koncentracije i oba vremenska redoslijeda. Nije utvrđeno može li to ista 3DNS putanja ostvariti. **OPEN.**

## Završni test · dovoljno je kontrolirati red rasta odziva

Nakon objave prvog računa main 3aa7da60 donosi [neovisni kontratest nulte međuzonske razmjene i adjungirani test](MIDDLE_CORE_KINETIC_ZONE_TRANSFER_COUNTERTEST_AND_ADJOINT.md). Za njegovu Hardy–BMO procjenu ovdje koristimo **blokovnu težinu** $w_J$ iz (G1). U ovom računu dovoljan je i veliki O na podnizu, bez zahtjeva malog o. To proizlazi iz sljedeće neovisne ograde za rano vrijeme izvora.

**DOKAZANO.** Za svaki fiksni $\tau<T_*$ vrijedi
$$
\sup_J\int_a^{\min(\tau,t_{2J})}|\langle F(r),W_J(r)\rangle|\,dr<\infty . \tag{G10}
$$
Naime, fiksirajmo $\tau<\tau'<T_*$. Za prijeme $t\le\tau'$ sve su frekvencije testa unutar fiksnog kompaktnog prstena i (G3) je uniformna po lokalnoj glatkoći. Za $r\le\tau$ i $t>\tau'$ imamo kašnjenje barem $\tau'-\tau$. Kao u dokazu velikog kašnjenja slijedi
$$
m^{1/2}\|P_m W_{J,t>\tau'}(r)\|\le
C\bar m^{13/3}\exp[-\nu m^2(\tau'-\tau)].
$$
Desna strana je omeđena nezavisno od m i J. Primijenimo (G2). Konstanta u (G10) može eksplodirati kad $\tau\to T_*$, pa upravo ovdje treba paziti na redoslijed limesa.

Neka je $W_J^\perp=W_J-\beta_J(r)u-\zeta_J(r)\omega$ za proizvoljne mjerljive realne koeficijente. Nije nužno uzeti ortogonalnu projekciju u $L^2$. Dovoljno je da se radi o cijelom testu prije rezova. Zbog $\langle F,u\rangle=\langle F,\omega\rangle=0$ u (G10) i (G1) smijemo koristiti $W_J^\perp$. Drugo poništenje slijedi iz $F=\Pi(u\times\omega)$. Na kasnom dijelu $[\tau,t_{2J}]$ imamo, za **isti** potpisani integral $I_{\mathrm{kasno}}=\int_\tau^{t_{2J}}\langle F,W_J^\perp\rangle$,
$$
\begin{aligned}
|I_{\mathrm{kasno}}|&\le C\left(\int_\tau^{T_*} Z\,dr\right)
 \|W_J^\perp\|_{L^\infty_t L^3_x},\\
|I_{\mathrm{kasno}}|&\le C\sqrt{E(a)}\left(\int_\tau^{T_*} Z\,dr\right)^{1/2}
 \|W_J^\perp\|_{L^2_t \mathrm{BMO}_x}.
\end{aligned}
$$
Prva ograda koristi $\|F\|_{3/2}\le CZ$. Druga koristi div–curl procjenu na $u\cdot\nabla u_i$ i dualnost Hardy–BMO kao u povezanom radu. Nema prostornog rezanja tog produkta. Norme se mogu uzeti na cijelom prefiksu do $t_{2J}$. Dvije alternative ne zbrajamo.

**Nužna divergencija na singularnoj povijesti.** Za svaku od tih normi $\mathscr X$ zasebno vrijedi
$$
\lim_{J\to\infty}
\frac{\inf_{\beta_J,\zeta_J}\|W_J-\beta_J u-\zeta_J\omega\|_{\mathscr X}}
{\mathfrak D_J}=+\infty . \tag{G11}
$$
Za dokaz pretpostavimo omeđenost omjera na nekom beskonačnom podnizu i uzmimo koeficijente unutar jedne jedinice od infimuma. Podijelimo (G1) s $\mathfrak D_J$. Najprije šaljemo J u beskonačnost **za fiksni** $\tau$. Raniji dio izvora nestaje po (G10) jer $\mathfrak D_J\to\infty$. Zatim šaljemo $\tau$ prema $T_*$. Obična energetska jednakost daje $\int_\tau^{T_*} Z\to0$, neovisno o preostaloj vrijednosti E. Nestaje i kasni dio. Lijeva strana (G1) podijeljena s $\mathfrak D_J$ sada teži $-1$, u proturječju s CORE, koji joj daje donju ogradu $-C/\mathfrak D_J$.

**UVJETNO.** Dovoljna je stoga ograda bilo koje od tih normi reda $O(\mathfrak D_J)$ čak na beskonačnom podnizu. Dokaz ne koristi slabu kompaktnost BMO ni kontrolu koeficijenata projekcije. Zaključak (G11) odnosi se na blokovni test, bez prijenosa normi na lokalizirane dijelove (G9). **OTVORENO** ostaje dokazati takvu kontrolu iz 3DNS ili ograničiti izravno potpisani rad u (G9). Kontratest nulte međuzonske razmjene ne dokazuje ni jedno ni drugo.
