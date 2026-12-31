# CORE · Gram na rastućim terminalima i neovisna provjera izvoda

31. prosinca 2026. · CORE-GRAM-GROW-v1

[Izvod, 13 stranica](gram_growing_terminals/DRNAS_Gram_rastuci_terminali.pdf) · [izvor](gram_growing_terminals/gram.tex) · [izvorne provjere](gram_growing_terminals/DRNAS_Gram_terminali_provjere.zip) · [druga implementacija](gram_growing_terminals/independent.py) · [rezultati](gram_growing_terminals/independent.json)

Polazišta su [prethodni p3 audit](MIDDLE_CORE_P3_GRAM_JERK_INDEPENDENT_AUDIT.md), [spektralni rep](MIDDLE_CORE_PRESSURE_GRAM_SPECTRAL_TAIL_ANALYTIC_FRAME.md), [materijalna bilanca](MIDDLE_CORE_MATERIAL_GRAM_FRAME_PRESSURE_HESSIAN.md) i [terminalna uniformnost i izravni Gram](MIDDLE_CORE_TERMINAL_UNIFORMITY_PDF_AND_DIRECT_GRAM_RATE.md).

**Ishod ponovnog izvođenja i testiranja je PASS za iskazane dosege.** Ovdje je riječ o drugoj matematičkoj provjeri i neovisnoj računskoj implementaciji unutar projekta. Vanjska recenzija i formalna provjera PDE dokaza nisu provedene. Opća regularnost je otvorena. Rezerva ¾D₃ ostaje netaknuta.

## 1. Tri različite veličine

Na jednoj glatkoj putanji neforsirane 3DNS na $\mathbb R^3$, $u_0\in H^s_\sigma$, $s>5/2$, $\nu>0$, koristimo $X=\|\nabla u\|_2^2$, $Y=\|\Delta u\|_2^2$, $b=\nabla p=-Q(u\cdot\nabla u)$, pasivni $K=U(T,t)$ i $a=Ku$. Za $q=\nabla\Psi$ sonde su $A_d=Qq(u)$, $A_c=QK^*q(a)$, $A_r=A_d-A_c$. U obitelji 49+2 ima 47 središnjih monoma te središnja i relativna sonda za oba radijalna momenta $p=4,3$.

Uz $F=(\|u\|_4^4-\|a\|_4^4)/4+(1519/150)\nu^2 X$ definiramo stupce $S_i=\sqrt{F/\nu}\,A_i$, $B=-\sqrt{\nu/F}\,b$, $g=S^*S$, $j=S^*B$. Na $F=0$ svi doprinosi su nula. Projektor $P$ je na cijeli raspon $S$. Za $\alpha=(g+\varepsilon I)^{-1}j$ pratimo

* vektorsku pogrešku potpisanih radova $r_\varepsilon=j-g\alpha$,
* gubitak $D_\varepsilon=I_{\rm loc}-\int j^\top\alpha\,dt$,
* samu projiciranu akciju $I_{\rm loc}=\int\|PB\|_2^2\,dt$.

U svakoj lijevoj singularnoj komponenti s $\sigma>0$ prva veličina ima množitelj $\varepsilon\sigma/(\sigma^2+\varepsilon)$ na amplitudu, druga $\varepsilon/(\sigma^2+\varepsilon)$ na kvadrat amplitude, treća 1 na kvadrat. Treća može biti velika i kad je prva mala. Jedan tlak znači jedan zajednički kvadrat.

## 2. Kontrola prije mogućeg sloma

Ponovni račun s Fourierovom težinom $|k|^2(\mu^2+|k|^2)$ daje recipročni integral s faktorom $(2\pi)^{-3}$ jednak $1/(4\pi\mu)$. Optimum je $C_A\sqrt{XY}$ za $\|u\|_\infty^2$, $C_A=1/(2\pi)$. Maksimiziranje $2\sqrt{C_A}(XY)^{3/4}-\nu Y$ po $Y$ daje $27C_A^2X^3/(16\nu^3)$. Za $w=a_0+X$, $a_0>0$, kinetička energija i derivacija $-1/w$ daju

\[
 \int X<\infty,\quad \int Y/w^2<\infty,\quad
 \int \|B\|_2^2/w\le C_B
\]

s istom integrabilnom majorantom za sve terminale. Na $T\le H<\infty$ dobivamo $\int |r_\varepsilon|=O_H(\sqrt\varepsilon)$. Na $X\le a_0$ vrijedi $\|S\|\lesssim X^{5/4}+X^3Y$, pa $w\|S\|^{4/5}$ ima integrabilnu majorantu ondje. Na $X>a_0$ integrabilan je $w$. Time za sve $T<T_*$ vrijedi $\int |r_\varepsilon|=O(\varepsilon^{3/10})$ u fiksnim jedinicama. Slaba greška trzaja traži zadržavanje rubnih članova i skokova testne težine. Samostalna ograda ukupne varijacije iz toga ne slijedi.

Izbor $\varepsilon(t)=\theta\min\{\lambda_+(g),X\}/w$ daje $D_{\varepsilon(\cdot)}\le\theta C_B$. Na nultom rangu koeficijente definiramo nulom. To traži poznavanje pozitivnog spektra i ne daje regularnost izvoda koeficijenata. Ovaj rezultat se ne smije zamijeniti fiksnim skalarnim parametrom.

## 3. Granica projektora i test na cijelom prostoru

Uz jaku konvergenciju stupaca i $B_n$ gotovo svuda te zajedničku integrabilnu majorantu za $\|B_n\|^2$, $P_nP_*B_*\to P_*B_*$ jer se svaki fiksni prikaz $S_*\alpha$ aproksimira sa $S_n\alpha$. Zato je točno

\[
 \lim_{\varepsilon\downarrow0}\limsup_n D_\varepsilon(T_n)
 =\limsup_n\int\|P_n(I-P_*)B_*\|_2^2\,d\mu .
\]

Na mogućem konačnom slomu jaka granica $K$ i $K^*$ za fiksni raniji $t$ postoji po kratkoj Duhamelovoj ocjeni iz energetskog $L^2$ i pasivnog $L^\infty$. Ovdje je bez daljnjih pretpostavki osigurana mjera $dt/w$. Za zaključak u $dt$ treba dodatno zatvoriti kasni rep.

Za jednu već globalnu putanju uz $\int(1+|x|)|u_0|<\infty$ i netrivijalan beztražni dio $M_t$ matrice $\int_0^t\int u\otimes u$ dobivamo za svih 51 stupaca $D_{\varepsilon_n}(T_n)\to0$ za bilo koje $T_n\to\infty$, $\varepsilon_n\downarrow0$. Dovoljan početni test je $\int u_0\otimes u_0\notin\mathbb RI$. To obuhvaća izdužene Gaussove vrtloge iz prethodnog audita. Nema uvjeta uniformne malenosti po početnim poljima. Provjera ključnih koraka slijedi.

1. Energija i globalnost osiguravaju ulaz u mali $H^1$ režim po malom $X$ uz fiksni $L^2$. Slijedi $\int (X+Y)<\infty$ i dominacija za $dt$. Pozitivna vremenska analitičnost $u$ povlači $M_t\ne0$ gotovo svuda.
2. U pasivnom Duhamelovu računu na str. 8 prvi dio koristi $\|\nabla e^{s\nu\Delta}\|_{1\to2}\lesssim s^{-5/4}$, drugi $\|\nabla e^{s\nu\Delta}\|_{2\to2}\lesssim s^{-1/2}$ i Nashovu kontrakciju. Za skalirani supremum $G_s$ drugi dio daje faktor $O(s^{-1/4})G_s$. To zatvara integrabilni pad i opravdava matricu $N_t$ iz izvoda. Za $R=\sqrt{\nu(T-t)}$ skalirani adjungirani drift ima normu $O(R^{-1/2})$ u $L^\infty_tL^2_x$.
3. Daleki dio profila dolazi iz $\Pi_\xi\mathcal E_t\xi$. Izraz $H=\nabla(M:\nabla^2)|x|^{-1}$ sadrži nesferni dio. Za kontekst o energijskoj matrici vidi [Brandolese i Vigneron](https://arxiv.org/abs/0706.1489). Ovdje je potreban i zasebno izvedeni pasivni profil. U notaciji str. 9 izravna kontrakcija daje $h^\top Dh=1080z^3s^2+1620z(x^\top M^2x)s^3+216(x^\top M^3x)s^4$. U Hessianu za $P=|w|^{2k}F_d$ koeficijenti tri člana su $7/15,24/15,32/15$ uz faktore $d(d-1),kd,k(k-1)$. Pozitivnost za $2k+d\ge3$ i ireducibilnost $s$ daju injektivnost. Za radijalni $p=3$ dovoljna je neka otvorena skupina smjerova s $h^\top Dh\ne0$. Izbjegava se dijeljenje na nulama. Različiti stupnjevi razdvajaju se po potencijama udaljenosti.
4. Normirane dilatacije središnjih stupaca slabo teže nuli. Njihov međusobni Gram ima pozitivno definitnu granicu nakon pojedinačnog skaliranja, pa i nakon uklanjanja izravnog raspona. Ovo skaliranje služi samo provjeri raspona. Sama se regularizacija računa u izvornoj bazi. Dodatak (15) o vremenskim ćelijama koristi prethodnu uniformnu ogradu $g',j'$ za te fiksne sonde, s $\varepsilon=\sqrt h$.

## 4. Predznak pri spajanju sondi

Neka je $C_\Psi=\int\Psi(a)$, $J_\Psi=-\langle b,A_d\rangle$. Iz $\mathscr L=\partial_t+u\cdot\nabla-\nu\Delta$ dobivamo $a'=-Kb$, $a''=-K\mathscr Lb$. Dakle $C_\Psi'=-\langle b,A_c\rangle$ i $C_\Psi''=\int D^2\Psi(a)[Kb,Kb]-\langle q(a),K\mathscr Lb\rangle$. Za $p=3$ ostaje $J_3=C_3'+(J_3-C_3')$ kroz sve povratke.

Na glatkom kraju $T$ vrijedi $(A_c-A_d)'(T^-)=-W_q$ za $W_q=\nu Q[\Delta q(u)+Dq(u)\Delta u]_{t=T}$. Tlak i advekcija ponište se po jednadžbi prije projekcije. Time je predznak u $C_\Psi''(T^-)-J_\Psi'(T)=+\langle b(T),W_q\rangle$ pozitivan ispred skalarnog produkta. Taj produkt može imati oba predznaka. Za $D=A_d(T)\ne0$ dobivamo $\lambda_-/(T-t)^2\to F(T)\|W_\perp\|^2/(2\nu)$ u bazi izravne i središnje sonde. Faktor 2 dolazi od veće svojstvene vrijednosti. Lokalni red $O_T(\sqrt\varepsilon)$ za gubitak svih 51 sondi na kratkom lijevom prozoru traži pun rang 49 krajnjih sondi i dva neovisna razmaka modulo njihov raspon.

## 5. Kontrola na periodičkom rješenju

Za $u=A_0e^{-\nu t}(\sin y,\sin x,0)$ u punoj 3DNS izravni rad za $p_3$ je nula po translaciji, dok središnji stupac nakon izdvajanja $\exp(-3\nu(T-t))$ ima komponentu u tlačnom smjeru. Na prostoru bez srednjaka prva korekcija za $W=\lim e^{\nu(T-t)}K$ iznosi $-\delta P_1L(-\Delta)^{-1}$ jer je integral $\int_0^\infty e^{-s}e^{s(1+\Delta)}ds=(-\Delta)^{-1}$. Adjungiranje i $-\Delta c=2c$ daju faktor $+\delta d_0/2$. Analitički je zaključak za dovoljno mali omjer $A_0/\nu$. Broj $0,3$ je zaseban numerički test. Na fiksnom ranom prozoru granica omjera gubitka ovisi o $\varepsilon e^{6\nu T}$. Ovo nije primjer sloma.

Ponovno su pokrenute sve skripte iz arhive. Svih 13 kontrolnih zbrojeva ostalo je isto i nakon izračuna. Tri egzaktne determinante imaju 113, 337 i 674 decimalne znamenke. Ponovljeno je 12 terminalnih i 12 rubnih slučajeva. Dodatno je provedena druga implementacija za $K=6$, 16 čvorova i sva četiri terminala. Ona koristi punu Fourierovu rešetku, kolokaciju advekcije, RK45, izravni SVD, QR i diferenciranje rubnih momenata u pet točaka. Razlike prema izvornom računu su ispod $1,6\cdot10^{-16}$ za lokalnu akciju, $6,1\cdot10^{-12}$ za odabrane udjele gubitka i $7,3\cdot10^{-15}$ za integrirani skalirani drugi izvod. Provjere uspoređuju diskretizacije i ne zamjenjuju analitički argument.

U mapi s [uputama](gram_growing_terminals/README.md) nakon izvornih testova pokrenuti i **python independent.py**. Izvorni ZIP ostaje identičan pregledanom privitku. Druga implementacija i njezini rezultati spremljeni su uz njega.

**Otvoreno.** Za proizvoljnu putanju do mogućeg konačnog sloma ovo još ne ograničava ukupnu kvadratnu akciju i ne uklanja spektar iz procjene izvornog gubitka.
