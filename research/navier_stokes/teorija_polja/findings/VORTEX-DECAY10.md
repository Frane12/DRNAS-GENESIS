# VORTEX-DECAY10 · Koliko energije mora proći kroz tlak da bi ostala u jednoj točki?

14. prosinca 2026. · [Prethodni rezultat](VORTEX-DECAY09.md) · [Periodički pokusi i provjere](VORTEX-DECAY10-CHECKS.md) · [Kod i podaci](../evidence/VORTEX-DECAY10/)

**Rezultat za stručnu provjeru.** Pretpostavimo da u trenutku $T$ u jednoj točki ostaje količina kinetičke energije $m>0$. Iz punih jednadžbi slijede tri nužna uvjeta.

1. U svakoj dovoljno maloj završnoj vremenskoj dionici duljine $\tau$ viskoznost mora odnijeti barem $c\nu m^{3/5}\tau^{1/5}$ energije u okolini te točke.
2. U prikladno odabranu sve manju kuglu mora najprije ući neto energija $m+o(1)$. Na početku posljednje kratke dionice gotovo sva ta energija još je ispod praga brzine $U$.
3. Potom rad tlaka pri prijelazu između brzina $U$ i $2U$ mora iznositi $m+o(1)$ za svaki dovoljno velik prag. Mogu se ukloniti i vrlo niski i vrlo visoki tlakovi uz pogrešku koja teži nuli.

Time dobivamo uvjete pod kojima je takva koncentracija isključena. Nije dokazano da ih svako rješenje ispunjava. Izraz o ulasku energije uključuje tlak na rubu. Tvrdnje o redoslijedu odnose se na integrale, bez praćenja pojedinih čestica.

## 1. Postav i završna energija

Na $\mathbb R^3$ promatramo glatko rješenje za $0\le t<T<\infty$ s glatkim kompaktno podržanim bezdivergentnim početnim podacima, bez vanjske sile, uz gustoću jedan i $\nu>0$,

$$
\partial_t u+(u\cdot\nabla)u=-\nabla p+\nu\Delta u,\qquad
\nabla\cdot u=0,\qquad -\Delta p=\partial_i\partial_j(u_i u_j).
$$

Tlak biramo kanonski, $p=\sum_{i,j}R_i R_j(u_i u_j)$ s Rieszovim transformacijama. To je bitno za rezove po apsolutnoj vrijednosti tlaka. Stavimo $v=|u|$, $e=v^2/2$, $E=\int e$, $Y=\int|\nabla u|^2=\int|\nabla\times u|^2$. Globalna i lokalna bilanca glase

$$
E'=-\nu Y,\qquad \partial_t e+\nabla\cdot((e+p)u)=\nu\Delta e-\nu|\nabla u|^2 .
\tag{1}
$$

Energija i Soboljevljeva nejednakost daju $u\in L^\infty_t L^2_x\cap L^2_tL^6_x$, odakle $u\in L^{10/3}_{t,x}\cap L^3_{t,x}$. Po omeđenosti Rieszovih transformacija vrijedi $p\in L^{5/3}_{t,x}\cap L^{3/2}_{t,x}$. Deriviranjem produkta i Hölderovom nejednakošću dobivamo $\nabla p\in L^{5/4}_{t,x}$ jer $1/(10/3)+1/2=4/5$.

Za svaki glatki kompaktni prostorni test svi članovi s desne strane testirane bilance (1) integrabilni su do $T$. Pozitivnost i konačna energija daju završnu Radonovu mjeru $\mu_T=\lim_{t\uparrow T}e(t)\,dx$ na kompaktnim testovima. Koristimo polovinu normalizacije iz odjeljka 5 u DECAY09. Za $x_0\in\mathbb R^3$ pišemo $m=\mu_T(\{x_0\})$. Naziv *atom* znači $m>0$. Fiksiramo glatku funkciju $0\le\phi\le1$ koja je jedan na jediničnoj kugli i nula izvan dvostruke. Za $\phi_r(x)=\phi((x-x_0)/r)$ tada $\mu_T(\phi_r)\to m$ kada $r\downarrow0$.

## 2. Donja ograda gubitka u fizičkom vremenu

**Lema o disipaciji.** Za svaki atom mase $m$ i svaki fiksni $R>0$ vrijedi s univerzalnim $c>0$

$$
\liminf_{\tau\downarrow0}
\tau^{-1/5}\int_{T-\tau}^T\!\int_{B_R(x_0)}|\nabla u|^2\,dx\,dt
\ \ge c\,m^{3/5}.
\tag{2}
$$

Posljedično, za sve atome $m_i$ zajedno,

$$
\boxed{\displaystyle
\liminf_{\tau\downarrow0}
\frac{E(T-\tau)-E(T^-)}{\nu\tau^{1/5}}
\ \ge c\sum_i m_i^{3/5}.}
\tag{3}
$$

**Dokaz.** Smanjimo po potrebi $R$ tako da za sva dovoljno kasna vremena $\int_{B_R}|u|^2\le C m$. To slijedi testiranjem funkcijom jednakom jedan na $B_R$ i nulom izvan $B_{2R}$, jer $\mu_T(B_{2R})\to m$. Na $I=(T-\tau,T)$ stavimo

$$
G(t)=\int_{B_R}|\nabla u|^2+C m/R^2,\qquad J=\int_I G(t)\,dt .
$$

Glatki prostorni rez u $B_R$ i Soboljevljeva nejednakost daju $\|u\|_{L^6(B_{R/2})}^2\le CG(t)$. Za $2r<R/4$ time $\int_{B_{2r}} e\le Cr^2G(t)$. Izaberimo $a\in I$ s $\int\phi_r e(a)\le C r^2 J/\tau$.

U izvoru tlaka odvojimo $u_i u_j$ na $B_{R/2}$ od ostatka. Za bliski dio $\|p_{\rm bl}\|_{3/2}\le C\|u\|_{L^3(B_{R/2})}^2$. Za udaljeni dio jezgra dvostruke Rieszove transformacije daje $\|p_{\rm dal}\|_{L^\infty(B_{2r})}\le C E(0)R^{-3}$. Zato

$$
\begin{aligned}
\int_{B_{2r}} (e+|p_{\rm bl}|)v
&\le C \|u\|_{L^3(B_{R/2})}^3
 \le C m^{3/4} G(t)^{3/4},\\
\int_{B_{2r}}|p_{\rm dal}|v
&\le C E(0)R^{-3} r^{3/2} m^{1/2}.
\end{aligned}
$$

U (1) od $a$ do $T$ odbacimo negativnu disipaciju, procijenimo difuziju pomoću $|\Delta\phi_r|\le C/r^2$ i integrirajmo gornje ograde u vremenu. Dobivamo

$$
m\le\mu_T(\phi_r)\le C\left(
\frac{r^2 J}{\tau}+\frac{m^{3/4}\tau^{1/4}J^{3/4}}{r}
+\nu J+E(0)R^{-3}m^{1/2}\tau r^{1/2}\right).
$$

Uzmimo $r=m^{1/5}\tau^{2/5}$ i $b=J/(m^{3/5}\tau^{1/5})$. Dijeljenje s $m$ daje $1\le C(b+b^{3/4})+o(1)$ jer je $J=o(1)$ pri fiksnim $m,R,\nu$. Stoga je $\liminf b\ge c>0$. Dodatak $Cm\tau/R^2$ u $J$ nakon normalizacije iščezava. Dokaz vrijedi i za svaku veću kuglu. Za proizvoljan konačni skup različitih atoma odaberemo disjunktne kugle, zbrojimo (2) i primijenimo (1). Supremum po konačnim podskupovima daje (3).

**Primjena.** Ako je na nekom nizu $\tau\downarrow0$ gubitak $o(\tau^{1/5})$, atoma nema. Sama konačnost gubitka dopušta gubitak reda $\tau^{1/5}$. Primjer funkcije $Y(t)\sim (T-t)^{-4/5}$ pokazuje granicu tog argumenta bez tvrdnje da postoji takvo rješenje.

## 3. Kako odvojiti ulazak energije od ubrzanja

Uvijek je moguće uzeti fiksne referentne veličine $r_0,t_0,U_0>0$. Za bezdimenzijski $h\to\infty$ postavimo

$$
r=r_0 h^{-1/3},\quad U=U_0h,\quad A=U_0 h^{1/3},\quad
\delta_s=t_0 h^{-2/3},\quad \delta_f=t_0 h^{-4/3}.
$$

Ovaj odabir služi procjeni i ne propisuje fizikalni zakon rasta. Pišimo $I_s=(T-\delta_s,T)$ i $I_f=(T-\delta_f,T)$. Odaberemo dva vremena

$$
a_h\in(T-\delta_s,T-\delta_s/2),\qquad
b_h\in(T-\delta_f,T-\delta_f/2)
$$

tako da $r^2Y(a_h)=o(1)$ i $\int_{\{v(b_h)>U\}}e(b_h)=o(1)$. Prvo slijedi uzimanjem prosjeka i $r^2/\delta_s=O(1)$. Drugo slijedi iz

$$
\frac1{\delta_f}\int_{I_f}\!\int_{\{v>U\}}v^2
\le \frac{U^{-4/3}}{\delta_f}
\int_{\{v>U\}}v^{10/3}=o(1).
$$

Kad u dvostrukom integralu nije označen interval, uzima se cijelo vrijeme $(0,T)$. Vremena se mogu odabrati neovisno o središtu kugle.

**Tri procjene toka kroz rub.** Sve vrijede za apsolutne vrijednosti.

- Na $\{v>U\}$, čak na cijelom vremenskom intervalu, vrijedi

$$
\frac1r\int_{\{v>U\}}(e+|p|)v
\le \frac C r\left[U^{-1/3}\int_{\{v>U\}}v^{10/3}
+\|p\|_{5/3}\left(U^{-5/6}\int_{\{v>U\}}v^{10/3}\right)^{2/5}\right]=o(1).
$$

- Na $I_f$ i $\{v\le U\}$ vrijedi

$$
\frac1r\int_{I_f}\!\int_{\{v\le U\}}(e+|p|)v
\le\frac C r\,\|e+|p|\|_{L^{5/3}(I_f\times\mathbb R^3)}
\big(U^{1/2}\delta_f E(0)\big)^{2/5}=o(1).
$$

Ovdje je $r^{-1}U^{1/5}\delta_f^{2/5}$ konstantan, a norma na sve kraćem intervalu teži nuli.

- Na $I_s$ i $\{v\le A\}$ po prostoru koristimo $\|e+|p|\|_{3/2}\le C\|u\|_3^2\le C\sqrt{E(0)Y(t)}$. Slijedi

$$
\frac1r\int_{I_s}\!\int_{B_{2r}\cap\{v\le A\}}(e+|p|)v
\le C A\sqrt{E(0)\delta_s}\left(\int_{I_s}Y\right)^{1/2}=o(1).
$$

Faktor $r$ iz volumena kugle pokratio je $1/r$. Na cijelom $I_s$ i difuzija i disipacija u lokalnoj bilanci omeđene su s $C\nu\int_{I_s}Y=o(1)$ jer $\int_{B_{2r}}e\le Cr^2Y$. Primjenom (1) od $b_h$ do $T$ dobivamo $\int\phi_r e(b_h)\to m$. U $a_h$ taj je integral $o(1)$. Primjenom (1) između njih dobivamo

$$
\boxed{\displaystyle
\lim_{h\to\infty}\int_{a_h}^{b_h}\!\int_{\{A<v\le U\}}
(e+p)u\cdot\nabla\phi_r=m,\qquad
\lim_{h\to\infty}\int_{\{v(b_h)\le U\}}\phi_r e(b_h)=m .}
\tag{4}
$$

Za radijalni test koji opada prema van pozitivan predznak u prvoj formuli označuje neto unos energije. U posljednjem intervalu $[b_h,T)$ čak i apsolutni rubni tok teži nuli. Time je određen trenutak od kojeg lokalni rast iznad visokog praga mora imati drugi izvor.

## 4. Točan rad tlaka pri prijelazu između brzina

Za glatku neopadajuću funkciju $\chi$ koja ima vrijednost nula do $1$ i jedan od $2$ nadalje (dovoljna je $C^2$) definiramo

$$
\Psi_U(v)=\int_0^v s\chi(s/U)\,ds,\quad w(z)=z\chi'(z),\quad
g=\xi^\top S\xi,\quad \xi=u/v,\quad S=(\nabla u+\nabla u^\top)/2 .
$$

Za $v=0$ stavimo $\xi=g=0$. Tada $g=(u\cdot\nabla v)/v$ na $v>0$ i $|g|\le|\nabla u|$. Množenje jednadžbe s $\chi(v/U)u$ daje, uz prešućeni argument $v/U$,

$$
\partial_t\Psi_U+\nabla\cdot[(\Psi_U+p\chi)u]
=\nu\Delta\Psi_U-\nu\left(\chi|\nabla u|^2+w|\nabla v|^2\right)+p w g .
\tag{5}
$$

Za znak je bitno da $-\chi u\cdot\nabla p=-\nabla\cdot(p\chi u)+p\,u\cdot\nabla\chi$ te $u\cdot\nabla\chi=w g$. Viskozni član slijedi iz $\nabla\Psi_U=\chi v\nabla v$. Smjer $\xi$ je smjer **brzine**, dok je pri rastezanju vrtložnosti ulogu smjera imao $\omega/|\omega|$. Energija $\Psi_U$ glatko izdvaja visoke brzine. Ne daje oštru sumu energije svih točaka iznad praga.

Za velik $h$ stavimo

$$
L=U_0^2h^{5/3},\quad H=U_0^2h^3,\quad
p_l=\max(-L,\min(p,L)),\quad
p_H=(p-p_l)\min(1,(|p|/H-1)_+),\quad p_m=p-p_l-p_H .
$$

Srednji dio $p_m$ ima predznak tlaka kada je različit od nule, $|p_m|\le|p|$ i nestaje izvan $L<|p|<2H$. Nije oštar rez. Za ista $b_h$ kao u (4) vrijedi

$$
\boxed{\displaystyle
m=\lim_{h\to\infty}
\int_{b_h}^{T}\!\int \phi_r\, w(v/U)\,p_m\,g\,dx\,dt .}
\tag{6}
$$

**Dokaz.** Testirajmo (5) funkcijom $\phi_r$ od $b_h$ do $s<T$. Početni član je $o(1)$ jer je $0\le\Psi_U\le e\,\mathbf1_{\{v>U\}}$. Svi rubni i viskozni članovi su $o(1)$ uniformno po $s$ po odjeljku 3 i zbog $|\nabla v|\le|\nabla u|$. Ostaje opravdati uklanjanje dijelova tlaka. Sve sljedeće mjere skupova odnose se na prostor i vrijeme zajedno.

Za niski dio procjena izravno slijedi iz Cauchy–Schwarzove nejednakosti,

$$
\int |\phi_r w p_l g|
\le C L\,|\{v>U\}|^{1/2}\|\nabla u\|_2=o(1).
$$

Doista, $|\{v>U\}|\le U^{-10/3}\int_{\{v>U\}}v^{10/3}=o(U^{-10/3})$. Za visoki dio ključna je nestlačivost. Na svakom glatkom presjeku integracijom po dijelovima vrijedi

$$
\int\phi_r p_H w g=\int (1-\chi)u\cdot\nabla(\phi_r p_H).
$$

Pritom $|(1-\chi)u|\le2U$, a $|\nabla p_H|\le3|\nabla p|\mathbf1_{\{|p|>H\}}$ gotovo svuda. Nakon integriranja u vremenu apsolutna vrijednost **potpisanog** doprinosa stoga je najviše

$$
C U\|\nabla p\|_{5/4}|\{|p|>H\}|^{1/5}
+\frac{C U}{r}\int_{\{|p|>H\}}|p|=o(1).
$$

Prvi član koristi $|\{|p|>H\}|=o(H^{-5/3})$ i $U H^{-1/3}=O(1)$. Drugi koristi $\int_{\{|p|>H\}}|p|\le H^{-2/3}\int|p|^{5/3}$ i $U r^{-1}H^{-2/3}=O(h^{-2/3})$. To opravdava limes $s\uparrow T$ i za visoki dio nakon prostorne integracije po dijelovima. Za fiksni $h$ srednji je dio omeđen, pa njegov integral apsolutno konvergira na lokalnom cilindru. Ne pretpostavljamo da je $p g$ apsolutno integrabilan.

Preostaje završni član. Za fiksni $h$ postoji njegov limes po dokazanoj bilanci. Budući da $0\le e-\Psi_U\le 2U^2$, na svakoj mnogo manjoj kugli s $2\epsilon<r$ imamo

$$
\int\phi_\epsilon e(s)-C U^2\epsilon^3\le\int\phi_r\Psi_U(v(s))\le\int\phi_r e(s).
$$

Prvo pustimo $s\uparrow T$, zatim $\epsilon\downarrow0$ pri fiksnom $h$. Završni član leži između $m$ i $\mu_T(\phi_r)$. Tek sada pustimo $h\to\infty$. Obje granice teže $m$, čime je dokazano (6).

**Fizički smisao.** U (4) mjeri se prolazak energije kroz prostorni rub. U (6) mjeri se rad tlaka pri prelasku praga brzine unutar područja. Isti se iznos pojavljuje uzastopno u dva različita računa. Ne treba ih zbrojiti. Tlak pritom ne stvara ukupnu energiju. Nijedna od formula ne određuje smjer prijenosa među Fourierovim valnim brojevima.

## 5. Što bi ugasilo napajanje?

Uzmimo $h_j=2^j$ i odgovarajuće $r_j,U_j,L_j,H_j,\delta_{f,j}$. Za zadani $x_0$ koristimo samo

$$
D_j=\left(B_{2r_j}(x_0)\times(T-\delta_{f,j},T)\right)
\cap\{U_j<v<2U_j,\ L_j<|p|<2H_j\}.
$$

Zbog brzina su skupovi $D_j$ međusobno disjunktni. Ako je $m>0$, onda za svaki dovoljno veliki $j$ iz (6) slijedi

$$
\frac{m}{2\|w\|_\infty}
\le\int_{D_j}(p g)_+
\le \left(\int_{D_j}p^2\right)^{1/2}
     \left(\int_{D_j}|\nabla u|^2\right)^{1/2}.
\tag{7}
$$

Neka je $P_j=\int_{D_j}p^2$. Svaki je $P_j$ konačan zbog gornjeg reza. Tada svaki atom zahtijeva

$$
\sum_{j\ge j_0}\frac1{P_j}<\infty
$$

jer je zbroj integrala od $|\nabla u|^2$ konačan. Ako $P_j=0$ za proizvoljno velike $j$, već (7) isključuje atom. Dovoljan uvjet za odsutnost atoma u $x_0$ jest, primjerice, $P_j\le Cj\log j$ za sve dovoljno velike $j$.

Još dva dostatna uvjeta, svaki za sebe, jesu

$$
\int_{\cup D_j}\frac{(p g)_+}{\log(2+v/U_0)}\,dx\,dt<\infty
\quad\text{ili}\quad
\int_{\cup D_j}\frac{p^2}{[\log(2+|p|/U_0^2)]^2}\,dx\,dt<\infty .
\tag{8}
$$

Prvi bi uvjet uz atom zahtijevao konačnost harmonijskog reda po (7). Drugi daje prvi Cauchy–Schwarzovom nejednakošću, jer su na $D_j$ za velike $j$ oba logaritma usporediva s $j$, a $g\in L^2_{t,x}$.

## 6. Veza s mogućim prvim slomom

Neka je $X=\int|\nabla\omega|^2$, $\omega=\nabla\times u$. Prema [DECAY09, odjeljak 5](VORTEX-DECAY09.md), ako je $E(T^-)>0$ i postoji niz $s_k\uparrow T$ s omeđenim

$$
\Phi_0(s_k)=\left(\frac{X(s_k)}{Y(s_k)^2}\right)^{3/5}
\int |\omega(s_k)|^{6/5},
$$

prvi slom u $T$ zahtijevao bi barem jedan atom. U toj klasi svaki od sljedećih uvjeta isključuje prvi slom u $T$.

- Postoji niz $\tau_k\downarrow0$ na kojem je $E(T-\tau_k)-E(T^-)=o(\tau_k^{1/5})$.
- U svakoj točki postoji barem jedan razlog za isključenje atoma iz odjeljka 5. Dovoljno je i da rad u (6) ima nepozitivnu gornju granicu na nekom nizu pragova za svaku točku.

**Otvoreno.** Iz $p\in L^{5/3}$ dobiva se tek $P_j\le(2H_j)^{1/3}\int_{D_j}|p|^{5/3}$. Faktor $(2H_j)^{1/3}$ raste kao $2^j$. Sumabilnost preostalih integrala ne daje traženu divergenciju recipročnih vrijednosti. Nije dokazana ni potrebna brzina gašenja gubitka energije ni opća kontrola $\Phi_0$. To su stvarne prepreke bezuvjetnoj regularnosti.

**Literatura i doseg.** T. M. Leslie i R. Shvydkoy, [The Energy Measure for the Euler and Navier-Stokes Equations](https://arxiv.org/abs/1705.04420), za završnu mjeru energije i poznate uvjetne rezultate o koncentraciji. Izvodi (2)–(8) dani su za provjeru bez tvrdnje o prvenstvu. [Računske provjere](VORTEX-DECAY10-CHECKS.md) odnose se na konačne pragove u periodičkom toku.
