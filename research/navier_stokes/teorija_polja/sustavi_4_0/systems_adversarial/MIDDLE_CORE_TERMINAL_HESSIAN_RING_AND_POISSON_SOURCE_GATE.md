# DRNAS — završni Hessianov prsten: CORE i stvarni Poissonov/geom. napad

**GLOBAL REGULARITY — OPEN; ¾D₃ netaknuto.** Neovisna provjera korisničkog [prijedloga](DRNAS_Hessian_zavrsni_rekordi_i_pojas.md) (A)–(L), polazište [fe488d25](MIDDLE_CORE_LOCAL_SQUARE_AND_COMMON_HESSIAN_DUAL.md). Cilj je napasti baš posljednjih fiksno mnogo rekorda A, ne preimenovati cijeli globalni problem. Grana B ostaje zasebno otvorena.

## 1. CORE audit svih 338 redaka (A)–(L): PASS

Radimo na glatkim prefiksima istog stvarnog neforsiranog R³ rješenja. Kao u prijedlogu normaliziramo $\nu=1$ do povratka fizikalnih jedinica. Za $R=R_n$, $n=2J$, $t_k=t_{n-L}$ neka je
$$
W_J=\mathscr P_H(\mathcal T_R+\mathcal T_D),\qquad \mathcal M=\nabla^2\Delta^{-2}\operatorname{div}.
$$
Svi vremenski i prostorni rubovi u (68) ostaju. **Uvjet:** analiza nemaskirane prostorne varijante, s već plaćenim starim izvorom/vratljivim slabim tlačnim dijelom. Ne tvrdimo isto za deriviranje grubih prostornih maski.

- **(C)–(D), DOKAZANO.** Obnova: divergencija po indeksu derivacije daje $-\int\mathscr T(s):\nabla U(s,r)h\,ds=\sum_j\int\langle F_j(s),U(s,r)h\rangle ds$ po (67), $F_j=-(\nabla B)^T\Psi_j$. Direktna div po drugom indeksu $b\otimes u$ je $U^*b-Hb$ iz (5); po potrebi jedan tensor transponirati prije prve div. Druga div je ista. Nemaskirani solenoidalan Hb ne radi na g ni na $\mathcal M$. Zato $W_J=\mathcal M\Xi$, $\langle H_p,W_J\rangle=\langle g,\Xi\rangle$. Predznak dolazi iz $\langle p,\operatorname{div}\Xi\rangle$, a dva stvarna age-ruba su u (C). Skaliranje $\nu\mapsto1$ daje $W^{(1)}=\nu W$, $R^{(1)}=R/\nu^2$, $X$ nepromijenjen.
- **(E), DOKAZANO.** Nema prešutne buduće glatkoće. Na prethodnom prozoru reda $R_j^{-2}$ u jedinicama $R_j$ vrijedi $G_u\le4$ i integrabilno A_u iz enstrofijske bilance. Dvije derivacije pasivnog z daju komutatore $G_u^{1/2}A_z^{1/4}B_z^{3/4}$, $A_u^{1/2}A_z^{3/4}B_z^{1/4}$, $B_z=\|\nabla^3z\|_2^2$. Young: $A'_z\le C(G_u^2+A_u^{2/3})A_z$. (22) daje čvor s kontroliranim A_z u prvoj polovici prozora, a koeficijent je integrabilan. Grönwall do stvarnog završnog presjeka. Isto u za solenoidalni test. $B=u-\Pi z$ koristi samo L² projiciranje. $G_u+G_B\lesssim R_j$, $A_u+A_B\lesssim R_j^3$, $\|u\|_\infty\lesssim R_j$.
- **(F)–(G), DOKAZANO.** $\|\Psi_j\|_2\lesssim R_j^{-1}G_B^{3/4}A_B^{1/4}$, $\|F_j\|_1\lesssim R_j$, $\|F_j\|_{3/2}\lesssim R_j^2$, jednako za direktni $f_j b_t$. Geometrijski zbroj po j. L¹ kontrakcija U*, Nash L¹→L∞ s $(s-r)^{-3/2}$; lokalna masa $\int_{B(x,\rho)}|\Xi(r)|\lesssim R\rho^2$. Jezgra $\mathcal M=O(|x|^{-2})$, derivacija $O(|x|^{-3})$. Dvostruka kugla daje BMO prosjek O(R), daleke ljuske nakon oduzimanja središnje vrijednosti daju $CR2^{-m}$. Bez logaritma i bez kontrakcije matričnog propagatora.
- **(H), DOKAZANO, najvažniji prijelaz.** Ponovno računamo upravo restrikciju izvornog duala na $r\ge t_k$, j<k odsutni zbog smjera vremena. Za odsječen direktni interval $[r_1,r_2]\subset[a,t_k]$ stvarni integral g daje $U(t,r_2)u(r_2)-U(t,r_1)u(r_1)$, ne pretpostavljeni predznak; košta $CR_k\sum\sqrt{m_j/R_j}\le C\sqrt{\beta_{k,n}}$. Obnova ima stvarni početni kubni član $P(H_{t-t_k}B(t_k))$, košta $\lesssim R_k^3\sum m_j/R_j^2\lesssim\beta_{k,n}$. Stari advektor $U(s,t_k)w(t_k)$ košta po (32) $\sum_{i,j}2^{i-j}\sqrt{p_i H_i^{aux}}\lesssim R_k\sum m_i=\beta_{k,n}$, jer $p_i^{old}\le C R_k^2m_i$, $H_i^{aux}\le Cm_i$. Plaćeni e i (25) nemaju neidentificiran lokalni o(J); apsolutni rep $o_k(1)$ uniforman po n i D. Dakle
$$
\int_{t_k}^{t_n}\langle H_p,W_J\rangle dr\ge n-k+V_{k,n}-C(\beta_{k,n}+\sqrt{\beta_{k,n}})-o_k(1).
$$
- **(I)–(L), DOKAZANO u A.** $\beta=\sum2^{k-i}X_i\le2M$. Fiksiramo L dovoljno velik, zatim malu $\epsilon$ i veliki N. Stvarno trajanje završnog prozora $\le C_{M,L}R^{-2}$, $\|H_p\|_{L^1_t\mathcal H^1_x}\lesssim 1/R$, pa zajednički BMO dual ima točno red R (gornja ocjena vrijedi i bez A). $\|\Xi\|_1\le C/R$, $\|\Xi\|_6\le CR^{3/2}$ na cijelom završnom prozoru. Na prstenu K, jezgra $\mathcal M$ ima L∞,L6/5,L1 norme $CK^2,CK^{-1/2},CK^{-1}$. Niski i visoki tail rada koštaju $C(\epsilon^2+N^{-1/2})$, zatim stvarni pozitivni rad ostaje u jednom konačnom pojasu. Iz (L) se izdvaja pozitivni prostorni preklop na istim vremenima, bez tvrdnje da pojedina obnovna i izravna komponenta imaju isti predznak.
 
**Precizno što je dokazano:** na svakoj hipotetskoj A putanji (A),(B),(L) nužni. Niti jedna konačna simulacija ne dokazuje da (69) nije istinita za stvarna globalno glatka rješenja. U B (H) ostaje, nema opće donje ocjene ako $\beta$ prevelik.

## 2. Fiksni prsten i zajednički podniz: korisnikov zaključak je ispravan

Fiksiramo jednu dopuštenu podjelu $D_j,D_j'$ unaprijed za sve j (može i $D_j=\Theta_j$ ili $D_j=\emptyset$). Za cijeli $m$ neka
$$
\Delta_m(R)=P_{\le 2^{m+1}R}-P_{\le2^m R},\qquad
\mathcal A_{n,L,m}=\int_{t_{n-L}}^{t_n}\langle H_p,\Delta_m(R_n)W_J\rangle dr .
$$
Ovo je prostorni Fourierov prsten zajedničkog odgovora, ne $\sigma$ iz trijade. Glatki radijalni realni cutoffs i samoadjungiranost. Izbor $\epsilon,N$ potencije dvojke daje točno teleskopski konačnu sumu (B). Na svakom dovoljno kasnom bloku barem jedan m iz tog konačnog skupa ima $\mathcal A_{n,L,m}\ge c>0$ (c ovisan o broju prstenova). Na beskonačnom podnizu isti m. Zato bi **jedan zajednički podniz** na kojem za svaki m iz konačnog skupa $\big(\mathcal A_{n,L,m}\big)_+\to0$ isključio A. Nije potrebno kontrolirati sve m ako su L, niske i visoke granice već fiksirane. Dovoljan je i $\liminf$ zbroja pozitivnih radova cijelog tog konačnog skupa =0. Odvojene *liminf* za svaki prsten na nekompatibilnim subsekvencama ne daju zajednički rezultat.

### 2.1. Egzaktni rub promjene skale, bez ponovnog izbora podjele

Za jednom zauvijek odabrane D, neka $\Xi_j$ bude član (C) koji ima primatelje na $I_j$; sam ne ovisi o kasnijoj terminalnoj razini, uz fiksni a i dobne granice. $W^{(n)}=\mathcal M\sum_{j<n}\Xi_j$. Na završnom prozoru j<n−L automatski odsutan. Budući da $R_{n+1}=2R_n$, $\Delta_m(R_{n+1})=\Delta_{m+1}(R_n)$. Točno:
$$
\begin{aligned}
\mathcal A_{n+1,L,m}=\mathcal A_{n,L,m+1}
 &-\int_{t_{n-L}}^{t_{n+1-L}}\langle H_p,\Delta_{m+1}(R_n)W^{(n)}\rangle dr\\
 &+\int_{t_{n+1-L}}^{t_{n+1}}\langle H_p,\Delta_{m+1}(R_n)\mathcal M\Xi_n\rangle dr.
\end{aligned}
$$
Causalnost daje W^{(n)}=0 za r>t_n. Prvi rub je stvarno izgubljeno izvorno vrijeme, drugi novi primateljski rekord, u istom apsolutnom prstenu. Iz (J),(K) oboje O(1) u A, ne nužno o(1) ili suprotnog predznaka. Ne može se samom promjenom skale dokazati slabljenje. Ako između blokova mijenjamo podjelu, moraju se dodati stvarne razlike primateljskih duala; ne smijemo koristiti ovu formulu bez njih.

## 3. Novi fizički napad: tlak ne smije biti samo veliki Hessian, nego stvarni Poissonov izvor u istom prstenu

**CORE PASS.** Stavimo $q=-\Delta p=\operatorname{tr}[(\nabla u)^2]=|S|^2-|\omega|^2/2$, $\Phi=\operatorname{tr}W_J=\Delta^{-1}\operatorname{div}\Xi$ ($S$ stvarna simetrična deformacija). Hessian-kompatibilnost daje $W_J=\nabla^2\Delta^{-1}\Phi$; po Parsevalu i realnim rezovima
$$
\boxed{\mathcal A_{n,L,m}=-\int_{t_k}^{t_n}\langle q,\Delta_m(R)\Phi\rangle dr
=\int_{t_k}^{t_n}\langle g,\Delta_m(R)\Xi\rangle dr .}\tag{M}
$$
Znak iz $\Delta p=-q$. To je identitet stanja stvarnog fluida, ne pretpostavka lokalnog predznaka tlaka. Stavimo $S_m=-\Delta_m(R)\Phi$ (skalarni odgovor, ne tensor deformacije). Za glatki prsten $\widetilde\Delta_m=1$ na potpori simbola $\Delta_m$, ista signed kontrakcija je $\langle\widetilde\Delta_m q,S_m\rangle$. Iz (J) i jezgre stupnja −1:
$$
\|S_m\|_1\le C_{L,m}/R^2,\quad \|S_m\|_\infty\le C_{L,m}R,\quad \|S_m\|_2\le C_{L,m}R^{-1/2}.
$$
Stoga dobivamo dve dovoljne **pressure-only** mete, bez potrebe računati adjoint iznad već dokazanog (J):
$$
|\mathcal A_{n,L,m}|
 \le C_{L,m}R^{-2}\int_{t_k}^{t_n}\|\widetilde\Delta_m q\|_\infty dr,\qquad
|\mathcal A_{n,L,m}|
 \le C_{L,m}\left(R^{-3}\int_{t_k}^{t_n}\|\widetilde\Delta_m q\|_2^2 dr\right)^{1/2}. \tag{N}
$$
Cauchy po vremenu za drugu ogradu. U A hipotetski pozitivan prsten nužno zahtijeva $\int\|\widetilde\Delta_m q\|_2^2 dr\ge cR^3$ u $\nu=1$ jedinicama. Fizičke jedinice donje cijene $c R^3/\nu^3$. Obična gornja cijena iz H² i G daje samo O(R³) u ovim jedinicama, ne o(R³). Ovdje ne tvrdimo da je \int q² konačna bez te faze.

Jednako, za $M_R(r)=\sup_x R^{-1}\int_{B(x,1/R)}|\nabla u(r)|^2$ imamo $|q|\le|\nabla u|^2$ i Schwartzovu jezgru $\widetilde\Delta_m$. Pokrivanjem ljuski kuglama 1/R i zbrajanjem Schwartzova repa $\|\widetilde\Delta_m q\|_\infty\le C_m R^4M_R(r)$. Dakle
$$
|\mathcal A_{n,L,m}|\le C_m R^2\int_{t_k}^{t_n}M_R(r)dr . \tag{O}
$$
Iščezavajuća vremenska prosječna lokalna enstrofijska koncentracija ubila bi sve fiksne prstenove na zajedničkom podnizu. Nije potrebna pretpostavka o dualu osim (J). Ali takav gubitak koncentracije ne slijedi iz običnog energetskog repa. (N) oštrije zadržava stvarni potpis rastezanje–rotacija prije modula.

### 3.1. U istom prstenu ostaje i stvarna konačna skala dvaju ulaznih faktora brzine

Odvojeno od terminalnog prstena m, definiramo stvarni filtrirani $u_{\rm mid}=(P_{\le N_1R}-P_{\le\epsilon_1 R})u$, uz glatke rezove. **Ne evoluiramo odrezano polje kao drugi fluid.** Na završnom prozoru $\|\nabla u\|_\infty\le CR^2$ iz prethodnog lokalnog H¹ zaglađivanja (u standardnim jedinicama, viši homogeni Sobolev ili bounded-drift smoothing nakon fiksnog normaliziranog prozora; nema budućih podataka). (E) daje $\|\nabla u\|_2\le C\sqrt R$, $\|\Delta u\|_2\le CR^{3/2}$. Fourierov low-bound $\|\nabla u_{\rm low}\|_\infty\le C\epsilon_1^{3/2}R^2$; $\|\nabla u_{\rm high}\|_2\le C N_1^{-1}\sqrt R$. Iz bilinearne razlike Poissonova izvora
$$
 \|q-q_{\rm mid}\|_2\le C(\epsilon_1^{3/2}+N_1^{-1})R^{5/2},\qquad
 q_{\rm mid}=\sum_{ij}\partial_i (u_{\rm mid})_j\partial_j (u_{\rm mid})_i .
$$
Glatki rez čuva L∞ granicu gradijenta; ne koristiti neograničen oštri sferni L∞ projektor. Množenjem s $\|S_m\|_2$ i trajanjem $O(R^{-2})$:
$$
\left|\mathcal A_{n,L,m}-\int q_{\rm mid}S_m\right|
 \le C_{L,m}(\epsilon_1^{3/2}+N_1^{-1}).\tag{P}
$$
Fiksiramo ε₁,N₁ tako da na istom pozitivnom subsequencu ostane rad ≥c/2. Oba stvarna ulazna gradijentna faktora, a ne samo izlaz zajedničkog odziva, mogu se držati u konačnim **relativnim** frekvencijskim pojasevima. To ne znači da je p_mid tlak stvarnog cijelog fluida bez pogreške.

### 3.2. Istodobni lokalni potpis i nužna nekolinearnost

Na tom istom subsequencu, za $q_{\rm mid}$ i S_m imamo L¹,L²,L∞ granice: $\|q_{\rm mid}\|_1\le CR$, $\|q_{\rm mid}\|_2\le CR^{5/2}$, $\|q_{\rm mid}\|_\infty\le CR^4$. Kao u (L) iz integrala pozitivnog rada izdvojimo vremena mjere ≥cR⁻² s radom ≥cR²; zatim izbacimo $|q_{\rm mid}|<\delta R^4$, $|S_m|<\delta R$ uz najviše CδR² gubitka. Zadržimo samo **isti predznak q_mid i S_m**. Na preostalim prostorima $E_r$ je mjera reda R⁻³, iz istih L²/L¹ nejednakosti. Ovo je stvarni lokalni izvor tlaka, ne udaljeni Hessian sam po sebi. U fizičkim jedinicama $|q_{\rm mid}|\gtrsim R^4/\nu^6$, $|S_m|\gtrsim R/\nu^3$, vrijeme $\gtrsim\nu^3/R^2$, prostor $\asymp(\nu^2/R)^3$.

Za dva stvarna Fourierova vala p,k−p=q' (ovdje q' nije Poissonova funkcija), div-free daje
$$
\widehat q_{\rm mid}(p+q')\ \text{ima integrand }\
 -(2\pi)^{-3/2}(p\cdot\widehat u_{\rm mid}(q'))(q'\cdot\widehat u_{\rm mid}(p)).
$$
Pišimo $a(\xi)=|\xi||\widehat u_{\rm mid}(\xi)|$, $\theta=\angle(p,q')$. Modul je najviše $Ca(p)a(q')\sin^2\theta$, jer oba stvarna polarizacijska vektora ortogonalna vlastitom valu. Potpora integracije ima volumen ≤C(N₁)R³. Cauchy u konvoluciji pa Plancherel s izlaznim prstenom (koji sadrži punu potporu $\widetilde\Delta_m$) daje
$$
 \|\widetilde\Delta_m q_{\rm mid}\|_2^2\le C R^3G_{\rm mid}^2\mathfrak A_{n,m}(r)\le C R^5\mathfrak A_{n,m}(r),
$$
$$
 d\pi(\xi)=a(\xi)^2 d\xi/G_{\rm mid},\qquad
 \mathfrak A_{n,m}=\iint_{p+q'\in{\rm expanded\ ring}}\sin^4\angle(p,q')\,d\pi(p)d\pi(q').
$$
Definirajmo A=0 pri nultom G_mid. Iz (N),(P):
$$
\boxed{\int_{t_k}^{t_n} R^2\mathfrak A_{n,m}(r)dr\ge c>0.}\tag{Q}
$$
Fizički normalizirani sat $R^2 dr/\nu^3$, ne obična minuta. **CORE PASS.** To isključuje sliku trajnog tlačnog odgovora iz skoro jednoosnog spektra ili parova čiji zbroj nikad ne dolazi u relevantni prsten. Za potpuni kriterij treba više: stvarne faze tih parova moraju još dati signiran q_mid S_m na istom izvoru. (Q) ne garantira konstruktivni predznak. Stvarna nelinearna dinamika te kutove i faze diktira; nisu nezavisno birane.

## 4. NOVO: pozitivni lokalni prsten zahtijeva stvarni budući odziv UNUTAR konačnog paraboličkog područja

**DOKAZANO, neovisni CORE PASS.** Za fiksni r, (C) daje $\Xi(r)=\int_{r}^{t_n}U(s,r)^*F^{(r)}(s)ds$ s (F). Ovisnost F^(r) o r je stvarna dobna vrata; ostaju. Skalarni S_m ima Schwartzovu kernel $\kappa_{m,R}$ stupnja −1, s $\|\kappa_{m,R}\|_\infty\le C_m R^2$, $\kappa_{m,R}(x)=R^2\kappa_m(Rx)$ u $\nu=1$. Egzaktno slobodno dualiziranje:
$$
 S_m(r,x)=\int_{r}^{t_n}\int F^{(r)}(s,y)\cdot[U(s,r)\kappa_{m,R}(x-\cdot)](y)\,dy\,ds.\tag{R}
$$
Orijentacija i znak kernela iz M; nema pretpostavljene determinističke putanje.

Za pravi scalar adv-diff, stochastic reprezentacija unatrag iz y u s do r ima driftni pomak ≤CR(s−r) (gornja ograda brzine na prozoru) i Brownov rep $\sqrt{2(s-r)}$. Za $|y-x|>A/R$ i $s-r\le C_LR^{-2}$, A fiksan veliki, dijelimo događaj pomaka >A/(2R) i komplement. Prvi daje Gaussov rep $Ce^{-cA^2/C_L}$, drugi Schwartzovu malu jezgru $CR^2A^{-N}$. Iz F₁≤CR i trajanja ≤C_L/R², ukupni doprinos udaljenih izvora u (R) ima modul ≤$C R(A^{-N}+e^{-cA^2/C_L})$. Izvori s $0\le s-r<\eta/R^2$ koštaju ≤CηR. To nisu novi energetski računi, samo apsolutne greške iste evaluacije.

Na stvarnim lokalnim točkama §3.2 s $q_{\rm mid}S_m>0$, $|S_m|\ge\delta R$, odaberemo A dovoljno velik i η dovoljno mali da obje odbačene greške ≤δR/2. Onda dio (R) s
$$
s\ge r+\eta R^{-2},\qquad |y-x|\le A/R
$$
ima **isti predznak kao S_m** i modul ≥δR/2. Stoga
$$
\boxed{\int_{r+\eta/R^2}^{t_n}\int_{B(x,A/R)}|F^{(r)}(s,y)|\,dy\,ds\ge c/R .}\tag{S}
$$
U fizičkim jedinicama udaljenost O(ν²/R), dob ≥cν³/R². Zadržan je stvarni drift, difuzija, dva age-endpoint izvora, i puni potpis preostalog kernela. Ne zaključujemo da svaki F pojedinačno daje pozitivan znak ili da x slijedi jednu determinističku putanju. Trajna obnova u A mora, dakle, održavati stvarni lokalni Poissonov potpis i odgovor budućeg djelovanja na istom konačnom prostorno-vremenskom području, ne samo neodređeni globalni integral.

## 5. Kompaktifikacija u stvarni pressure-active Type-I profil (nužni režim, ne Liouvilleov dokaz)

Za m fiksiran na dobivenom zajedničkom subsequencu i L fiksan, odaberimo $\tau_n$ u normaliziranom završnom prozoru, udaljen od oba kraja za fiksnu pozitivnu udaljenost (skup iz §3.2 ima pozitivnu mjeru). Odaberimo $x_n$ iz stvarnog pozitivnog preklopa. U $\nu=1$ neka
$$
\tau=R_n^2(r-t_n),\quad y=R_n(x-x_n),\quad U_n=u/R_n,\quad
\Xi_n=\Xi/R_n^2,\quad S_{m,n}=S_m/R_n,\quad q_{{\rm mid},n}=q_{\rm mid}/R_n^4 .
$$
Na svakom fiksnom kompaktu vremena $\tau\in(-\infty,0]$, (E), (A) i standardno glatko zaglađivanje stvarne NS na prethodnom normaliziranom prozoru daju uniformne lokalne više gradijente, bez novih pretpostavki o budućnosti. Možemo izabrati subseq s lokalno glatkim U limitom koji rješava puni ancient NS; tlakova Poissonova lokalna konvergencija slijedi iz glatke lokalne konvergencije i globalnog $\|\nabla U_n\|_2^2$ capp-a (udaljeni kernel Hessiana ≤Cdist⁻³ puta globalni L¹ Poissonov izvor). Solenoidalni L⁶ limit ne sadrži prostornu konstantu. Za $\tau$ dovoljno negativan, trajanja rekorda u A daju $\|U(\tau)\|_\infty\le C(-\tau)^{-1/2}$, $\|\nabla U(\tau)\|_2^2\le C(-\tau)^{-1/2}$. To je još Type I, ne dokaz da je limit nula.

Na završnom prozoru $\|\Xi_n\|_1$ uniformno omeđen. Iz (C) stvarna vektorska backward PDE (nemaskirana varijanta s dva age-ruba) daje izvor L¹ uniformno u reskaliranim jedinicama; grube indikatore D ne deriviramo osim stvarnih dobnih rubova. Filtriranje fiksnom glatkom annular jezgrom i $\operatorname{div}U_n=0$ daje uniformnu prostornu i vremensku Lipschitz ogradu za S_{m,n} (derivacije padaju na fiksnu jezgru, $U_n\Xi_n$ L¹). Zato postoji lokalno uniformni prstenasti limit na unutarnjem fiksnom cilindru. Midband q limit slijedi filtriranjem glatke lokalne konvergencije u i Schwartzova repa uz uniformni globalni L∞. Na fiksnom cilindru ostaje pozitivan produkt $q_{\rm mid,lim}S_{m,\rm lim}$, dakle nije nulti profil ni nulti odgovor. **Oprez:** nije dokazano da je lokalni limit duala identičan dualu limita s točno određenom limitnom vremenskom podjelom. Za to treba dodatno proći weak selektore, transport i terminalne rubove; ne tvrdimo zatvaranje.

Nontrivial ancient profil s identičnim q=0 (i gradijentom tlaka 0 u canonical realizaciji) bio bi nemoguć: svaka komponenta za stvarni drift slijedi pasivni heat s principom maksimuma, a $\|U(\tau)\|_\infty\to0$ kad $\tau\to-\infty$. Stoga ovaj nužni nenulti profil ne može biti posve pressure-free. No nema razloga iz danih procjena da q=0. [Albritton–Barker, local Type I singularities and Liouville theorems](https://arxiv.org/abs/1811.00502) daje kontekst ancient profila; dodatne L³ hipoteze tamo nisu ovdje dokazane. U našem reskaliranju ukupna L² energija može rasti; nije dopušteno pretpostaviti konačnu energiju ancient profila iz konačne energije izvornog fluida.

## 6. Što još nije izvedeno iz pune dinamike

Naša nova \nu=1 kriterijska meta može se izabrati kao (N) $R^{-3}\int\|\widetilde\Delta_m q_{\rm mid}\|_2^2=o(1)$ na istom subsequencu, ili (Q) stvarna nekolinearnost u istom izlaznom prstenu $\int R^2\mathfrak A\to0$, ili izravno **potpisani** lokalni produkt (M),(P). Stvarni materijalni evolucijski zakon $ (D_t-\Delta)q=-2\operatorname{tr}(A^3)-2\operatorname{tr}(AH_p)-2\sum_k\operatorname{tr}((\partial_k A)^2)$ (A=∇u, nije palinstrofija) zadržava tlak, rotaciju, deformaciju. Za fiksni prsten njegovo filtriranje dodaje stvarni komutator $[u\cdot\nabla,\widetilde\Delta_m]q$, s predznakom prema tome na kojoj strani je napisan. Nije dokazano da taj komutator i stvarni Hessianov član daju o(1), čak ni uz (S). Ne pretpostavljamo da je spektar jednoosan, da se dvije zone poništavaju ili da se faze slučajno raspadaju.

**Najpreciznije:** A bi zahtijevala ne samo veliki BMO odgovor nego stalnu obnovu (Q),(S) i lokalnog potpisanog Poissonova izvora u jednom fiksnom relativnom prstenu kroz završne male prozore. Nije isključen taj režim. U B za svaki k,n (H) ostaje, ali $\beta_{k,n}$ može biti veća od L i onda nema donjeg pozitivnog rada (B). Nema zaključka o globalnoj regularnosti; ¾D₃ netaknuto.
