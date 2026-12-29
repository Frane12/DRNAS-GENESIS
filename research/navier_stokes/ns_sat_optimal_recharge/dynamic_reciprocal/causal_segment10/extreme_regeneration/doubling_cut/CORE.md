# CORE • cijena na istom rezu

[Sažetak](README.md) · [Obnova i broj etapa](RENEWAL.md) · [Dugi boravci](BALANCE.md) · [Polja](NEMESIS.md)

Osnova je [f745927](https://github.com/Frane12/DRNAS-GENESIS/commit/f74592733e98d5da50911ff3802e24677aedb6d4). Na $\mathbb R^3$ radimo s jednim netrivijalnim glatkim neforsiranim rješenjem na svakom kompaktnom prefiksu do fiksnog konačnog horizonta $T_*$, uz pretpostavke [rekordnog teorema](../record_price/README.md). Viskoznost i baze pragova su fiksne. Konstante mogu ovisiti o njima, početnim podacima, horizontu i izričito označenim parametrima. Ne ovise o broju etapa, rezu ili budućem maksimumu. Fizičkih $3D_3/4$ ostaje u cijelosti raspoloživo.

## 1. Dvije jednake formule za Γ

Neka su $A=\nabla u$, $G=Au$, $g=|G|$, $e=G/g$ na pozitivnom skupu, $U=\|u\|_2^2$, $Z=\|A\|_2^2$, $A_2=\|\Delta u\|_2^2$, $P=\langle\Delta u,G\rangle$. Vrijedi $U'=-2\nu Z$, $Z'=2(P-\nu A_2)$. Uz $M=\max_{s\le t} Z(s)$, $X=M/Z_0$, $\ell=\log X$, $W=1+\ell$, $w=1/W$, $z=1+Z/Z_0$, $r_U=U_0/U$, uzimamo izvorne pragove
$$
 F=b_1 X^{2/5} z+b_2 z^{5/4} r_U^{1/4},
 \qquad \bar F=F|_{z\mapsto 1+X}.
$$
Uz $b>0$ i prostorno konstantni prag f koristimo
$$
 l_f=\log_+\frac{g+b}{f+b},\quad S_f=\int(g-f)_+,\quad
 E_f=\int[(g+b)l_f-(g-f)_+],\quad v_f=\frac{f'S_f}{b+f},
$$
$$
 D_{r,f}=\nu\int_{g>f}\frac{|\nabla g|^2}{g+b},\quad
 D_{a,f}=\nu\int g l_f|\nabla e|^2,\quad d_f=D_{r,f}+D_{a,f}/4.
$$
Svi nenaznačeni unutarnji integrali su prostorni. Puni tenzor i rad su
$$
 T_G=\nabla p\otimes u+u\otimes\mathbb P G+2\nu AA^\top,\qquad
 q_f=\int T_G:\nabla(e l_f).
$$
Neovisna provjera znaka koristi $(D_t-\nu\Delta)G=-\operatorname{div}T_G=R$, gdje je $R=-(\nabla^2 p)u-A(\nabla p+G)-2\nu\sum_i(\partial_i A)\partial_i u$. Slijedi $q_f=\int l_f\,e\cdot R$ i $E_f'=q_f-D_{r,f}-D_{a,f}-v_f$. Transport se integrira bez ruba. Pomak nivoa je nužan i pri padu.

U [izvornoj definiciji](../CORE_GENESIS_SIGNED_EXCESS_12_5.md) neka se gustoća K ovdje zove $\mathscr K$, da je ne miješamo s pragom brzine K. Uz $N=\nu g|\nabla e|^2$ glasi
$$
 \mathscr K=l_{\bar F}(e\cdot R-3N/4)-
 \frac{\bar F'}{b+\bar F}(g-\bar F)_+
 +\nu 1_{F<g\le\bar F}\frac{|\nabla g|^2}{g+b}
 +(l_F-l_{\bar F})N/4 .
$$
Zadnji član djeluje i iznad $\bar F$. Izravnim zbrajanjem $\int\mathscr K=E_{\bar F}'+d_F$. Stavimo $m=\min(\mathscr K_+,\nu\sqrt{Z_0/U_0}\,g^{3/2}/\sqrt Z)$, $P_m=\int_0^T w\int m$ i $I_R=\int_0^T w\int(\mathscr K-m)$. Vrijedi $P_m\le C_{\rm data}$ jer $\|G\|_{3/2}\le\|u\|_6\|\nabla u\|_2\lesssim Z$ i $\int Z\le U_0/(2\nu)$. Za svaki rez T imamo
$$
 \begin{aligned}
 \Gamma(T)&= I_R(T)+w(T)(E_F-E_{\bar F})(T)\\
 &=\int_0^T j(t)\,dt,\quad
 j=w\left(q_F-\tfrac34D_{a,F}-v_F-\int m\right)\\
 &=w(T)E_F(T)-E_F(0)-\int_0^T E_F\,dw+\int_0^T w d_F\,dt-P_m(T).
 \end{aligned}                                                    \tag{1}
$$
Naime $dw=-w^2d\ell$ djeluje samo na kontaktima $Z=M$ gdje je $E_F=E_{\bar F}$. Razlika iščezava i na početku. Sama memorija $-\int E_F\,dw$ ne iščezava. Nema dodatnog terminalnog člana u drugom ili trećem retku. Na rekordu je $\Gamma=I_R$. Razlika (1) na krajevima svake etape, uključujući zadnju nedovršenu do T, teleskopira bez ponovnog pokretanja.

## 2. Koliko rekordnog prirasta mora biti brzo

Pišimo $Z_j=2^jZ_0$, $t_0=0$, $t_j$ prvi doseg $Z_j$, $I_j=[t_j,t_{j+1}]$, $\mathcal R=\{Z=M,Z'>0\}$. Neka su
$$
 d\tau=Z^2\,dt/\nu^3,\quad a=\nu^4A_2/Z^3,\quad p_*=\nu^3 P/Z^3,\quad
 d=p_*-a,\quad B_j=\int_{I_j\cap\mathcal R}d\tau,\quad
 A_j^\tau=\int_{I_j}d\tau .
$$
Tada je $d\log Z=2d\,d\tau$ na svim vremenima, $d\ell=2\,1_{\mathcal R} d\,d\tau$. Puni sat izvan rekorda iznosi $A_j^\tau-B_j$. Na dovršenoj etapi $\int_{I_j\setminus\mathcal R} d\,d\tau=0$, jer su oba kraja rekordi. Na nedovršenoj je taj integral $\frac12\log(Z(T)/M(T))$. Nema zaključka o poništenju j na istom skupu.

Iz $|p_*|\le C_S a^{3/4}$, dobivenog integracijom transporta po dijelovima i interpolacijom $\|\nabla u\|_3$, slijedi na $\mathcal R$ da je $a<C_S^4$ i $0<d\le D_*:=\max_{x\ge0}(C_S x^{3/4}-x)<\infty$. Za $B_j\le K$ i $\delta=\log(2)/(4K)$ na $S_j=I_j\cap\mathcal R\cap\{d\ge\delta\}$ vrijedi
$$
 \int_{S_j}d\ell\ge\log2-2\delta B_j\ge\tfrac12\log2,\qquad
 \tau(S_j)\ge\frac{\log2}{4D_*},\qquad
 a\ge a_K=(\delta/C_S)^{4/3}.                                    \tag{2}
$$
Ako je $\delta>D_*$ takvih etapa nema. Odstranimo li još prvu i zadnju osminu rekordnih razina svake etape, preostaje barem četvrtina $\log2$. Ne pretpostavljamo da je $S_j$ povezan.

## 3. Kutna cijena iz stvarnog F

Za rastući rekord stavimo $k=Z/\nu^2$ i skalirajmo $u=\nu k v$, $x=x_*+y/k$, $s=t+\sigma/(\nu k^2)$. U prošlosti je $\|\nabla v\|_2\le1$. Na završetku $\|\Delta v\|_2^2=a$ i $\|(v\cdot\nabla)v\|_2^2\ge a$ po Cauchyju i $p_*>a$. Za $a\ge\epsilon>0$ ova donja ograda i uniformna $L^{3/2}$ ograda daju točku s akceleracijom omeđenom odozdo u skaliranim jedinicama.

Provjera [kutne leme, §3](../record_price/README.md#3-rigidity-at-records-where-a-stays-positive) koristi samo kratki prošli interval. Za dovoljno velike rekorde taj interval postoji po lokalnom postojanju iz podataka. Eksponencijalna Fourierova ograda iz tamošnjeg dokaza daje lokalnu analitičku kompaktnost nakon translacije. Kad se ne bi moglo izabrati jedinstveno $c_\epsilon>0$ u (3) ispod, niz s prostornim pragom i cijenom koji idu u nulu dao bi nenulti profil čija akceleracija na kugli ima fiksni pravac. Analitički se nastavljaju dvije komponente okomite na taj pravac. Na potpunim krivuljama zamrznutog vektorskog polja poprečna brzina je konstantna. Ako je nenulta, krivulja odlazi u beskonačnost, što proturječi opadanju uniformno Lipschitzova $L^6$ profila. Preostalo jednosmjerno polje ima nultu akceleraciju po nestlačivosti. Time, uz moguće smanjenje konstante,
$$
 \nu\int_{g\ge c_\epsilon\nu^2 k^3}g|\nabla e|^2
       \ge c_\epsilon \nu^3 k^2.                                  \tag{3}
$$
Faktor desno je $\nu^2 d\tau/dt$. Nema tvrđenja o uniformnosti kad $\epsilon\downarrow0$.

Na rekordu je $Z^2\le UA_2$, dakle $U\ge\nu^4/(C_S^4 Z)$. Za $H=bX^{3/2}W\sqrt{U_0/U}$ dobivamo
$$
 F/H\lesssim W^{-1}\big(X^{-1/10}r_U^{-1/2}+X^{-1/4}r_U^{-1/4}\big),\qquad
 (H+b)/(\nu^2k^3)\lesssim W/X.
$$
Stoga je eventualno $F\le H$ i na skupu iz (3) $w l_F\ge w l_H\ge 1/3$. Upravo to uklanja pad težine na kasnim etapama. Na svim kasnim rastućim rekordima s $a\ge\epsilon$ vrijedi $w d_F\,dt\ge c'_\epsilon\nu^2 d\tau$. Prema (1)–(3) na istom rezu T, za broj dovršenih brzih etapa,
$$
 \boxed{\Gamma(T)/\nu^2\ge c_K N_K(T)-C_K.}                        \tag{4}
$$
Može se uzeti $c_K=c'_{a_K}\log(2)/(4D_*)$. U $C_K$ ulaze početna entropija, ograda $P_m$ i najviše fiksan broj ranih razina prije uniformnosti (3) i usporedbe H. Pozitivni terminalni i memorijski članovi ostaju u (1). Ovo nije donja ograda na svaku pojedinačnu potpisanu promjenu $\Delta\Gamma_j$.

## 4. Prijenos s I, puni sat i uvjet tipa I

Ovdje I označava baš [izvorni integral iz (8)–(9)](../combined_audit/ANALYSIS.md), s tamošnjim $C_0=b_1 X^{2/5}+b_2 r_U^{1/4}$, maskom $\mathcal O$, korekcijom $\mathcal S$ i stopom $\mathcal K=w(E_{C_0}'+d_F)-\nu^2\mathcal S'$. Uz $\mathcal B(H)=w(T)H(T)-\int_0^T H\,dw$, integracija na cijelom prefiksu daje zasebnu usporedbu
$$
 \Gamma=I+E_{C_0}(0)-E_F(0)+\int_{[0,T]\setminus\mathcal O}\mathcal K\,dt
       +\nu^2\mathcal S(T)-\mathcal B(E_{C_0}-E_F)-P_m .
                                                                    \tag{5}
$$
Na rekordu stoga $\Gamma\le I+C$ po ocjeni pozitivnog dijela komplementa iz (9). Nema obratne procjene iz iste nejednakosti. Posebno se $\mathcal K$ ne može samo zamijeniti s j pod starom maskom.

Za zasebnu provjeru gornjeg reda **uz uvjet na puni sat** iz $E_F\le E_{C_0}$ i $d_F\le d_{C_0}$ u (1) slijedi $\Gamma\le E_{C_0}(0)-E_F(0)+\int w q_{C_0}$ jer je $C_0'\ge0$. Na kasnim vremenima kratko zaglađivanje s $k=M/\nu^2$ daje $w\|l_{C_0}\|_\infty\lesssim1$. Na ranom kompaktnom intervalu koristi se lokalna ograda iz podataka. Po [prostornom računu](../combined_audit/CORE.md) vrijedi
$$
 w|q_{C_0}|dt\le C\nu^2(a^{1/4}+\sqrt a)\,d\tau.
$$
Na cijeloj etapi, uključujući padove, $\int a\,d\tau=\int p_*\,d\tau-\log(2)/2\le\frac12\int a\,d\tau+C A_j^\tau$. Slijedi $\Gamma(t_J)/\nu^2\le C(1+\sum_{j<J} A_j^\tau)$. To je provjera pod dodatnom hipotezom. Ne daje traženu opću ogradu i ne koristi se za neovisnu procjenu broja brzih etapa.

Ako na hipotetskoj singularnoj grani $Z(t)\le K_0\nu^{3/2}/\sqrt{T_*-t}$, onda već u $t_j$ vrijedi $T_*-t_j\le K_0^2\nu^3/Z_j^2$. Prije sljedećeg dosega $Z\le2Z_j$, pa
$$
 B_j\le A_j^\tau\le4K_0^2,\qquad
 c(K_0)J-C(K_0)\le\Gamma(t_J)/\nu^2\le C(K_0)(1+J).
$$
Ako uvjet vrijedi tek na repu, konačni početak ulazi u konstantu. Ovo je uvjetna posljedica za granu Alpöge–Buckmaster s navedenom ogradom. Ne zaključujemo postojanje takve grane niti provjeru vanjskog dokaza. Za tu hipotezu $N_{4K_0^2}(t_J)=J$ na cijeloj grani, do eventualno konačnog početka. Univerzalna logaritamska ocjena tog broja već bi sama isključila ovaj scenarij.

## 5. Granice prijenosa

$Z$ ima jedinicu duljina³/vrijeme², $k=Z/\nu^2$ je inverzna duljina, $\tau,a,p_*,B_j$ su bezdimenzijski, a $\Gamma$ ima jedinicu $\nu^2$. Faktor dva u $d\ell$ dolazi iz pune norme. Duhamelov ulaz sa završnom normalizacijom ima jedinicu $\sqrt Z$. Prostorne sredine na torusu iz [numeričkog izvještaja](NEMESIS.md) ne prenose ovu analitičku kompaktnost, osobito ne zaključak o opadanju profila u beskonačnosti.

Za Taoov tip usrednjenog modela zapisan kao dodatak solenoidalne sile f, $\langle u,f\rangle=0$ ne uklanja $\langle-\Delta u,f\rangle$ iz rasta Z, $\langle f,\phi_j\rangle$ iz toplinskog testa niti $(\nabla f)u+Af$ iz materijalne jednadžbe. Kinetička jednakost i samo brojanje vremena ne razlikuju modele. Fizički koraci ovdje su identitet za G, stvarna neprojekcijska i projekcijska mjesta u kontrakcijama te lokalizacija stvarnog transporta u [izvodu obnove](RENEWAL.md). Nisu dobivena dodatna sredstva iz fizičkog $D_3$.
