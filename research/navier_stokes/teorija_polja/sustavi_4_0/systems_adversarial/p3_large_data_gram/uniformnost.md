# Može li konstanta ostati ograničena?

**Kratak odgovor.** Za izvornih 49 sondi opća uniformna ocjena nije moguća. Već na glatkom periodičkom primjeru iz projekta najmanja moguća konstanta raste barem linearno s terminalnim vremenom. Ako bi postojala singularnost u konačnom vremenu, i tada bi konstanta nužno rasla. Mehanizmi rasta su različiti.

## Što točno mjerimo

Zadržavamo definicije iz [prethodnog izvoda za fiksni terminal](https://github.com/Frane12/DRNAS-GENESIS/blob/2ad7829c4a9dc832d31d20fcdaba1ba706c6c874/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/p3_large_data_gram/spektar.md). Za neforsirani 3DNS na $\mathbb R^3$ ili $\mathbb T^3$ uzimamo jako solenoidalno rješenje iz $H^s$, $s>5/2$, i $0\le t\le T<T_*$. Neka su $Q$ gradijentna projekcija, $K=U(T,t)$ pasivna evolucija s istom viskoznošću $\nu>0$, $a=Ku$, $b=\nabla p$,
$$
 X=\|\nabla u\|_2^2,\quad c_0=2(149/25-269/300)\nu^2,\qquad
 F=\tfrac14(\|u\|_4^4-\|a\|_4^4)+c_0 X\ge c_0 X .
$$
Za stupce $A_i$ iz [block.py](https://github.com/Frane12/DRNAS-GENESIS/blob/2ad7829c4a9dc832d31d20fcdaba1ba706c6c874/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/p3_large_data_gram/block.py) koristimo izvorne koeficijente. Neka su
$$
 S_T v=\sqrt{F/\nu}\sum_i v_i A_i,\quad B_T=-\sqrt{\nu/F}\,b,\quad
 g_T=S_T^*S_T,\quad j_T=S_T^*B_T,\quad
 \Lambda_T=\sup_{0\le t\le T}\|g_T(t)\|_{\rm op}.
$$
Kod $F=0$ stavimo $B_T=0$. U ortonormiranoj svojstvenoj bazi Grama pišimo $\lambda_i,j_i$ za svojstvene vrijednosti i komponente rada. Definiramo
$$
 P_T(x)=\int_0^T\sum_{0<\lambda_i\le x\Lambda_T}
 \frac{|j_i|^2}{\lambda_i}\,dt,\qquad
 \boxed{C_T^{\rm opt}=\sup_{0<x<1}\log(1/x)\,P_T(x)} .
$$
Ako je Gram nula, uzimamo $C_T^{\rm opt}=0$. Integrand je kvadrat norme projekcije $B_T$ na odgovarajuće lijeve singularne vektore $S_T$. Uključujemo cijele višestruke svojstvene prostore. Svaka konstanta iz prethodne logaritamske ocjene mora biti barem $C_T^{\rm opt}$.

## Tri rezultata za neovisnu provjeru

* **Konačni maksimalni $T_*$.** Hipotetski gubitak regularnosti povlači $C_T^{\rm opt}\ge c\log(1/(T_*-T))-C$ u fiksnim jedinicama. Dokaz na str. 2 koristi samo prve dvije sonde za donju ogradu rada.
* **Regularni $T_0>0$.** Na str. 3–4 dajemo nužan i dovoljan uvjet za lokalnu uniformnost uz $\Lambda_{T_0}>0$. Očuvanje najvećeg ranga je dovoljno.
* **$T_*=\infty$.** Na str. 5–7 dokazujemo $\liminf_{T\to\infty} C_T^{\rm opt}/(\nu T)>0$ za izvorni periodički 2D3C pokus. Na str. 8 je odvojena računska provjera.

\newpage

# Ako je maksimalno vrijeme konačno

Za prve dvije sonde vrijedi $A_1=QK^*(|a|^2a)$ i $A_2=D-A_1$, gdje je $D=Q(|u|^2u)$. Zato $S_T(e_1+e_2)=\sqrt{F/\nu}\,D$ na cijelom intervalu. Stavimo $J_4=-\langle b,D\rangle$. Iz $\|b\|_2\le\|u\|_\infty\sqrt X$ i $F\ge c_0 X$ dobivamo
$$
 |J_4(t)|\le \sqrt{2\Lambda_T}\,\|B_T(t)\|_2
 \le (2\nu\Lambda_T/c_0)^{1/2}\|u(t)\|_\infty . \tag{1}
$$

## Konačan integral brzine i nužan rast Grama

Čak i ako je $T_*<\infty$, vrijedi $H=\int_0^{T_*}\|u\|_\infty\,dt<\infty$. Zaista, energija daje $\int X<\infty$. Uz $Y=\|\Delta u\|_2^2$, test s $-\Delta u$, interpolacija i Young daju $X'+\nu Y\le C_\nu X^3$ jer se nelinearni član ograniči s $C X^{3/4}Y^{3/4}$ nakon uklanjanja srednjaka. Dijelimo s $(1+X)^2$ i integriramo. Iz ograničenosti $1/(1+X)$ slijedi $\int Y/(1+X)^2<\infty$. Agmon i Hölder završavaju račun,
$$
 \int_0^{T_*}\|u-\bar u\|_\infty\,dt
 \le C\left(\int_0^{T_*}(1+X)\,dt\right)^{3/4}
       \left(\int_0^{T_*}\frac{Y}{(1+X)^2}\,dt\right)^{1/4}.
$$
Na $\mathbb R^3$ uzimamo $\bar u=0$, a na torusu je srednjak konstantan.

Pišimo $M=\|u\|_4$. Test s $|u|^2u$ daje $(M^4)'/4\le J_4$, pa je
$$
 M(T)^4\le M(0)^4+4H(2\nu\Lambda_T/c_0)^{1/2}.
$$
Pri konačnom maksimalnom vremenu $M(T)\ge c_\nu(T_*-T)^{-1/8}$ za $T$ blizu $T_*$. Za potpunost, toplinska ocjena iz $L^2$ u $L^4$ s jednom derivacijom i Lerayevom projekcijom ima faktor $C_\nu h^{-7/8}$ za $0<h\le1$ po Soboljevu i Plancherelu. U blagoj jednadžbi od $T$ do prvog udvostručenja norme zato vrijedi $M(T+h)\le M(T)+C_\nu h^{1/8}(2M(T))^2$. Udvostručenje mora nastupiti jer bi ograničena norma dala nastavak po Serrinu. Slijedi tvrdnja, pa **$\Lambda_T\ge c/(T_*-T)$** blizu kraja.

## Raniji rad ulazi u rep

Postoji fiksni kompaktni interval $I\subset (0,T_*)$ na kojem $\int_I J_4^2>0$, inače $M$ ne bi rasla bez granice. Na $I$ postoji $R>0$ s $\|g_T(t)\|\le R$ za sve kasnije terminale. To slijedi iz kontrakcija $K,K^*$, ograničenosti $u$ na $I$ u $L^2\cap L^\infty$ i $F\le M^4/4+c_0X$. Za $x=R/\Lambda_T<1$ sve pozitivne vrijednosti na $I$ ulaze u rep. Projekcija na $S_T(e_1+e_2)$ daje
$$
 C_T^{\rm opt}\ge \log(\Lambda_T/R)\int_I J_4^2/(2R)\,dt .
$$
**Slabiji test za nastavak.** Za kandidat $T_0<\infty$ i regularno rješenje na $[0,T_0)$ stavimo $h=(T_0-T)/T_0$. Nastavak kroz $T_0$ slijedi ako vrijedi barem jedna od dviju jednakosti
$$
 \liminf_{T\uparrow T_0} C_T^{\rm opt}/\log(1/h)=0
 \qquad\text{ili}\qquad
 \liminf_{T\uparrow T_0} P_T(h^\alpha)=0\quad\text{za neki }0<\alpha<1 .
$$
Zaista, pri gubitku regularnosti $R/\Lambda_T=O(h)\le h^\alpha$ blizu kraja, pa i taj jedan prag zahvaća raniji rad. Nije dokazano da se ijedan od uvjeta uvijek ostvaruje.

\newpage

# Kada uniformnost ipak vrijedi

Neka se rješenje regularno nastavlja kroz $T_0>0$ i $\Lambda_{T_0}>0$. Pišimo $\delta=T_0-T>0$ u fiksnim jedinicama. Rezultat vrijedi za konačne polinomske obitelji iz prethodnog rada. Ovdje radimo s punim Gramom, bez dijeljenja s $\Lambda_T$.

## Kriterij za regularan terminal

Neka je $r$ najveći rang za $T$ u maloj otvorenoj okolini $T_0$ i $0<t<T$, a $r_0$ najveći rang za sam $T_0$. Za $k\ge1$ i glavne podmatrice definiramo
$$
 d_k=\sum_{|I|=k}\det g_{II},\qquad
 n_k=\sum_{|I|=k}j_I^\top\operatorname{adj}(g_{II})j_I .
$$
Kad je rang $k$, omjer $n_k/d_k$ je puna projicirana akcija $j^\top g^\dagger j$. Svaka nezavisna $k$-torka razapinje isti prostor, a kod singularne podmatrice je $j_I\in\operatorname{ran}g_{II}$ pa je doprinos brojniku nula. Općenito $0\le n_k\le \|B_T\|_2^2 d_k$.

Neka je $m$ prvi red u razvoju $d_r$ po $\delta$ čiji koeficijent nije identički nula u vremenu. Stavimo $\widetilde d=d_r/\delta^m$, $\widetilde n=n_r/\delta^m$ uz produženje do nule. Za gotovo svaki $0<t<T_0$ definiramo
$$
 p_*(t)=\frac{\widetilde n(0,t)}{\widetilde d(0,t)},\qquad
 p_0(t)=\frac{n_{r_0}(T_0,t)}{d_{r_0}(T_0,t)},\qquad
 E=\int_0^{T_0}(p_*-p_0)\,dt .
$$
Vrijedi $p_*\ge p_0$ jer je puna akcija supremum neprekidnih izraza $2v^\top j-v^\top g v$ po fiksnim vektorima $v$, a $p_*$ je limes punih akcija. Tvrdimo
$$
 \boxed{\quad \sup_{T_0-\varepsilon<T<T_0} C_T^{\rm opt}<\infty
 \text{ za neko }\varepsilon>0\quad\Longleftrightarrow\quad E=0 .\quad} \tag{2}
$$
Kad je $r=r_0$, imamo $m=0$ i uvjet je automatski zadovoljen.

## Zašto je razvoj uniforman do rubova

Koristimo vremenske diskove iz [dokaza za fiksni terminal](https://github.com/Frane12/DRNAS-GENESIS/blob/2ad7829c4a9dc832d31d20fcdaba1ba706c6c874/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/p3_large_data_gram/spektar.md). Blizu lijevog kraja i na unutarnjim dijelovima zadržimo koordinatu $t$ i rastavimo $K=U(T,w)U(w,t)$ u fiksnom realnom međuvremenu $w<T_0$. Terminal može varirati u malom kompleksnom disku oko $T_0$. Po potrebi umetnemo dodatne realne podintervale. Blizu desnog kraja držimo $s=T-t$ fiksnim u disku $|s-R|<R$ i variramo $T$. Tada je cijela dionica $T-s+\theta s$ u okolini holomorfnosti brzine. Za oba smjera pasivne evolucije vrijedi ista kontrakcijska ocjena jer $|s|^2<2R\operatorname{Re}s$.

\newpage

# Dokaz kriterija pri promjeni ranga

Prethodne lokalne konstrukcije daju ograničene zajednički holomorfne $g,j$ na konačnom pokrovu. Za $j_i=-\langle b,A_i\rangle$ koristimo bilinearno sparivanje i $b=-Q((u\cdot\nabla)u)$. Kompleksni korijen težine nije potreban. Identiteti Taylorovih koeficijenata prenose se po preklopima. Na desnom dijelu zamjena $t=T_0-\delta-s$ čuva prvi nenulti red jer su svi niži koeficijenti identički nula. Konačnost $m$ slijedi iz analitičnosti i definicije $r$. Iz $0\le n_r\le C d_r$ na realnoj osi slijedi iščezavanje svih redova ispod $m$ i za $n_r$. Cauchyjeve ocjene u $\delta$ daju uniformne ograde za oba kvocijenta i njihove prve derivacije na manjim diskovima parametra.

Na svakom dijelu pokrova $g_0,j_0$ označavaju vrijednosti pri $\delta=0$ uz isti lokalni vremenski argument. Funkcije $\widetilde d(0,\cdot)$ i $d_{r_0}(T_0,\cdot)$ imaju izolirane unutarnje nule. Biramo središta diskova izvan oba skupa nula. Po neprekidnosti su vrijednosti u središtima za sve male $\delta$ odvojene od nule. Radijalna lema (2) iz prethodnog rada daje, uniformno za $0<y<1/2$,
$$
 |\{\widetilde d(\delta,\cdot)\le y\}|+
 |\{d_{r_0}(T_0,\cdot)\le y\}|\le C/\log(1/y).
$$
Ovo je zbroj mjera u lokalnim koordinatama, s konačno mnogo preklopa. Posebno je rang $r$ gotovo svuda za sve dovoljno male $\delta>0$. Također $0<c\le\Lambda_T\le C$.

## Dovoljnost

Neka je $E=0$, pa je $p_*=p_0$ gotovo svuda. Dovoljno je gledati mali $x$. Stavimo $\theta=x^{1/(4(m+1))}$.

* Ako je $\delta\ge\theta^2$, postojanje pozitivne vrijednosti ispod ili na pragu $x\Lambda_T$ daje $d_r\le Cx$ i $\widetilde d\le Cx/\delta^m\le C\sqrt x$. Prethodna mjera i uniformna ograda za $\|B_T\|_2^2$ daju cilj.
* Ako je $\delta<\theta^2$, izostavimo skupove gdje je jedan od dva nazivnika u ocjeni mjere najviše $\theta$. Na ostatku je puna akcija pri $T$ najviše $p_0+C\delta/\theta$ po usporedbi kvocijenata i $p_*=p_0$. Uzmimo $v=g_0^\dagger j_0$. Tad je $\|v\|\le C/\sqrt\theta$ jer je najmanja pozitivna vrijednost $g_0$ barem $c\theta$ i $v^\top g_0v=p_0$. U izrazu $2v^\top j_T-v^\top g_Tv$ gubimo najviše $C\delta/\theta$ prema $p_0$. Za ogradu akcije iznad praga izostavimo niske modove iz tog izraza. Gubimo najviše $2\|v\|\sqrt{x\Lambda_T}\|B_T\|_2$. Zato je rep na ostatku po točki najviše $C(\delta/\theta+\sqrt{x/\theta})\le C'\theta$. Integriranjem i dodavanjem izostavljenih skupova dobivamo (2) u dovoljnom smjeru.

## Nužnost

Za $x=K\delta$ uz dovoljno velik fiksni $K$ sve vrijednosti poslije prvih $r_0$ ulaze ispod praga po Weylovoj ocjeni u lokalnim koordinatama. Za gotovo svaki fiksni unutarnji $t$ akcija iznad praga teži $p_0(t)$ po spektralnom razdvajanju pozitivnog dijela od nule. Dominirana konvergencija daje $P_T(K\delta)\to E$. Ako je $E>0$, konstanta raste barem logaritamski. Raste i najviše logaritamski jer za $x\le\delta^{2(m+1)}$ vrijedi prvi dio dokaza dovoljnosti bez upotrebe $E=0$, a za veći $x$ koristimo $\log(1/x)\le 2(m+1)\log(1/\delta)$ i ograničenu ukupnu akciju. To dovršava dokaz.

\newpage

# Glatki protuprimjer za veliki terminal

## Isti tlak i svih 49 sondi

Uzimamo izvorni periodički test na torusu perioda $2\pi$ s normaliziranom mjerom, $\nu=0{,}02$. Za $\tau=\nu t$, $R=\nu T$, $L=R-\tau$ pišimo
$$
 V=(\sin y,\sin x),\quad W=(V\cdot\nabla)V=(\sin x\cos y,\sin y\cos x),
 \qquad u=e^{-\tau}(V,z(\tau)).
$$
Sva su polja neovisna o trećoj koordinati. Za $\mathcal D=V\cdot\nabla$, $q=e^{-\tau}/\nu$ i $A=1+\Delta$ na dvodimenzionalnom torusu vrijedi
$$
 z_\tau=Az-q\mathcal D z,\qquad z(0)=\cos x+\cos y-\cos(x+y).
$$
Ovo je egzaktno globalno glatko rješenje s $p=e^{-2\tau}\cos x\cos y$ i $b=-e^{-2\tau}(W,0)$. Za sva vremena smjer $B_T$ je $W$, kojem izostavljamo nultu komponentu. Prva dva stupca prije množenja s $\sqrt{F/\nu}$ su $A_1,D-A_1$ sa str. 2. Ostalih 47 su $QK^*\nabla\Psi(Ku)$ za monome $v_1^a v_2^{p-a-c}v_3^c$, gdje $p=4,6,8$, $c=0,2,\ldots,p-2$ i $0\le a\le p-c$. Posebno je prisutan $v_1^4$. Projekcija $Q$ uklanja treću komponentu.

## Kako sitni modovi zadržavaju rad

Rastavimo $S_T=d\,e_2^\top+E_T$, gdje je $d=\sqrt{F/\nu}\,D$. Stavimo $d_0^2=\|d\|^2/2$, $\eta=\|E_T\|_{\rm op}$ i $\rho=\eta^2/d_0^2$ kad je $d\ne0$. Za bilo koji nenulti vektor $H$ iz raspona sondi neka su $c_H,c_D$ apsolutni kosinusi kutova $H,D$ prema $W$.

Najveća svojstvena vrijednost je barem $d_0^2$ po zbroju prva dva stupca. Druga je najviše $\eta^2$ po ograničenju na $e_2^\perp$. Stoga za $x\ge\rho$ iznad praga $x\Lambda_T$ može biti najviše jedan mod. Jedinični lijevi singularni vektor tog moda ima komponentu okomitu na $d$ norme najviše $\eta/d_0$, jer dolazi iz $S_Tv/\sqrt{\lambda_1}$. Njegov apsolutni kosinus prema $W$ je najviše $c_D+\sqrt\rho$. Ukupna projekcija zahvaća barem smjer $H$. Za gustoću repa slijedi
$$
 \boxed{\quad \sum_{0<\lambda_i\le x\Lambda_T}\frac{|j_i|^2}{\lambda_i}
 \ \ge\ \|B_T\|_2^2\,[c_H^2-(c_D+\sqrt\rho)^2]_+ .\quad} \tag{3}
$$
Na sljedeće dvije stranice dokazujemo da jedan terminalni stupac prati tlak dok izravni stupac ostaje pod kutom prema njemu. Ovo objašnjava zašto malošću stupaca ne možemo zaključiti da je malen i njihov projicirani rad.

\newpage

# Terminalna sonda u smjeru tlaka

Na poljima srednjaka nula stavimo $H_s=e^{sA}$ i $R_L=e^L U(T,t)$ u vremenu $\tau$. Neka je $P$ projekcija na frekvencije $|k|=1$. Tada $\|H_s\|\le1$ i $\|H_s(I-P)\|\le e^{-s}$ na svakom $H^m$. Evolucija za $R_L f$ od $s=0$ do $s=L$ ima generator $A-q e^{-s}\mathcal D$. Nestlačivost i Poincaré daju kontrakciju u $L^2$. Za cijeli $m\ge1$ deriviranjem jednadžbe do reda $m$, član u kojem sve derivacije padaju na rješenje nestaje u sparivanju zbog nestlačivosti. Ostali članovi daju
$$
 \partial_s\|R_s f\|_{H^m}^2\le C_m q e^{-s}\|R_s f\|_{H^m}^2 .
$$
Koristimo ekvivalentnu normu zbroja kvadrata derivacija. Stoga su norme ograničene uniformno u $L$ za ograničeni $q$, a Duhamel za glatki $f$ daje $R_L f-H_L f=O(q)$ u $H^m$, uz jednu dodatnu derivaciju ulaza.

## Prvi član koji preživljava projekciju

Uzmimo $f=\sin y$, $h=(R_L f)^3$. Polje $R_L f$ mijenja predznak pod inverzijom $(x,y)\mapsto(-x,-y)$ i pod $(x,y)\mapsto(\pi-x,y+\pi)$ jer transport komutira s obje simetrije. Isto vrijedi za $h$. Zato je srednjak nula i $Ph=\gamma\sin y$ s $\gamma=3/4+O(q)$, uniformno u $L$, po $H^2$ ogradi i $H_L f=f$.

Adjungirana evolucija ide od $L$ do nule uz obrnuti predznak transporta. Jedna iteracija Duhamelove formule daje u $L^2$
$$
 R_L^*h=H_Lh+q\int_0^L e^{-s}H_s\mathcal D H_{L-s}h\,ds+O(q^2).
$$
Zaista, unutarnja adjungirana evolucija od $L$ do $s$ ima uniformnu $H^2$ ogradu istim energetskim računom, pa se od $H_{L-s}h$ razlikuje u $H^1$ najviše za $Cq\int_s^L e^{-r}dr$. To dokazuje uniformni ostatak.

U prvom članu dio $\gamma\sin y\,e_1$ nestaje pod $Q$. Preostali dio ima normu $O(e^{-L})$. U integralu dio iz $(I-P)h$ doprinosi $O(q L e^{-L})$. Vrijedi
$$
 \mathcal D\sin y=W_1,\qquad H_s W_1=e^{-s}W_1,\qquad Q(W_1 e_1)=W/2 .
$$
Zadnja jednakost slijedi iz jednakih divergencija. Prema tome
$$
 Q(e_1R_L^*h)=\frac{\gamma q}{4}(1-e^{-2L})W+
 O_{L^2}\big(q^2+(1+qL)e^{-L}\big). \tag{4}
$$
Stupac za $v_1^4$ prije zajedničke težine upravo je $4e^{-3\tau-4L}$ puta lijeva strana (4). Za dovoljno veliki fiksni $\tau$ pa dovoljno veliki $R$, njegov $c_H$ može se učiniti proizvoljno bliskim jedinici, uniformno na $[\tau,\tau+1]$.

\newpage

# Zašto izravna sonda ne uklanja prepreku

Do pozitivnog faktora $e^{-3\tau}$ izravni smjer je
$$
 D^\circ(\tau)=Q\big((|V|^2+z(\tau)^2)V\big).
$$
Dokazat ćemo da je za sva dovoljno kasna vremena nenult i da za neki $\epsilon>0$ vrijedi $c_D\le 1-\epsilon$.

## Dva moguća vodeća člana

Prema procjeni sa str. 6 sve prostorne Soboljevljeve norme $z$ su ograničene u vremenu. Iz jednadžbe za $Pz$ slijedi $Pz=Z+O(q)$ jer je preostali integral $\int_\tau^\infty q(s)ds=q(\tau)$. Inverzija daje $Z=\alpha\cos x+\beta\cos y$. Za $(I-P)z$ Duhamel i spektralni razmak daju $O((1+\tau)e^{-\tau})$ u svakoj fiksnoj $H^m$ normi. Budući da $\mathcal D Z=-(\alpha+\beta)\sin x\sin y$ leži na $|k|^2=2$, ponovnim uvrštenjem slijedi
$$
 z=Z-\tau q\,\mathcal D Z+O(q).
$$
Pogreška visokih modova omeđena je konstantom puta $e^{-\tau}+\int_0^\tau e^{-(\tau-s)}q(s)(1+s)e^{-s}ds=O(q)$.

Pišimo $X_1=\cos x$, $X_2=\cos y$. Divergencija $(|V|^2+Z^2)V$ jednaka je
$$
 -2\sin x\sin y\big[(\alpha(\alpha+\beta)-1)X_1+
 (\beta(\alpha+\beta)-1)X_2\big].
$$
Ako taj izraz nije identički nula, $D^\circ$ ima nenulti limes. Nije paralelan s $W$ jer je divergencija u ishodištu nula, a $\operatorname{div}W(0)=2$. Ako izraz iščezava, nužno je $\alpha=\beta=\pm1/\sqrt2$. Tada $D^\circ/(\tau q)$ teži
$$
 Q\big(2(X_1+X_2)\sin x\sin y\,V\big).
$$
Divergencija prije i poslije projekcije u $(\pi/2,\pi/2)$ iznosi $-4$, gdje je divergencija $W$ nula. I taj limes je nenult i neparalelan. Time je dokazana tražena odvojenost kutova.

## Rast optimalne konstante

Fiksiramo dovoljno kasni $I=[\tau_0,\tau_0+1]$ tako da je $c_D\le1-\epsilon$ i, po (4), $c_H\ge1-\epsilon/2$ za sve dovoljno velike $R$. Na $I$ je $\|D\|$ odvojena od nule. Vrijedi $Ku=e^{-R} R_L(V,z)$ s uniformnom $H^2$ ogradom za zadnji faktor. Adjungirana evolucija na srednjaku nula dodaje faktor $e^{-L}$, a konstantni dio uklanja $Q$. Svaki terminalni stupac stupnja $p$ prije težine ima normu $O_I(e^{-L-(p-1)R})$. Otuda $\sup_I\rho\le C_I e^{-8R}$.

Uzmimo $x_R=2C_I e^{-8R}$. Na $I$ je $\|B_T\|_2$ uniformno odvojena od nule jer je $F$ omeđena odozgo i $b\ne0$. Iz (3) i $dt=d\tau/\nu$ dobivamo $P_T(x_R)\ge m_I>0$ za sve dovoljno velike $R$. Dakle
$$
 C_T^{\rm opt}\ge m_I(8\nu T-\log(2C_I)).
$$

\newpage

# Provjera na tri mreže

Računska kontrola koristi (3) na fiksnom intervalu $4\le\tau\le5$. Analitički dokaz sa str. 7 bira dovoljno kasan interval i ne pretpostavlja da je ovaj numerički izbor dovoljan u kontinuumu. Vremena su bezdimenzijska, pa pri $\nu=0{,}02$ vrijednost $R=17$ odgovara $T=850$.

## Račun bez dijeljenja sitnim vrijednostima Grama

U Fourierovoj aproksimaciji računamo $Z_L=R_L(V,z)$ i adjungiranu evoluciju za kub prve komponente. Druga horizontalna komponenta dobiva se zamjenom $x,y$. Treća je $z(R)$ po pravilu sastavljanja. Smjer $H$ dobiva se projekcijom iz (4). Za procjenu $\eta$ koristimo zbroj kvadrata normi stupaca. Uz $N_4=8$, $N_6=15$, $N_8=24$ i $\langle\cdot\rangle$ kao prostorni prosjek, uzimamo
$$
 \widehat\rho=
 \frac{e^{-2L-6R}}{\|D\|_2^2/2}
 \left[2\langle|Z_L|^6\rangle+
 \sum_{p=4,6,8}N_p p^2 e^{-(2p-8)R}\langle|Z_L|^{2p-2}\rangle\right].
$$
Na razini točnih polja $\rho\le\widehat\rho$ jer je $\|\nabla\Psi(v)\|\le p|v|^{p-1}$ za monom stupnja $p$, prva sonda ulazi dvaput, a $F/\nu$ se skrati. Za uzorke uzimamo $x=2\max\widehat\rho$. Simpsonova suma desne strane (3) s $\widehat\rho$ daje broj $M_{\rm num}$. Ni maksimum uzoraka ni suma nisu intervalni certifikati.

| $R=\nu T$ | Relativni prag $x$ | $M_{\rm num}$ | $M_{\rm num}\log(1/x)$ |
|---:|---:|---:|---:|
| 7 | $9{,}6233\cdot10^{-4}$ | 0,01753124 | 0,121775 |
| 9 | $1{,}0597\cdot10^{-10}$ | 0,01752841 | 0,402590 |
| 13 | $1{,}3401\cdot10^{-24}$ | 0,01752831 | 0,963519 |
| 17 | $1{,}6971\cdot10^{-38}$ | 0,01752831 | 1,524425 |

Na najfinijoj mreži najmanji $c_H$ je iznad 0,994, a najveći $c_D$ ispod $1{,}55\cdot10^{-6}$. Fourierov rez i broj Simpsonovih podintervala su $(8,8)$, $(12,16)$ i $(16,32)$. Između zadnje dvije mreže razlika u zadnjem stupcu ostaje ispod $2\cdot10^{-6}$.

## Reprodukcija i doseg

S NumPyjem i SciPyjem pokrenuti `OPENBLAS_NUM_THREADS=1 python uniform_check.py`, zatim `python verify_uniform.py`. Datoteka `uniform_results.json` čuva rezultate za sve mreže. Druga skripta provjerava i geometrijsku nejednakost (3) na neovisnim konačnim matricama.

Protuprimjer na torusu govori o fiksnoj obitelji sondi i izvornom relativnom pragu. Ne rješava pitanje uniformnosti za globalna rješenja na $\mathbb R^3$ pri $T\to\infty$. U konačnom vremenu dokaz sa str. 2 vrijedi na oba prostora. Nismo dokazali ni isključili pojavu singularnosti.
