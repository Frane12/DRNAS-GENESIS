# DRNAS · Presjek prije povratka

[Izvorni commit 1cb05d13](https://github.com/Frane12/DRNAS-GENESIS/commit/1cb05d136c4eb4fb34d352a3955aa2379765f0dc) · [Jednadžbe (5)–(7)](../README.md#4-teleskop-i-točan-višak) · [Skripta za §5](../periodic_check.py) · [Svi presjeci](prefixes.csv) · [Zajednička vremena](common.csv) · [Graf](cuts.png)

**Zaključak.** §5 priložene bilješke DRNAS_zajednicka_ograda_G.md provjerava identitet prije oduzimanja m i prije izvorne podjele na tenzore. Njegov defekt mjeri neslaganje dviju kvadratura. Za isti periodički primjer ovdje dodatno računamo $I_R$, korekciju za prijenos na $J_F$ i članove (6)–(7). Na $[0,0{,}45]$ stvarni maksimum periodičkog $I_R$ je nula u početku. Z se strogo smanjuje, povratka na rekord nema. Za 3DNS na $\mathbb R^3$ bez korištenja budućnosti dobivamo potpisanu procjenu (D) niže. Tražena log-log ograda ostaje otvorena.

## CORE · Koji se rub pojavljuje gdje

Puna normalizacija je $U=\|u\|_2^2$, $Z=\|\nabla u\|_2^2$, $U'=-2\nu Z$, $\nu>0$. Za netrivijalno glatko rješenje na $\mathbb R^3$ zadržavamo povijest od 0, uključujući $M=\max_{s\le t}Z(s)$, $y=Z/Z_0$, $X=M/Z_0$, $W=1+\log X$, $w=1/W$. Na $I=[t_0,T]$ pišemo $[f]_I=f(T)-f(t_0)$ i
$$
 \mathcal B_I(H)=[wH]_I-\int_I H\,dw .
$$
Referentni podaci ostaju isti kad mijenjamo rez. Svi prostorni integrali u teoriji su po $\mathbb R^3$. Definicije $F,\bar F,C,E_f,d_f,\mathcal A,\mathcal S$ preuzimamo iz [izvoda (1)–(7)](../README.md). Ovdje su
$$
 \Delta E=E_F-E_{\bar F},\qquad H=E_C-E_F,\qquad
 B_I=\int_I w\int K,\quad P_{m,I}=\int_I w\int m,\quad I_R^I=B_I-P_{m,I}.
$$
$B_I$ je prirast B iz privitka, a pomoćni prag B iz definicije $C=\min(F,B)$ u izvodu koristi se samo unutar C. $H$ ovdje označava razliku entropija. Pišemo $g=|(u\cdot\nabla)u|$ i $m=\min(K_+,\nu\sqrt{Z_0/U_0}\,g^{3/2}/\sqrt Z)$.

### Redak koji povezuje §5 s (7)

Za $v_f=f'S_f/(b+f)$ i $d_f=D_{r,f}+D_{a,f}/4$ vrijedi
$$
 q_F-v_F-\tfrac34D_{a,F}
 =E_F'+d_F
 =\int K+(\Delta E)'
 =\frac{\mathcal A+\nu^2\mathcal S'}{w}-H'.                \tag{A}
$$
Prva jednakost je entropijska bilanca. Druga slijedi iz $\int K=E_{\bar F}'+d_F$. Zadnja je upravo $\mathcal A=w(E_C'+d_F)-\nu^2\mathcal S'$ iz (5). Na nosaču $dw$ je $Z=M$ pa je $\Delta E=0$, ali H ondje općenito ostaje. Integracijom dobivamo
$$
 \begin{aligned}
 L_I&=\int_I w(q_F-v_F-\tfrac34D_{a,F})\\
 &= B_I+\underbrace{w(T)\Delta E(T)-w(t_0)\Delta E(t_0)}_{[w\Delta E]_I}\\
 &= I_R^I+P_{m,I}+[w\Delta E]_I\\
 &=\int_I\mathcal A+\nu^2[\mathcal S]_I-\mathcal B_I(H),\\
 J_F^I&=L_I-\int_I w(\ell_F+m_F).
 \end{aligned}                                                    \tag{B}
$$
$m_F$ je plaćena srednja kontrakcija, a m prostorno odsijecanje K. Izraz $L_I$ već sadrži rub §5. Dodati ga i na posljednjem retku za $L_I$ bilo bi dvostruko brojanje. Pri rješavanju za $I_R^I$ isti rub dolazi s **minusom**. Nije isto što i $\nu^2[\mathcal S]_I$.

Točan intervalni oblik (6), sa svim krajevima, jest
$$
 \begin{aligned}
 I_R^I={}&\int_I\mathcal A+\nu^2\mathcal S(T)-\nu^2\mathcal S(t_0)
       -w(T)H(T)+w(t_0)H(t_0)+\int_I H\,dw\\
       &-P_{m,I}-w(T)\Delta E(T)+w(t_0)\Delta E(t_0).
 \end{aligned}                                                    \tag{C}
$$
Za $t_0=0$ ostaje $H(0)=E_C(0)-E_F(0)$. Kod drugog proizvoljnog početka ne smije se ponovno računati ni rekord ni početna energija.

### Koji je cilj

Neka je $T_*$ fiksni konačni horizont, $0\le T<T_*$ proizvoljan glatki rez. Pišemo $\Lambda(T)=\log W(T)$. Traži se **gornja** ograda
$$
 I_R^{[0,T]}\le C_{\mathrm{data},T_*}\nu^2[1+\Lambda(T)].
$$
Izvorno je dovoljan jedan neograničen podniz rekordnih završetaka na svakoj hipotetskoj grani s $X\to\infty$. Za prijenos na izvorni $J_F$ na svim rezovima jači cilj glasi
$$
 I_R^{[0,T]}+w(T)\Delta E(T)
 \le C_{\mathrm{data},T_*}\nu^2[1+\Lambda(T)].
$$
Za fiksan početak $t_0$ upotrebljava se $I_R^I+[w\Delta E]_I$ uz poznatu početnu bilancu. Nema pretpostavke o gornjoj ogradi prirasta proporcionalnoj samo $\Lambda(T)-\Lambda(t_0)$. Konstanta smije ovisiti o početnom polju, viskoznosti, fiksnim razinama, odabranim parametrima procjene i horizontu. Ne smije se prilagoditi rezu, broju povrataka, budućem rekordu ili nepoznatoj normi do sloma. Za $t_0=0$ vrijedi
$$
 \left|J_F-I_R-P_m-w(T)\Delta E(T)\right|
 \le 2\sqrt{A_w\mathcal P_F}+C_w,\qquad
 \mathcal P_F=E_F(0)+I_R+P_m+w(T)\Delta E(T)
$$
po [ranijem auditu](../../CORE_GENESIS_SIGNED_EXCESS_12_5.md). Na općem intervalu dovoljno je pod korijenom koristiti $A_{w,I}\int_I w d_F$, gdje je $\int_I w d_F=L_I-\mathcal B_I(E_F)\le L_I+w(t_0)E_F(t_0)$. Uz plaćene maske i konačan $P_m$ greška je najviše reda $\nu^2\sqrt{1+\Lambda}$ ako vrijedi jači cilj. Na rekordima se dva cilja poklapaju. [Jača nužna divergencija](../../record_price/SIGNED.md) tada dopušta bilo koji konačan vodeći koeficijent. Samo s prvotnom donjom ogradom potreban je strogo manji koeficijent.

I na rezu izvan rekorda postoji donja provjera bez ikakve buduće kompenzacije. Iz (A) slijedi
$$
 I_R^{[0,T]}=\mathcal B_{[0,T]}(E_{\bar F})-E_{\bar F}(0)
              +\int_0^T w d_F-P_m(T)
 \ \ge\ \int_0^T w d_F-E_{\bar F}(0)-P_m(T).
$$
Na hipotetskoj grani neograničenih rekorda već plaćena disipacija na rastućim rekordima do T, prema [rekordnom teoremu](../../record_price/README.md) i integraciji s w, podijeljena s $\nu^2\log W(T)$ teži u beskonačnost. Dakle i sam $I_R/(\nu^2\log W)$ uvjetno divergira duž takve grane, uključujući prekide između rekorda. Univerzalna gornja ograda isključila bi tu granu. To nije dokaz njezina postojanja niti protuprimjer gornjoj ogradi.

## NEMESIS · Isti početak, promjenjiv kraj

§5 koristi egzaktni planarno periodički tok na trodimenzionalnom torusu,
$$
 u=e^{-2\nu t}(\sin x\cos y,-\cos x\sin y,0),
 \quad \nu=0{,}11,\quad b=0{,}03,\quad c_1=0{,}045,\quad c_2=0{,}035 .
$$
Prostorne sredine daju $U=Z/2$, $Z=e^{-4\nu t}$, $Z_0=1$, $X=W=w=1$. Prag F pada, $\bar F$ raste. Nema ni rasta Z ni povrata na rekord. $T=0{,}45$ je posljednji dostupni rez. Mreže $96^2,192^2,384^2$ su ekvidistantne prostorne kvadrature istog polja na dva periodička smjera uz pomake 0,37 i 0,19 koraka. Treći smjer je konstantan. Brojevi vremena su 201, 241 i 321.

[Izvorni kod](../periodic_check.py) računa lijevo puni tenzor, desno $L\sigma$ i sloj te razliku entropija, bez oduzimanja plaćenih maski. Ovdje L unutar gustoće označava logaritam iznad $\bar F$. U tablici je apsolutna razlika $|\epsilon|$ za $\epsilon=L_I-(B_I+[w\Delta E]_I)$. Ako se izbaci samo završni rub iz desne strane, $\epsilon_{\rm bez}-\epsilon=+w(T)\Delta E(T)$. Ovdje je početni rub nula.

| Mreža | $L_I$ | Desno s rubom | $\epsilon$ | $\epsilon_{\rm bez}$ | Promjena |
|---|---:|---:|---:|---:|---:|
| 96² | −0,014320665235 | −0,014444498883 | +1,23833648·10⁻⁴ | +0,020533768173 | +0,020409934525 |
| 192² | −0,014320683410 | −0,014335908057 | +1,52246463·10⁻⁵ | +0,020425092773 | +0,020409868127 |
| 384² | −0,014321012549 | −0,014322562673 | +1,55012432·10⁻⁶ | +0,020411429852 | +0,020409879727 |

### Što je naknadno izmjereno

Objavljena tablica ne daje $P_m$, $q_C$, $v_C$, $d_C-d_F$, H, $\mathcal S$ ili potpisanu stopu $\mathcal A$. Iz srednje vrijednosti K ne može se vratiti $\int m$. [Novi račun](prefixes.py) stoga primjenjuje odsijecanje **u svakoj prostornoj točki prije usrednjavanja** i zasebno računa (5). Ovaj primjer nema zadanu brojčanu vrijednost $\kappa$ iz procjene na $\mathbb R^3$. Spremamo konstantni dio i koeficijent uz $\kappa$, bez nagađanja konstante.

Na cijelom intervalu vrijedi $C=2c_1+c_2 Z^{-1/4}<F$, $C'>0$, $q_C=0$ po nestlačivosti, $\xi=0$ i
$$
 \mathcal A_0=q_C-\tfrac34D_{a,C}-v_C-(d_C-d_F)\le0,\qquad
 \mathcal A=\mathcal A_0-\nu^2\mathcal S'\le0.
$$
To slijedi jer $\mathcal S'=4\nu\kappa\theta\ge0$. Na početnom kontaktu derivacija se shvaća zdesna. $\mathcal O_1$ je prazan već zbog $y\le1$ i $\Pi=0$. Stoga je potpisani integral iz (7) ovdje $\int_I\mathcal A=-\int_I\mathcal A_-$, a njegov član s $\kappa$ točno se poništava s $+\nu^2[\mathcal S]_I$ iz (C). Ovo je periodički analog. Izračunate sredine ne mjere ponašanje neograničene putanje na $\mathbb R^3$.

| Mreža | $B_I$ | $P_{m,I}$ | $I_R^I$ | $I_R^I+[w\Delta E]_I$ | $\int_I\mathcal A_0$ |
|---|---:|---:|---:|---:|---:|
| 96² | −0,0348544334 | 0,0058442850 | −0,0406987185 | −0,0202887839 | −0,0564870182 |
| 192² | −0,0347457762 | 0,0058515657 | −0,0405973419 | −0,0201874738 | −0,0563794550 |
| 384² | −0,0347324424 | 0,0058520753 | −0,0405845177 | −0,0201746380 | −0,0563655210 |

Na 384² i kraju zapisa $\int_I\mathcal A=-0{,}0563655210-0{,}00116360845\,\kappa$. Ostatak s desne strane (7) bez konstante je $-0{,}1102610565-0{,}00116360845\,\kappa$. U (C) se vraća $H(0)=0{,}0900875530$, dodaje se $0{,}00116360845\,\kappa$ i oduzima $\Delta E(T)=0{,}0204098797$. Dobiva se $-0{,}0405833832$, s vlastitim potpisanim defektom $-1{,}13451\cdot10^{-6}$ u odnosu na izravan integral $I_R$. Ovo je zasebna provjera od defekta §5.

![Potpisani doprinosi i reziduali](cuts.png)

### Kretanje maksimuma i zajedničke vremenske točke

Na sve tri mreže maksimumi $I_R$, $I_R+[w\Delta E]_I$ i $\int_I\mathcal A$ među uzorcima iznose **0 pri T = 0**. Ako se promatra ostatak (7) bez početne konstante, njegov je najveći iznos $-H(0)$ pri istom T, na 384² približno $-0{,}0900875530$. Najveći uzorkovani rub na 384² je $+0{,}0204098797$ pri 0,45. To su različite veličine. Najveći $|\epsilon|$ na izvornim uzorcima 384² je $3{,}57665\cdot10^{-6}$ pri $T=0{,}061875$. Vrh kvadraturne pogreške ne označava vrh cilja.

Za svako T koristi se Simpson samo do tog vremena. Prvi interval je trapez, za neparan broj intervala koristi se završna korekcija SciPyja. Nema interpolacije iz budućeg čvora. [Usporedba](common.csv) sadrži 41 zajedničko vrijeme $T_j=0{,}01125j$. Najveći raspon triju mreža za $I_R$ je $1{,}32197\cdot10^{-4}$, a za cijeli rub $5{,}64071\cdot10^{-7}$. Najveće razlike 192² prema 384² su $1{,}50946\cdot10^{-5}$ i $2{,}97803\cdot10^{-8}$. Tu se razlikuju i vremenski koraci.

Uz izvornih 763 presjeka dodatno su uzeta po 129 vremena u prvom i posljednjem zajedničkom intervalu svake mreže. Za kasni dio zadržan je cijeli dotadašnji zapis od nule. Na prvom pozitivnom gustom rezu $T=0{,}000087890625$ mreža 384² daje $I_R=-1{,}02188\cdot10^{-5}$. S gušćim završetkom dobiva se $I_R(0{,}45)=-0{,}0405846232$. Usporedba kvadratura sama ne certificira supremum. Sljedeći dokaz za kontinuirano polje ne ovisi o vremenskoj mreži.

### Predznak između uzoraka za ovaj egzaktni primjer

Ovdje je moguć i dokaz maksimuma na kontinuumu. Na cijelom intervalu $0{,}82<Z\le1$, $0{,}159<F<0{,}174$, $\bar F<0{,}178$. Druga sastavnica $f_2$ od F raste sa Z i manja je od $0{,}084$. Stoga
$$
 0<-F'/\nu=4Zc_1+(5Z/(1+Z)-1)f_2<0{,}306 .
$$
Za prostorne sredine [provjera racionalnim ogradama](sign_bound.py) daje istodobno za svaki t
$$
 D_{a,F}/(\nu Z)>0{,}75,\qquad S_F/Z<0{,}327 .
$$

Evo načina provjere. Po simetriji su $s=\sin^2\alpha$, $r=\sin^2\beta$ za nezavisne uniformne kutove na $[0,\pi/2]$. Tada je $g=Zg_0$, $g_0=\sqrt{s+r}/2$, $g_0^2|\nabla e|^2=1-2sr/(s+r)=V$. Prvi prosjek je prosjek $V l_F/g_0$, a drugi je prosjek $(g_0-F/Z)_+$. Na svakoj od $64^2$ jednakih kutnih ćelija gornji desni kut daje gornju ogradu $g_+$ za $g_0$ i donju $V_-$ za V, jer je $sr/(s+r)$ rastući u oba argumenta. Donji lijevi daje $g_-$. Uzmimo
$$
 a_l=0{,}82g_-+0{,}03,\qquad u_l=\max(0,(a_l-0{,}204)/(a_l+0{,}204)).
$$
Tada je $l_F\ge 2(u_l+u_l^3/3)$ iz reda za artanh. Prosjek $2V_-(u_l+u_l^3/3)/g_+$ zaokružen prema dolje daje barem $154821476239/204800000000$. Prosjek $(g_+-0{,}159)_+$ zaokružen prema gore daje najviše $26709418373/81920000000$. Skripta ograđuje $\pi$ Machinovom formulom, sinus izmjeničnim redom, a korijen cjelobrojnim korjenovanjem. U nejednakostima nema floating-point izračuna. Ove ćelije služe za ograde dvaju prosjeka u kontinuumu i odvojene su od pomaknutih mreža §5.

Za cijelo polje $q_f=0$ jer je $l_f\sigma$ prostorna transportna derivacija entropijske gustoće za svaki f. Odatle
$$
 \frac{L_{[0,T]}'}{\nu Z}\le \frac{306}{189}\,0{,}327-\tfrac34\,0{,}75<0.
$$
Budući da je $\partial_tg=-4\nu g$, testiranjem pri zamrznutom pragu f dobivamo $D_{r,f}+D_{a,f}=4\nu\int g\,l_f$. Zato je uz $d=\log((b+\bar F)/(b+F))$
$$
 \begin{aligned}
 \int K&=4\nu\int g(l_F-l_{\bar F})-\tfrac34D_{a,F}-v_{\bar F}\\
 &\le4\nu d\int g-\tfrac34D_{a,F}
 \le\nu Z(2\cdot19/189-\tfrac34\,0{,}75)<0 .
 \end{aligned}
$$
Koristili smo $d\le(\bar F-F)/(b+F)\le19/189$ i $\int g\le(\int g^2)^{1/2}=Z/2$. Oduzimanje nenegativne sredine m čuva obje stroge nejednakosti. Prema (B) **i $I_R$ i $I_R+w\Delta E$ strogo padaju**, pa je njihov supremum na cijelom zatvorenom intervalu 0 u početku. Na $0<T\le0{,}45$ isti supremum nije dosegnut. Ostatak (7) bez konstante je u ovom primjeru $I_R+w\Delta E-H(0)-\nu^2\mathcal S(T)$ i također strogo pada. Dokaz vrijedi za egzaktni periodički primjer, bez tvrdnje o supremumu pogreške kvadrature ili o drugim putanjama.

## GENESIS · Što se može ukloniti prije povratka

Prvi nedopušteni redak pri preranoj primjeni (7) bio bi
$$
 \mathcal S(T)=0,\qquad w(T)\Delta E(T)=0 .
$$
Oba nestaju na kontaktu $Z=M$. Izvan kontakta gubitak je $+\nu^2\mathcal S(T)$, dok $-w(T)\Delta E(T)$ pomaže za $I_R$ i poništava se pri prijenosu na $J_F$. Općenito, za $\Pi$ iz (7) vrijedi na svakom I
$$
 \begin{aligned}
 I_R^I+[w\Delta E]_I +\mathcal B_I(H)+P_{m,I}
 ={}&\int_I\Pi+\int_{I\cap\mathcal O_1}(\mathcal A_+-\Pi)
       -\int_I\mathcal A_-+\nu^2[\mathcal S]_I .
 \end{aligned}
$$
Ovo je jednakost, s $\int_I\Pi\le K_3 Z_0[U(t_0)-U(T)]/(2\nu^2)$. Sama gruba procjena $\mathcal S(T)\lesssim 1+\log X(T)$ nije dovoljna. Za fiksan X i $v\ge X^{1/2}$ veličina $\theta(v,X)$ je čak odozdo ograničena pozitivnom konstantom za velike X. Kad je $y\le X^{1/2}$, formula za pohranu zato dopušta red $\log X$. To nije dokaz da 3DNS mora posjetiti takvo stanje.

### Izdvajanje samo još nenadoknađenog pada

Sljedeća konstrukcija koristi samo $[t_0,T]$. Pri promjeni T skup se iznova računa na dostupnom prefiksu. Za $s\in I$ definirajmo
$$
 Y_T(s)=\max_{s\le v\le T} y(v),\quad Y_*=Y_T(t_0),\quad
 D_T=\{s\in I:y(s)=Y_T(s),\ y'(s)<0\}.
$$
To je dio pada čije razine do reza više nisu dosegnute. Pravilo za tekući maksimum u obrnutom vremenu daje $Y_T'=1_{D_T}y'$ gotovo svuda. Na $D_T$ gotovo svuda vrijedi $X(s)=X(T)$ jer je posljednji maksimum na I već dosegnut. Za svaki nenegativan mjerljiv f stoga
$$
 \int_{D_T} f(y)\,|d\log y|
   =\int_{y(T)}^{Y_*} f(v)\frac{dv}{v}.
$$
Nema faktora za broj prolazaka istom razinom. Posebno
$$
 [\mathcal S]_I=\int_{D_T}\mathcal S'\,ds
       +\underbrace{\mathcal S(Y_*,X(T))-\mathcal S(y(t_0),X(t_0))}_{b_I\le0}.
$$
Ako je između krajeva dosegnut tekući rekord, prvi član u razlici $b_I$ je nula. Inače se X ne mijenja i $Y_*\ge y(t_0)$. Za $t_0=0$ je $b_I=0$.

Uvedimo $\mathcal G=\nu^2\dot\tau Q-w\rho S_C$ uz $\dot\tau=Z^2/\nu^3$ i Q iz (2). Na $D_T$ je
$$
 \mathcal A+\nu^2\mathcal S'
 =\mathcal G+w\xi S_C|(\log y)'|.
$$
Zato je točan izraz na desnoj strani nakon uključivanja oba kraja
$$
 \int_{I\setminus D_T}\mathcal A+\int_{D_T}\mathcal G
   +\underbrace{\int_{D_T}w\xi S_C|d\log y|}_{J_\xi}
   +\nu^2 b_I .
$$
Ovdje se $\mathcal S(T)$ više ne dodaje. Iz §3 izvoda (4) slijedi $w\xi S_C/\nu^2\lesssim w y/X^{1/5}$ na $y<X^{1/5}$, a izvan tog skupa je $\xi=0$. Stoga je $0\le J_\xi\lesssim\nu^2 w(T)$, neovisno o dubini i broju padova. Time je pomak donjeg praga na tom dijelu plaćen već do T.

### Koji dio izvora ostaje na posljednjem padu

Zadržimo izvor i reakciju u Q iz (2). Definirajmo
$$
 \Psi_D=\Phi-\Phi_- -\frac{w\rho S_C}{\nu^2\dot\tau},\qquad
 \mathcal V_T=D_T\cap\{y^2>WX^{1/5},\ y\Psi_D>1\}
 \cap\left(\{a<a_0\}\ \cup\
       \{y>X^{1/5},\ a_0\le a<(1+\log y)^2\}\right).
$$
Ovdje su $a=\nu^4\|\Delta u\|_2^2/Z^3$, $p_*=\nu^3\langle\Delta u,G\rangle/Z^3$ i $a_0$ kao u [izvodu (4)–(7)](../README.md). U $\Psi_D$ nema korekcije $2\beta(p_*-a)$ jer je na $D_T$ upravo uklonjena. Ne smije se samo prenijeti stari kriterij $\mathcal O_1$.

Vrijedi $\int_{D_T\setminus\mathcal V_T}\mathcal G_+\lesssim\nu^2$ iz sljedećih ocjena.

1. Ako je $y\Psi_D\le1$, onda $\mathcal G\le\nu^2\dot\tau/y$. Za $a<a_0$ isto do konstante vrijedi kad $y^2\le WX^{1/5}$ po (4) i ograničenosti $y\theta$ u tom području. Trošak daje $\int_I\nu^2\dot\tau/y=Z_0[U(t_0)-U(T)]/(2\nu^2)$.
2. Ako je $a\ge a_0$, onda $p_*\le a/2$ i $|d\log y|=2(a-p_*)\dot\tau\,ds\ge a\dot\tau\,ds$. Na $y\le X^{1/5}$ po (4) je $\mathcal G_+\,ds/\nu^2\lesssim \theta|d\log y|\le w(y/X^{1/5})|d\log y|$. Ponovno se integrira svaka razina najviše jednom.
3. Na $y>X^{1/5}$, $a\ge\max(a_0,(1+\log y)^2)$ uzimamo logaritamsku ocjenu prije pojednostavljenja u (4). Za fiksnu dimenzijski usklađenu konstantu c, jer $b+C\ge b$, dobivamo
$$
 \frac{\mathcal G_+\,ds}{\nu^2}
 \lesssim w\,\frac{\log(1+c\,y^3a)}{\sqrt a}\,|d\log y|
 \lesssim w\,|d\log y|.
$$
Posljednje koristi $\log y\le\sqrt a$ i omeđenost $\log(1+a)/\sqrt a$. Integral je najviše reda $w(T)\log X(T)\le1$. Ovdje je ključno što je riječ o nenadoknađenim razinama. Isti korak na svim silascima bez višestrukosti bio bi pogrešan.

Time dobivamo **za svaki rez** bez pretpostavke o budućem povratku
$$
 \begin{aligned}
 I_R^I+[w\Delta E]_I+\mathcal B_I(H)+P_{m,I}
 \ \le\ &C_{\rm data,T_*}\nu^2\\
 &+\int_{(I\setminus D_T)\cap\mathcal O_1}(\mathcal A_+-\Pi)
    -\int_{I\setminus D_T}\mathcal A_-\\
 &+\int_{\mathcal V_T}\mathcal G_+-\int_{D_T}\mathcal G_- .
 \end{aligned}                                                    \tag{D}
$$
Tu je $f_-=\max(-f,0)$. U (D) su sačuvani svi negativni dijelovi obiju stopa. Konstantu se za jednakost zamijeni s
$$
 \int_{I\setminus D_T}\Pi+\int_{D_T\setminus\mathcal V_T}\mathcal G_+
 +J_\xi+\nu^2 b_I.
$$
Pri početku 0 i rekordnom kraju $D_T$ je prazan do nul-skupa i (D) daje (7). Ni jedan korak ne zahtijeva povećanje fizičkog troška $3D_3/4$.

**Otvoreni dio.** Za jači cilj od nule ostaju dva posljednja retka u (D) zajedno s $-\mathcal B_I(H)-P_{m,I}$, a za sam $I_R$ još $-[w\Delta E]_I$. Njihov potreban red je odozgo $C_{\rm data,T_*}\nu^2(1+\log W(T))$. Nije dokazan. Na posljednjem padu član koji treba razumjeti dolazi iz $\mathcal G$ na $\mathcal V_T$, a na ostatku putanje i dalje postoji stari problem. U (2) je $\sigma-3N/4$ pod istim potpisanim integralom. U (3) se pri zamjeni pozitivnog primitiva njegovom ovojnicom gubi raspored po razinama, a pri $D(\lambda)\le\int_{g>\lambda}\sigma_+/(\nu^2\dot\tau)$ u (4) gubi se kompenzacija izvora i reakcije. U preostalom sektoru $a\sim1,\ y\sim X$ takva zamjena daje samo trošak reda $\nu^2\int\dot\tau=\nu^{-1}\int Z^2\,dt$. Kinetička jednakost ograničava $\int Z$, a ne taj trošak. Zasebna slabija ograda za svaki prefiks od nule slijedi iz [procjene preko monotonog praga](../../CORE_GENESIS_SIGNED_EXCESS_12_5.md)
$$
 I_R^{[0,T]}+w(T)\Delta E(T)
 \le C_{\rm data,T_*}\nu^2\left(1+\nu^{-3}\int_0^T Z^2\,dt\right).
$$
Za tu posljednju ocjenu može se izravno koristiti (5) i (6) na cijelom prefiksu. Pozitivni dio $\mathcal A$ omeđen je s $C\nu^2\dot\tau$ na $a<a_0$, a drugdje iščezava. Vrijedi $\mathcal S(T)\lesssim1+\log X(T)$ integriranjem $\theta\lesssim v^{3/2}$ za $0<v<1$ i $\theta\lesssim1$ iznad. Konačno $\log X(T)\lesssim\int_0^T\dot\tau$ po rastu na rekordima. Time je opravdana slabija ograda i kod prekida u padu.

## Zasebna provjera prostornog uvjeta

[Integracija po stvarnom rubu periodičke maske](../BOUNDARY_QUADRATURE_AUDIT.md) na novijem mainu zasebno daje uz Gauss 32/32 izravno −0,014320995247 i rub +0,020409881153. Ponovljeni defekt iznosi oko 2·10⁻¹⁶ u float64. To ne mijenja prijavljene pomaknute mreže. Dokaz predznaka iznad također ne omeđuje njihovu kvadraturnu pogrešku.

[Strogi 3D uvjet za N320/N352](../../combined_audit/README.md) ostaje otvoren. Izvorni prostorni test pri 0,03 nije prošao prag 5·10⁻⁷. Zajedničke kvadrature odvajaju razliku polja od osjetljivosti maski. [Pokus s Fourierovim repovima](../FROZEN_TAIL_PAIRING_PILOT.md) još nema certificiranu pogrešku odrezanog donora, projekcije, svih maski i aritmetike. Ovdje nije uveden novi razvoj tih polja ili promjena tolerancije.

## Podaci i ponavljanje

Iz mape ove bilješke, uz Python 3, NumPy, SciPy i Matplotlib

~~~bash
python ../periodic_check.py
python prefixes.py
python sign_bound.py
python check_cuts.py
python plot.py
~~~

Provjera check_cuts.py očitava oba CSV-a i provjerava 171 podinterval jedne skalarne komadno log-linearne povijesti s padovima, platoima i povratcima. Taj zasebni algebarski test provjerava formulu za $b_I$ i jednostruko brojanje razina. Nije dodatna fizička putanja.

Uz Node.js dodatna kontrola je `node ../periodic_boundary_tensor.mjs`. Izvorni privitak i puni put do revizije identificirani su u [provjeri privitka](../README.md#provjera-privitka). Skripte za presjeke ne trebaju vanjske ulazne datoteke.

U CSV-u je decimalna točka. Redove treba čitati po paru n i series. Zasebne kvadrature nisu jedna spojena putanja.

| Stupci | Značenje |
|---|---|
| n, series, i, T | Prostorna mreža po osi, izvorni niz native ili zgusnuti early odnosno late, indeks u korištenom prefiksu, vrijeme |
| Z, F, Fbar, C | Stanje i tri praga |
| initial_edge, terminal_edge, edge | Potpisani početni i završni rub §5 te njihov zbroj |
| int_K, lhs5, rhs5, residual5, abs5 | B, izravna strana §5, B s rubom, lijevo minus desno, apsolutni defekt |
| omitted5, change5, int_qF | Potpisani rezidual bez terminalnog ruba, promjena reziduala i vremenski integral pune kontrakcije |
| P_m, I_R, I_R_plus_edge | Integral odsječenog dijela, izravni integral viška i izraz za prijenos prije vraćanja plaćenog dijela |
| A_const_integral, A_kappa_integral | Konstantni dio i koeficijent uz κ u integralu potpisane stope (5) |
| nu2_S_per_kappa, storage_check, Pi_integral | Pozitivna pohrana po κ, defekt integracije njezine derivacije i vrijednost integrala Π |
| initial_gapCF, terminal_gapCF | H na početku i na kraju |
| remainder7_const, remainder7_kappa | Konstantni dio i koeficijent uz κ na desnoj strani (7) bez opće konstante, prije dodavanja rubova za rez izvan rekorda |
| rhs6, residual6 | Desna strana (C) s vraćenim rubovima, pa razlika izravnog viška i te rekonstrukcije |
| rate_direct, rate_K, rate_R | Trenutačne stope izravnog testa, gustoće K i viška nakon prostorne sredine |
