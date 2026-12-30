# Trošak svih povrataka i što ostaje otvoreno

**DOKAZANO** su sljedeće implikacije za svaku pojedinačnu glatku neforsiranu periodičku 3DNS putanju iz [DOKAZ.md](DOKAZ.md). **OTVORENO** ostaje zadovoljava li svaka putanja dostatnu ogradu iz odjeljka 5. Sve konstante u nastavku ovise samo o početnom podatku, ν, torusu i unaprijed zadanom filtru. Ne ovise o broju rekorda. Radimo u bezdimenzijskim koordinatama kocke stranice $2\pi$. $Z=\langle|\omega|^2\rangle/2$. Za nulti podatak nema rekorda. Za netrivijalno polje promatramo pozitivnu Z, jer bi doseg nule već dao glatki nastavak.

## 1. Što se može potrošiti beskonačno mnogo puta

Za bilo koji fiksni konačni Fourierov pojas B vrijedi

$$
E_B(b)-E_B(a)=\int_a^b(F_B-2\nu Z_B)\,dt,\quad
F_B=\langle u_B,N(u)\rangle.
$$

Integriranjem po dijelovima $|F_B|\le\|\nabla u_B\|_\infty\|u\|_2^2\le C_B\sqrt{2E(0)}\,2Z$ po Poincaréu. Stoga je na cijeloj povijesti $\int|F_B|\le C_B\sqrt{2E(0)}E(0)/\nu$. Isti argument s $Lu_B$ daje konačnu apsolutnu akciju proizvodnje enstrofije tog pojasa. Viskozna cijena fiksnog pojasa također je integrabilna. Na disjunktnim povratcima prethodno predana energija može se ponovno pojaviti samo kroz stvarni primljeni rad. Konačna varijacija dopušta beskonačno mnogo sve manjih događaja. Konstanta raste s gornjom frekvencijom.

## 2. Pomični spektralni rez iz energije

Neka je $\chi$ glatka, jednaka jedan na $[0,1]$, nula na $[2,\infty)$, s vrijednostima u $[0,1]$. Definiraj

$$
K=(Z/Z_0)^{2/5},\quad H_K=I-\chi(|\nabla|/K),\quad h=H_K u,\quad l=u-h.
$$

Ovo je analitički filtar, zaseban od fiksnih dijagnostičkih pojaseva. Brojanje modova i Cauchy daju

$$
\|\nabla l\|_\infty+\|\nabla (K\partial_K H_K)u\|_\infty
\le C_\chi K^{5/2}\sqrt{2E(0)}.
$$

Za $2K<1$ oba člana na lijevoj strani identično su nula. Ostatak slijedi iz $\sum_{0<|k|\le 2K}|k|^2\le C K^5$. Za solenoidalni v,

$$
P(v)=-\langle \partial_j v_i\,\partial_i v_m\,\partial_j v_m\rangle
$$

uz zbrajanje indeksa. Formula slijedi jednim integriranjem po dijelovima. Razlika dvaju kubika ima u svakom članu barem jedan niski gradijent, a preostala dva mogu se staviti u $L^2$. Isto vrijedi za derivaciju po rezu. Uz $K^{5/2}=Z/Z_0$ postoje konačni $a,b$ reda $C_\chi\sqrt{2E(0)}/Z_0$ takvi da

$$
|P(u)-P(h)|\le a Z^2,\qquad
|DP(h)[\dot K\,\partial_KH_Ku]|\le b Z|Y|.
$$

Druga procjena koristi $\dot K/K=2Y/(5Z)$ s pravim predznakom u identitetu. Postavi

$$
V=(P(h)-D)_+,\qquad \mathcal A=\{P(h)>D\},\qquad Y\le aZ^2+V .
$$

Ovdje je **D ukupna disipacija enstrofije**, uračunana jednom. Nema dodatnog odbitka $D_h$. Pozitivan visoki primitak $Y_H$ nije dovoljan za aktivaciju $\mathcal A$. Na njoj mora vrijediti i $\|h\|_{\dot H^{1/2}}>\nu/C$ jer Hölder i Soboljev daju $|P(h)|\le \|h\|_3\|\nabla h\|_6\|Lh\|_2\le C\|h\|_{\dot H^{1/2}}\|Lu\|_2^2$. Stoga trajno malen takav rep zatvara podklasu. Čak i kada sav fiksni niski rad zbrojimo u najgorem predznaku, njegova cijena za $\log Z$ je najviše $a\int Z$.

## 3. Cijena iz upute ZA_CODEX

Neka je $T_j$ prvi doseg $2^jZ_0$ i $R_j$ dio rasta prethodnog maksimuma između dovršenih rekorda. Za apsolutno kontinuiranu Z derivacija tekućeg maksimuma jednaka je Y gdje je Z na maksimumu i raste, a drugdje nula gotovo svuda. Zato je $\int_{R_j}Y/Z=\log 2=L_0$. Stavimo $e_j=2\nu\int_{R_j}Z$, $Q_j=\int_{R_j}V^2/Z^3$. Za općeniti $Y\le 2a_j Z^2+V$ s $a_j\ge0$,

$$
L_0\le a_j e_j/\nu+\sqrt{Q_j e_j/(2\nu)},\qquad
e_j\ge\frac{2\nu L_0^2}{Q_j+4a_j L_0},\qquad \sum e_j\le E(0).
$$

Za drugu nejednakost upotrijebi $\sqrt{Q_j m}\le L_0/2+Q_jm/(2L_0)$ uz $m=e_j/(2\nu)$. Time je potvrđena i slabija konstanta 8 iz upute. U našoj konstrukciji $a_j=a/2$. Na bilo kojem skupu s divergentnim zbrojem $1/[(j+1)\log(j+2)]$ dovoljna je zadana ograda na $Q_j$ reda $(j+1)\log(j+2)$. Nema pretpostavke da su vremena rasta povezana.

## 4. Jedan preostali potpisani integral iz pune dinamike

Računamo na **svim** vremenima do prvog dosega $T=T_n$, sa svim padovima i novim aktivacijama. Označimo

$$
X(T)=\int_0^T V^2/Z^3,\quad M_T=\int_0^T Z\le E(0)/(2\nu),\qquad
\mathcal U(T)=\int_0^T\frac{\mathbf{1}_{\mathcal A}}{Z^2}
\left\{DP(h)[H_K f]-2\nu\langle Lu,Lf\rangle\right\}dt.
$$

Ovo koristi stvarni $f=N(u)-\nu Lu$. S $R_K=DP(h)[\dot K\,\partial_K H_Ku]$ vrijedi gotovo svuda $V'=\mathbf{1}_{\mathcal A}(DP(h)[H_K f]-D'+R_K)$. Pravilo za pozitivni dio vrijedi i na nultoj razini. Indikator se ne derivira. Iz $V^2\le VY+aVZ^2$ i integriranja po dijelovima slijedi

$$
2X\le \mathcal U(T)+\int_0^T\mathbf{1}_{\mathcal A}\frac{R_K}{Z^2}dt
+\frac{V(0)}{Z_0^2}-\frac{V(T)}{Z(T)^2}
+2a\sqrt{M_T X}.
$$

Oba ruba su bitna. Budući da je $Z(T)\ge Z_0$,

$$
\int_0^T|Y|/Z=2\int_0^T Y_+/Z-\log(Z(T)/Z_0)
\le 2aM_T+2\sqrt{M_T X}.
$$

Tako se puni rad pomaka reza može ograničiti neovisno o broju obrata. Youngova nejednakost za $2(a+b)\sqrt{M_T X}$ daje

$$
X(T)+V(T)/Z(T)^2\le \mathcal U(T)+C_0,\quad
C_0=V(0)/Z_0^2+[2ab+(a+b)^2]E(0)/(2\nu).
$$

U tom koraku isti $M_T$ ulazi kao jedan faktor u ukupnu konstantu. Nije uvedena nova rezerva disipacije. $X$ služi za dokaz implikacije, ne pretpostavljamo da je konačan na otvorenom završnom repu.

**Što točno sadrži integrand.** Sa zamrznutim K samo u ovoj kontrakciji, $H_K f=N(h)-\nu Lh+g$, $g=H_KN(u)-N(h)$. U g su sve mješovite interakcije, razlika projiciranih tlakova i učinak filtriranja. Uz $w=\operatorname{curl}h$, $M_h=\nabla h$ i $p_h=R_iR_j(h_i h_j)$ imamo

$$
DP(h)[H_K f]=\|M_h w\|_2^2
-\langle w,(\nabla^2 p_h)w\rangle
+DP(h)[-\nu Lh]+DP(h)[g].
$$

Za bilo koji v, $DP(h)[v]=\langle Lv,N(h)\rangle+\langle Lh,DN(h)[v]\rangle$. Dokaz formule koristi materijalnu derivaciju po h. Vrijedi $D_t w=M_h w+\nu\Delta w+\operatorname{curl}g$ i $D_t M_h=-M_h^2-\nabla^2p_h+\nu\Delta M_h+\nabla g$. Dva člana s $M_h^2$ se ponište. Izotropni dio tlaka je $-\langle |w|^2\Delta p_h\rangle/3$, a anizotropni je ostatak. U $\mathcal U$ ostaje i puni $-D'$. Tlak, mješoviti prijenos i viskoznost ulaze kroz jednu derivaciju. Ponovno dodavanje Hessiana nakon računanja preko $DN$ bilo bi dvostruko knjiženje.

## 5. Stroži test za neograničen niz rekorda

Za proizvoljne strogo rastuće indekse $n_i$, označi $d_i=(n_{i+1}-n_i)\log 2$, $m_i=\int_{T_{n_i}}^{T_{n_{i+1}}} Z$. Integriraj $Y/Z$ na **cijelom** bloku. Cauchy daje $d_i\le a m_i+\sqrt{m_i X(T_{n_{i+1}})}$. Koristeći istu Youngovu procjenu kao gore nužno je

$$
\sum_i \frac{d_i^2}{2a d_i+C_0+\mathcal U(T_{n_{i+1}})}
\le\sum_i m_i\le E(0)/(2\nu).
$$

Svaki nazivnik je pozitivan na dovršenom bloku. Kumulativni X je samo gornja ograda u nazivniku. S lijeve strane svaki član traži vlastitu disjunktnu količinu $m_i$. Ne zbrajamo ovu cijenu s onom iz odjeljka 3.

**UVJETNO.** Dovoljna je bilo koja gornja ograda koja prisili divergenciju lijeve strane. Primjerice, za $n_i=2^i$ dovoljna je

$$
\mathcal U(T_n)\le C\, n^2\log(2+n)\log\log(e^e+n)
$$

na tim indeksima, ili na njihovom podskupu za koji divergira odgovarajući zbroj $1/[(i+1)\log(i+2)]$. Naime član je tada odozdo reda barem $1/[(i+1)\log(i+2)]$. Već ograda $O(n^2)$ na proizvoljnom neograničenom podnizu bila bi dovoljna odabirom geometrijski razmaknutog podniza. U oba slučaja izostanak beskonačnih rekorda daje nastavak preko standardnog $H^1$ kriterija.

**OTVORENO.** Za sva 3D smicanja, Taylor–Green i fazne obitelji izvan dokazanih podklasa nema ovdje jednolike gornje procjene $\mathcal U$ traženog tipa. Pozitivnost ili promjena znaka jednog pojasa ne kontrolira zajednički rad $DP(h)[g]$, hessijanski tlak i promjenu D na aktivnom skupu. Ograda za pomak reza i isključenje niskih faktora ne rješavaju sami tu preostalu nejednakost. Numerička maska jezgre i fiksni rezovi iz pokusa nisu mjerenje ovog adaptivnog integrala na singularnom repu. Globalna regularnost općeg 3D slučaja ostaje otvorena.
