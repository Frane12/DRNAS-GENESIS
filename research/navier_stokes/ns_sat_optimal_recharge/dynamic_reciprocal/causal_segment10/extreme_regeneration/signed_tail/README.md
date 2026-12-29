# Potpisani izvor na razinama akceleracije i proširena ocjena pri padu Z

[Zajednička kompenzacija na istim razinama i dva periodička povratka](net/README.md) · [Glavni presjeci](net/principal.csv) · [Kontrole](net/events.csv)

[Presjeci do proizvoljnog T, potpisani reziduali §5 i nenadoknađeni dio pada](cuts/README.md) · [CSV](cuts/prefixes.csv) · [Graf](cuts/cuts.png)

[Audit praga 12/5](../CORE_GENESIS_SIGNED_EXCESS_12_5.md) · [Teleskop 778635c3, (4)–(9)](../combined_audit/ANALYSIS.md) · [Provjera privitka](#provjera-privitka)

**Rezultat.** U dovoljnoj potpisanoj gornjoj procjeni na rekordnim završecima može se izostaviti i područje
$$
 y^2\le W X^{1/5},\qquad y=Z/Z_0,\quad W=1+\log X .
$$
Stari izravni uvjet za duboke padove bio je $y^5\le W X^{2/5}$. Granica u y sada raste kao $W^{1/2}X^{1/10}$ umjesto $W^{1/5}X^{2/25}$. Zadržavamo i ostala isključenja iz (9). Mijenja se pomoćna potpisana stopa, a ciljni integral ostaje isti. **Red $\log W$ nije dokazan.** Ispod je točan ostatak s oba predznaka.

Radimo na jednoj glatkoj putanji punog neforsiranog 3DNS na $\mathbb R^3$, na svim kompaktnim prefiksima do konačnog T, uz pretpostavke [rekordnog teorema](../record_price/README.md). Fizička rezerva $3D_3/4$ ostaje netaknuta. Sve implicitne konstante ovise najviše o fiksnim podacima, viskoznosti, pragovima i T. Nema izbora buduće rekordne razine.

## 1. Isti cilj, dodatni donji prag

Neka $U=\|u\|_2^2$, $Z=\|\nabla u\|_2^2$, $U'=-2\nu Z$, $M=\max_{s\le t}Z(s)$, $X=M/Z_0$, $w=1/W$, $r=U_0/U$, $G=(u\cdot\nabla)u$, $g=|G|$, $e=G/g$ na $g>0$. Na netrivijalnoj grani s budućim rekordima su $U,Z>0$. Pišimo
$$
 F=f_1+f_2=c_1X^{2/5}(1+y)+c_2(1+y)^{5/4}r^{1/4},\qquad
 \bar F=F|_{y\mapsto X}.
$$
Koristimo upravo K iz [§2 audita](../CORE_GENESIS_SIGNED_EXCESS_12_5.md), $m=\min(K_+,\nu\sqrt{Z_0/U_0}\,g^{3/2}/\sqrt Z)$ i
$$
 I_R(t)=\int_0^t w\int(K-m),\qquad P_m(t)=\int_0^t w\int m .
$$
Prostorne integracije su po $\mathbb R^3$. Oznake za pomoćni prag f su
$$
 S_f=\int(g-f)_+,\quad l_f=\left[\log\frac{g+b}{f+b}\right]_+,\quad
 E_f=\int_f^\infty \frac{S_\lambda}{b+\lambda}\,d\lambda,\quad
 N=\nu g|\nabla e|^2,\quad d_f=D_{r,f}+D_{a,f}/4 ,
$$
$$
 D_{r,f}=\nu\int_{g>f}\frac{|\nabla g|^2}{g+b},\quad D_{a,f}=\int l_fN,
 \qquad \mathcal B(H)=w(t)H(t)-\int_0^t H\,dw .
$$
Za $\mathcal P_F=\mathcal B(E_F)+\int_0^t w d_F$ prethodna bilanca daje
$$
 I_R=\mathcal P_F-E_F(0)-P_m-w(t)(E_F-E_{\bar F})(t).                 \tag{1}
$$
Naime $\int K=E_{\bar F}'+d_F$, a $E_F-E_{\bar F}=0$ na nosaču $dw$ i na početku. Zadržava se $0\le P_m\lesssim \nu\sqrt{Z_0/U_0}\,U_0/(2\nu)$ i cijeli negativni dio K.

Odaberimo
$$
 C=\min(F,B),\qquad B=c_1X^{2/5}(1+X^{1/5})+c_2r^{1/4}.
$$
Za razliku od donjeg praga $C_0=c_1X^{2/5}+c_2r^{1/4}$ iz (4) starog teleskopa, ovaj C može padati. Vrijedi $C_0\le C\le F$ i
$$
 b+C\ge c_1 X^{2/5}(1+\min(y,X^{1/5})).
$$
Pišimo $C'/(b+C)=\rho+\xi(\log y)'$. Na grani $F<B$ imamo
$$
 \xi=\frac{y(f_1+5f_2/4)}{(1+y)(b+F)},\qquad
 \rho=\frac{(2/5)f_1(\log X)'+f_2\nu Z/(2U)}{b+F}.
$$
Na drugoj grani $\xi=0$, $\rho=B'/(b+B)$. Obje formule daju $\rho\ge0$. Na skupu jednakosti derivacije dvaju pragova jednake su gotovo svuda. Kad je $\xi>0$, nužno je $y<X^{1/5}$, pa i $Z<M$. U protivnom je prvi dio F barem prvi dio B, a drugi strogo veći.

## 2. Prostorni predznak sačuvan do integracije po razinama

Stavimo $A=\nabla u$ i
$$
 \sigma=-e\cdot[(\nabla^2 p)u+A\nabla p+AG+
                  2\nu\textstyle\sum_k(\partial_k A)\partial_k u],
 \qquad q_C=\int l_C\sigma .
$$
Prvo se cijeli tenzor integrira po dijelovima. Nikakva se maska ne diferencira. Uvedimo
$$
 \dot\tau=Z^2/\nu^3,\quad a=\nu^4\|\Delta u\|_2^2/Z^3,\quad
 p_*=\nu^3\langle\Delta u,G\rangle/Z^3,\qquad
 (\log y)'=2\dot\tau(p_*-a).
$$
Za gotovo svaku $\lambda>C$ neka je
$$
 \nu^2\dot\tau\,D(\lambda)
 =\int_{g>\lambda}(\sigma-3N/4)
 -1_{\lambda<F}\left(\frac14\int_{g>\lambda}N+
             \nu\int_{g=\lambda}|\nabla g|\,d\mathcal H^2\right).
$$
Na donjim razinama to je upravo parcijalna vremenska derivacija $S_\lambda$ pri fiksnoj razini, podijeljena s $\nu^2\dot\tau$. Na svim razinama koarea i Fubini daju
$$
 Q=\frac{w}{\nu^2\dot\tau}
     [q_C-3D_{a,C}/4-(d_C-d_F)]
   =w\int_C^\infty\frac{D(\lambda)}{b+\lambda}\,d\lambda .           \tag{2}
$$
Izraz se odnosi na isti trenutak. Ne uzimamo apsolutnu vrijednost izvora u (2).

Za gornju ocjenu pozitivnog dijela koristimo dva podatka o **potpisanom** primitivu
$$
 H(s)=\int_C^{C+s}D(\lambda)\,d\lambda,\quad
 m_0=\sup_{s>0}\frac{H(s)_+}{s},\quad h_0=\sup_{s>0}H(s)_+ .
$$
S obzirom na $H(0)=0$ i konačno prostorno ograničenje g na glatkom presjeku, integracija po dijelovima daje
$$
 Q=w\int_0^\infty\frac{H(s)}{(b+C+s)^2}\,ds
 \le \Phi:=w m_0\log\left(1+\frac{h_0}{(b+C)m_0}\right).           \tag{3}
$$
Za $m_0=0$ desna strana je nula. Inače se integrira $\min(m_0s,h_0)$ s prijelomom kod $s=h_0/m_0$. Zadržimo i cijeli negativni dio primitiva
$$
 \Phi_- = w\int_0^\infty \frac{\max(-H(s),0)}{(b+C+s)^2}\,ds,\qquad
 Q\le\Phi-\Phi_- .
$$
Zaista, ista ograda s minimumom vrijedi za $H_+$ pa se $\Phi_-$ oduzima točno jednom. Tako se negativni rad na nižim razinama uračunava prije određivanja može li viša razina ostaviti pozitivan saldo. $D,m_0,Q,\Phi$ su bezdimenzijski, a $h_0$ ima jedinicu akceleracije.

## 3. Kolika korekcija pokriva pad praga

Definirajmo
$$
 R_0(y,X)=\sqrt{\frac{y^3}{X^{2/5}(1+\min(y,X^{1/5}))}},\qquad
 \theta(y,X)=w\log(1+R_0(y,X)).
$$
Potrebne su dvije ograde
$$
 0\le w\xi S_C/\nu^2\le K_1\theta\,1_{Z<M},\qquad
 \Phi\le K_2\theta\max(1,a).                                      \tag{4}
$$
Prva slijedi iz $S_C\le\int g^{3/2}/\sqrt C\lesssim Z^{3/2}/\sqrt C$ i $\xi\le5/4$. Na nosaču $\xi$ imamo $R_0\le y/X^{1/5}\le1$, pa $R_0\le2\log(1+R_0)$.

Za drugu ogradu trebaju nam samo grube ocjene $m_0,h_0$. Po definiciji je $D(\lambda)$ odozgo ograničen s $\int_{g>\lambda}\sigma_+/(\nu^2\dot\tau)$. Stoga
$$
 m_0\le\frac{\|\sigma\|_1}{\nu^2\dot\tau}\lesssim a^{1/4}+\sqrt a,
 \quad
 h_0\le\frac{\|\sigma\|_{3/2}\|G\|_3}{\nu^2\dot\tau}
 \lesssim \frac{Z^3}{\nu^4}(a^{5/4}+a^{3/2}).
$$
Ovo su [prostorne procjene prije (6)](../combined_audit/ANALYSIS.md) za puni vektorski izvor čija projekcija na e daje $\sigma$. Konkretno, za $A_2=\|\Delta u\|_2^2$ prva norma je najviše reda $Z^{5/4} A_2^{1/4}+\nu\sqrt{ZA_2}$, druga reda $Z^{3/4} A_2^{3/4}+\nu A_2$ i $\|G\|_3\lesssim\sqrt{ZA_2}$. Pritisak koristi Calderón–Zygmund za $\operatorname{tr}A^2$ i Lerayevu projekciju za $G+\nabla p$.

Funkcija $m\log(1+h/m)$ raste u oba argumenta. Zato
$$
 \Phi\lesssim w(a^{1/4}+\sqrt a)
 \log\left(1+\frac{K Z^3 a}{\nu^4(b+C)}\right)
 \lesssim w(a^{1/4}+\sqrt a)\log(1+K'R_0^2 a).
$$
Za $a\le1$ koristimo $1+x^2\le(1+x)^2$. Za $a\ge1$ još koristimo $\log(1+\sqrt a\,x)\le\sqrt a\log(1+x)$, pa dobivamo (4). Ovdje nije potreban uniforman analitički radijus. Norme služe za izbor korekcije i dokaz da su neki sektori već plaćeni. Na preostalom skupu vraćamo se na (2).

## 4. Teleskop i točan višak

Za fiksan $\kappa>K_1+K_2$ stavimo
$$
 \mathcal S(y,X)=\kappa\int_y^X\theta(v,X)\frac{dv}{v},\quad
 \beta=\kappa\theta\,1_{Z<M}-w\xi S_C/\nu^2 .
$$
Po (4) je $(\kappa-K_1)\theta\,1_{Z<M}\le\beta\le\kappa\theta\,1_{Z<M}$. Vrijedi $-\mathcal S'=\kappa\theta\,1_{Z<M}(\log y)'$ jer je X lokalno konstantan izvan kontakata, a $\mathcal S=0$ na kontaktima s derivacijom nula gotovo svuda na njima. Kompozicija je lokalno apsolutno kontinuirana na svakom glatkom prefiksu.

Neka je
$$
 \boxed{\mathcal A=\nu^2\dot\tau\,[Q+2\beta(p_*-a)]-w\rho S_C .}      \tag{5}
$$
Na oporavku u padu dodani član može biti pozitivan. Mora ostati i kad $F'>0$. Iz $E_C'+D_{r,C}+D_{a,C}=q_C-C'S_C/(b+C)$ slijedi
$$
 \mathcal A=w(E_C'+d_F)-\nu^2\mathcal S',
$$
pa je iz (1) **na svakom prefiksu**
$$
 \begin{aligned}
 I_R(t)={}&E_C(0)-E_F(0)+\int_0^t\mathcal A\,ds+\nu^2\mathcal S(t)\\
          &-\mathcal B(E_C-E_F)-P_m(t)-w(t)(E_F-E_{\bar F})(t).
 \end{aligned}                                                     \tag{6}
$$
Na rekordima nestaju $\mathcal S(t)$ i posljednja razlika. Pohrana $\mathcal B(E_C-E_F)$ ostaje s minusom, zajedno s memorijom preko $dw$. Na nepotpunom povratku obje terminalne razlike i $\mathcal S(t)$ važne su za jednakost.

## 5. Koja vremena još mogu dati pozitivan neplaćeni višak

Neka je $|p_*|\le K_P a^{3/4}$ po kubičnoj ocjeni, te uzmimo isti $a_0>\max(1,(2K_P)^4)$ kao u staroj analizi.

1. Za $a\ge a_0$ vrijedi $p_*-a\le-a/2$. Gotovo svaki takav trenutak ima $Z<M$ jer je $Z'<0$. Iz (4)–(5) slijedi $\mathcal A\le0$.
2. Za $a<a_0$ vrijedi $\mathcal A/(\nu^2\dot\tau)\lesssim\theta$. Kad je $y^2\le WX^{1/5}$ i $y\le X^{1/5}$, tada $y\theta\le wy^2/X^{1/5}\le1$. Ako je $y>X^{1/5}$ uz isti uvjet, onda $X^{1/5}<W$. To je ograničen raspon X, pa je i $y\theta$ ograničen univerzalnom konstantom.
3. Neovisno o prethodna dva testa, definirajmo
$$
 \Psi=\Phi-\Phi_-+2\beta(p_*-a)-\frac{w\rho S_C}{\nu^2\dot\tau}.
$$
Po pojačanoj ocjeni iza (3) i po (5), ako je $y\Psi\le1$, vrijedi $\mathcal A\le\nu^2\dot\tau/y$. Taj test uključuje zajedničko djelovanje reakcije, rada, pomaka praga i promjene Z. Može vrijediti čak kad norma izvora daje velik pozitivan broj.

**Usporedba s [ranijim skupom](../combined_audit/ANALYSIS.md) $\mathcal O$.** Tamo su $\theta_0=\min(1,\sqrt{y^3/(WX^{2/5})})$ i
$$
 \chi_0=\min\left(a^{1/4},\frac{c_1 y^3 a^{5/4}}{W(b+C_0)}\right)
       +1_{Z<M}\theta_0(p_*-a)_+ .
$$
Vrijedi $\theta\lesssim\theta_0$ po $\log(1+x)\le x$ i $w\log(1+X^{3/2})\lesssim1$. Za $a<a_0$ u ocjeni za $\Phi$ iz §3 upotrijebimo jednom $Z\le Z_0X$ i $b+C\ge b$, a drugi put $\log(1+x)\le x$ i $C\ge C_0$. Dobivamo $\mathcal A/(\nu^2\dot\tau)\lesssim\chi_0$. Stoga možemo isključiti i $y\chi_0\le1$. Stari uvjet $y^5\le WX^{2/5}$ već implicira $y^2\le WX^{1/5}$.

Dakle uz
$$
 \boxed{\mathcal O_1=\mathcal O\cap\{y^2>WX^{1/5},\ y\Psi>1\}}
$$
postoji fiksna konstanta $K_3$ za koju je izvan $\mathcal O_1$ stopa $\mathcal A\le K_3\nu^2\dot\tau/y$. Račun je jedinstven na uniji izostavljenih sektora
$$
 \int_0^t\nu^2\dot\tau/y\,ds=\frac{Z_0}{\nu}\int_0^t Z\,ds
 \le\frac{Z_0 U_0}{2\nu^2}.
$$
Možemo oduzeti samo $\Pi=\min(\mathcal A_+,K_3\nu^2\dot\tau/y)$ i zadržati **svaki** negativan doprinos (5). Na rekordnim završecima (6) daje, uz $\mathcal A_-=\max(-\mathcal A,0)$,
$$
 I_R(t)\le K_{\rm data,T}\nu^2
  +\int_{[0,t]\cap\mathcal O_1}(\mathcal A_+-\Pi)\,ds
  -\int_0^t\mathcal A_-\,ds
  -\mathcal B(E_C-E_F)-P_m(t).                                    \tag{7}
$$
Za jednakost se konstanta zamijeni s $E_C(0)-E_F(0)+\int_0^t\Pi$. Kinetička jednakost ograničava zbroj dvaju eksplicitnih integrabilnih majoranata za $\Pi$ i m. Nema dodatne alokacije disipacije. Isključenje vremena u (7) odnosi se na preuređenu stopu. Rezanje izvorne gustoće K ili R indikatorom $\mathcal O_1$ ne proizlazi iz (6).

**Što nedostaje.** Treba ograničiti potpisani ostatak u (7) s $O_{\rm data,T}(\nu^2(1+\log W))$ duž neograničenog rekordnog podniza. Pri zamjeni $Q$ izrazom $\Phi-\Phi_-$ gubi se raspored pozitivnih vrhova H po razinama. Procjena (4) dodatno gubi zajednički predznak izvora i reakcije. Kad bi se time zamijenila stopa na cijelom $\mathcal O_1$, pri $y\sim X$ i $a\sim1$ ostala bi majoranta reda $\nu^2\dot\tau$, pa procjena ponovno traži ogradu za $\int Z^2\,dt$. Čak ni zbrojivost po rekordima ne daje potrebnu ogradu. Na rekordima vrijedi
$$
 |J_F-I_R-P_m|\le 2\sqrt{A_w(E_F(0)+I_R+P_m)}+C_w
$$
uz [izvorne maske](../record_price/SIGNED.md). Zbog jače nužne divergencije dovoljan bi bio svaki konačan vodeći koeficijent. Uz prvotnu donju ogradu morao bi biti strogo manji od njezina koeficijenta.

## Provjera privitka

Ulaz je **DRNAS_zajednicka_ograda_G.md**, SHA-256
<code>01ab7331d856cacbe6c296125f776d9b7ff7b5846e437119e67b387407b27dc4</code>.
U §§1–4 slažu se razvoj izvora, krajevi, kinetičko izdvajanje i oba kutna praga. Za prvi prag dodatno, koristeći $r\lesssim1+y$ iz [audita](../CORE_GENESIS_SIGNED_EXCESS_12_5.md), uz $Y=1+X$, $z=1+y$, dobiva se
$$
 \frac{(b+\bar F)^{4/3}}{(b+F)^{1/3}}
 \lesssim \frac{Y^{28/15}+Y^{5/3}z^{1/3}}{Y^{2/15}z^{1/3}}
 =Y^{26/15}z^{-1/3}+Y^{23/15}.
$$
Drugi prag reda najviše $Y^{12/5}$ ostavlja barem polovicu kutnog kočenja. Budući da $12/5<3$, za fiksni $c>0$ cijeli sektor $g\ge cM^3/\nu^4$ na dovoljno visokim razinama M zadovoljava taj uvjet i tijekom padova. Predznak ukupnog rada time još nije određen.

[Neovisni izračun §5](periodic_check.py) koristi analitičke izvode na torusu uz prostorne sredine. Lijevo je puni tenzor kontrahiran s gradijentom testa, desno gustoća K iz $\sigma=u\cdot\nabla g$ i razlika entropija na kraju. Za dano polje $\partial_tG=\nu\Delta G=-4\nu G$, pa je taj izraz za $\sigma$ egzaktan. Inkompresibilnost daje $q_F=0$ u kontinuumu. Kod ga računa iz tenzora bez te zamjene.

| Mreža | Vremena | Izravno | Iz K i ruba | Apsolutna razlika |
|---|---:|---:|---:|---:|
| 96² | 201 | −0,014320665235 | −0,014444498883 | 1,23833648·10⁻⁴ |
| 192² | 241 | −0,014320683410 | −0,014335908057 | 1,52246463·10⁻⁵ |
| 384² | 321 | −0,014321012549 | −0,014322562673 | 1,55012432·10⁻⁶ |

Na mreži 384² rub je $0{,}0204098797274$, a razlika bez njega $0{,}0204114298517$. To je provjera predznaka na nepotpunom padu. Ona ne certificira ni integral s oštrim maskama [N320/N352](../combined_audit/README.md) ni ogradu na $\mathbb R^3$.

Za ponavljanje iz ove mape uz Python, NumPy i SciPy pokrenuti

~~~bash
python periodic_check.py
python check_storage.py
~~~

[Druga provjera](check_storage.py) testira derivaciju donjeg praga, potpis korekcije na potpunom i nepotpunom povratku, (3) na komadno konstantnim repovima i skalarnu logaritamsku ocjenu iz (4). To su algebarski testovi, bez pretpostavke da su sintetički nizovi NS putanje.
