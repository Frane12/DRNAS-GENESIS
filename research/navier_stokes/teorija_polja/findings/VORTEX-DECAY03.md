# VORTEX-DECAY03 · Koliki dio fluida može ostati snažno zavrtložen i koliko dugo?

14. 12. 2026. · [Prethodni pokus na česticama](VORTEX-DECAY02.md) · [Podaci i kod](../evidence/VORTEX-DECAY03/) · [Ponoviti račun](../evidence/VORTEX-DECAY03/reproduce03.sh)

**Glavni nalaz.** Kad je najveća vrtložnost bila 20,384 i 20,373, razlika vrhova iznosila je oko 0,054 %. Ipak, udio fluida iznad 20 bio je 0,68876 % u prvom i 0,02794 % u drugom trenutku. To je omjer 24,65. U cijelom promatranom prozoru kasniji nalet bio je i prostorno uži i vremenski kraći iznad toga praga. To nije pravilo za svaku pobudu.

Za opći slučaj dobivamo bezuvjetnu nejednakost za volumen i trajanje iz energije te užu, uvjetnu procjenu za nastavak glatkog rješenja. Ključno otvoreno pitanje ostaje koliko rastezanja može preživjeti lokalne viskozne gubitke na sve višim razinama vrtložnosti.

![Vrh vrtložnosti i udio fluida iznad 20](../evidence/VORTEX-DECAY03/DECAY03.svg)

## 1. Što se može dokazati samo iz energije

Neka je $u$ glatko rješenje nestlačivih Navier–Stokesovih jednadžbi bez vanjske sile na promatranom intervalu. Upotrebljavamo $\rho=|\nabla\times u|$, $E=\frac12\int |u|^2$ i $V_H(t)=|\{x:\rho(x,t)>H\}|$. U teorijskim formulama s volumenom koristimo fizičke integrale. U periodičkim računalnim tablicama i energija i mjera skupa podijeljene su volumenom domene. Gustoća je postavljena na jedan.

Za $I=[s,t]$, $\Delta E=E(s)-E(t)$ i $\nu>0$ vrijedi

$$
\boxed{\nu H^2\int_s^t V_H(\tau)\,d\tau
\le \nu\int_s^t\int_{\rho>H}\rho^2\,dx\,d\tau
\le \Delta E.}
$$

To slijedi iz $-E'=\nu\int|\nabla u|^2=\nu\int\rho^2$. Druga jednakost traži prostornu integraciju po cijeloj domeni. Izraz $\nu\rho^2$ na podskupu ne smije se poistovjetiti s lokalnom gustoćom disipacije $2\nu|S|^2$, gdje je $S=(\nabla u+\nabla u^\top)/2$.

Ako barem volumen $v$ ostaje iznad $H$ tijekom vremena $\tau$, uključujući nepovezane dijelove vremena, nužno je

$$
\tau\le\frac{\Delta E}{\nu H^2 v}.
$$

To vrijedi i za volumen oznaka čestica koje su pojedinačno skupile barem $\tau$ iznad praga, iako ne moraju biti tamo istodobno. Doista, za $X'=u(X,t)$ i $T_H(a)=\int_I{\bf1}_{\rho(X(a,r),r)>H}\,dr$ očuvanje volumena daje $\int T_H(a)\,da=\int_I V_H(r)\,dr$. To je srednje vrijeme izloženosti kad se podijeli ukupnim volumenom.

U periodičkoj kocki stranice $L$, nakon oduzimanja stalne srednje brzine, Poincaréova nejednakost daje $E_{\rm fl}(t)\le E_{\rm fl}(s)\exp[-2\nu(2\pi/L)^2(t-s)]$. To objašnjava smirivanje ukupnog gibanja prema srednjoj brzini. Takva ograda sama po sebi ne sprječava rast najjače točke na vrlo malom dijelu domene. Ova periodička spektralna praznina ne vrijedi u cijelom $\mathbb R^3$.

## 2. Odvojiti napajanje od gubitka između dva praga

Neka su $h>0$, $w=\min((\rho-h)_+,h)$, $g=w/h$ i

$$
\Phi_h(r)=\frac{(r-h)_+^2-(r-2h)_+^2}{2h},
\qquad M_h=\int\Phi_h(\rho).
$$

Za $r>2h$ funkcija raste linearno, $\Phi_h=r-3h/2$. Vrijedi $\Phi_h'(\rho)=g$ i $\Phi_h''=1/h$ u pojasu $h<\rho<2h$, a izvan njega druga je derivacija nula gotovo svuda. Korisne su točkaste ograde $\Phi_h(r)\le r^2{\bf1}_{r>h}/(6h)$ i $g(r)r\le r^2{\bf1}_{r>h}/(2h)$. Prva je oštra pri $r=3h$.

Iz sirove jednadžbe za iznos vrtložnosti s $\xi=\omega/\rho$ i $\alpha=\xi^\top S\xi$ na $\rho>0$ slijedi

$$
(\partial_t+u\cdot\nabla-\nu\Delta)\rho
=(\alpha-\nu|\nabla\xi|^2)\rho .
$$

Množenje s $g$, integracija po dijelovima i nestlačivost daju

$$
\boxed{M_h'=P_h-L_{\rm smjer}-L_{\rm iznos}},
\quad
P_h=\int g\rho\alpha,\quad
L_{\rm smjer}=\nu\int g\rho|\nabla\xi|^2,\quad
L_{\rm iznos}=\frac{\nu}{h}\int|\nabla w|^2 .
$$

Funkcija je $C^{1,1}$, pa identitet slijedi i glatkom aproksimacijom. Mjera $M_h$ opisuje prekoračenje praga, nije kinetička energija. Napajanje ima predznak. Za $P_h^+=\int g\rho\alpha_+$ vrijedi

$$
\int_I P_h^+
\le\left(\int_I\int_{\rho>h}\rho^2\right)^{1/2}
\left(\int_I\int g^2\alpha_+^2\right)^{1/2}
\le\frac{\Delta E}{\sqrt3\,\nu}.
$$

Naime, $\alpha_+\le\sqrt{2/3}|S|$ za simetričnu matricu traga nula i $\int|S|^2=\frac12\int\rho^2$. Na razini $2h$ vrijedi $(h/2)V_{2h}\le M_h$. Tako dobivamo i ogradu za utjecaj ulaznog rastezanja na trenutni volumen, uz oba oduzeta gubitka.

## 3. Kolika se cijena mora platiti za koncentraciju

Na $\mathbb R^3$ neka $a=V_h$ i $b=V_{2h}$. Za $0<b<a<\infty$ vrijedi

$$
L_{\rm iznos}\ge \nu h\,\mathcal C(a,b),\qquad
\mathcal C(a,b)=\frac{(48\pi^2)^{1/3}}{b^{-1/3}-a^{-1/3}} .
$$

Za $b=0$ stavljamo $\mathcal C=0$. Dokaz se dobije sfernim padajućim preslagivanjem $w/h$ koje ne povećava Dirichletov integral. Presložena funkcija je jedan na kugli volumena barem $b$ i nula izvan kugle volumena $a$. Između njihovih polumjera $r_b$ i $r_a$ Cauchyjeva nejednakost daje $\int|\nabla(w/h)|^2\ge4\pi/(1/r_b-1/r_a)$. Jednakost za radijalnu interpolaciju postiže profil oblika $c_1+c_2/r$. Kod $b>0$ i glatkog polja koje teži nuli na beskonačnosti prijelaz ima pozitivnu mjeru.

Zato držanje $V_{2h}\ge v$ tijekom vremena $\tau$ na $\mathbb R^3$ traži

$$
\nu h(48\pi^2)^{1/3}v^{1/3}\tau
\le M_h(s)+\int_I P_h^+
\le M_h(s)+\frac{\Delta E}{\sqrt3\,\nu}.
$$

Kad se područje stisne, ovaj minimalni trošak pada kao kubni korijen volumena. Energetska ograda iz prvog odjeljka pada linearno u volumenu. Nijedna ne jamči pozitivni minimalni volumen.

**Posebno za periodički test.** Ne primjenjujemo euklidsku konstantu na torus. Neka su $a,b$ sada udjeli na faznom torusu stranice $2\pi$ iz prethodnog rada, a $\sigma$ najmanja singularna vrijednost matrice faza. Za srednji $L_{\rm iznos}$ umjesto $\mathcal C$ upotrebljavamo maksimum sljedeće dvije donje ograde.

$$
12b(1-a),\qquad
\frac{\sigma^2[(36\pi)^{1/3}-6a^{1/3}]_+^2}
{3(2\pi)^2(b^{-1/3}-a^{-1/3})}.
$$

U drugoj formuli uzimamo nulu ako je $b=0$ ili nije zadovoljena stroga razdvojenost. Prva slijedi iz Poincaréove nejednakosti za zadanu rešetku i $\mathrm{Var}(w)\ge(1-a)\langle w^2\rangle$. Najmanji nenulti kvadrat fizičke frekvencije rešetke iznosi 12. Doista, za $k=(7j+5l,3i+5l,2i)$ i $|k|^2\le12$ slijedi $|i|\le1$, $|l|\le1$, $|j|\le1$, a izravna provjera daje $(-2,2,-2)$ i suprotni vektor.

Za drugu ogradu periodički skup mjere $m$ u kocki stranice $L$ prerežemo po jednoj ravnini u svakom smjeru, dodajući najviše $6m/L$ ukupne površine po argumentu usrednjavanja. Zato je opseg barem $(36\pi)^{1/3}m^{2/3}-6m/L$. Za razine $s\in(0,1)$ funkcije $w/h$ mjera $m(s)$ je između $bL^3$ i $aL^3$. Koarea i Cauchy daju donju ogradu Dirichletova integrala s $\int_0^1\mathrm{Per}(s)^2/(-m'(s))\,ds$. Još jedna primjena Cauchyjeve nejednakosti i $\int_0^1(-m')m^{-4/3}\le3[(bL^3)^{-1/3}-(aL^3)^{-1/3}]$ daju navedeni rezultat nakon dijeljenja s $L^3$ i množenja sa $\sigma^2$. Mrežne vrijednosti su približna kvadratura.

## 4. Dovoljan uvjet za nastavak iz kratkih vremenskih intervala

Ovaj odjeljak vrijedi za $\mathbb R^3$, fizičke prostorne integrale i glatko rješenje na $[0,T)$, $T<\infty$, iz glatkih brzo opadajućih početnih podataka. Ne pretpostavljamo jednoliku glatkoću do $T$. Definirajmo

$$
m=\limsup_{h\to\infty}\frac{\sqrt h}{\nu^{3/2}}\sup_{t<T}M_h(t),\qquad
C_H=4(4\pi/3)^{-2/3},\qquad D=\frac9{2\sqrt2}.
$$

**Dovoljno je da**

$
m<m_*=\frac{1}{D}\left(\frac{\sqrt3}{C_H}\right)^{3/2}
=0{,}37509566\ldots
$$

Ova je konstanta dovoljna za prikazani dokaz. Ne tvrdimo optimalnost.

**Dokaz.** Za $\lambda>2$ imamo $M_h\ge h(\lambda-3/2)V_{\lambda h}$. Stoga je $\limsup_{H\to\infty}\sup_{t<T} H^{3/2}V_H(t)/\nu^{3/2}\le Dm$ jer se $\lambda^{3/2}/(\lambda-3/2)$ minimizira u $\lambda=9/2$. Definirajmo $f=\rho{\bf1}_{\rho>K}$ i $W=\sup_{z>0}z|\{f>z\}|^{2/3}$. Za dovoljno veliki fiksni $K$ i sva $t<T$ tada vrijedi $C_HW/\sqrt3<\nu$ s jednolikom pozitivnom razlikom, uključujući $z<K$ za koje je mjera skupa samo $V_K$.

Za skalar, vektor ili matricu $G$ vrijedi $\int f|G|^2\le C_HW\|\nabla G\|_2^2$. Doista, Hardy–Littlewoodovo preslagivanje daje $f^*(x)\le W(4\pi/3)^{-2/3}|x|^{-2}$ u radijalnom zapisu. Hardyjeva nejednakost $\int |g|^2/|x|^2\le4\int|\nabla g|^2$ slijedi integracijom divergencije $x/|x|^2$ i Cauchyjevom nejednakošću. Pólya–Szegő za $|G|$ i $|\nabla|G||\le|\nabla G|$ završavaju procjenu.

U bilanci enstrofije stavimo $Y=\|\omega\|_2^2$, $X=\|\nabla\omega\|_2^2$. Na visokom području vrijedi

$$
\int_{\rho>K}\rho^2\alpha
\le \sqrt{2/3}\left(\int f\rho^2\right)^{1/2}
\left(\int f|S|^2\right)^{1/2}
\le\frac{C_HW}{\sqrt3}\,X .
$$

Ovdje je $\|\nabla S\|_2^2=X/2$ po nestlačivosti i Plancherelu. Ostatak je najviše $KY$ jer je $\|S\|_2^2=Y/2$. Slijedi $\tfrac12Y'+(\nu-C_HW/\sqrt3)X\le KY$. Gronwall i lokalna teorija u $H^1$ daju nastavak. Time je dokazana implikacija.

### Što je ostalo za dokazati u samom operatoru?

Odaberimo bilo koju fiksnu referentnu stopu $h_*>0$ i $\tau_h=(h h_*)^{-1/2}$. Zadržimo samo dio pozitivnog rastezanja iznad $1/\tau_h$, a negativnom ostavimo puni doprinos. Neka su $\alpha_-=\max(-\alpha,0)$ i

$$
J_h=\int g\rho\left[(\alpha-1/\tau_h)_+-\alpha_-\right]
-L_{\rm smjer}-\nu h\,\mathcal C(V_h,V_{2h}).
$$

Tada vrijedi

$$
m\le\limsup_{h\to\infty}\frac{\sqrt h}{\nu^{3/2}}
\sup_{\substack{0\le s\le t<T\\t-s\le\tau_h}}
\int_s^t J_h\,d\tau.
$$

**Zašto je dovoljan kratak interval?** Za $t\ge\tau_h$ u zadnjem intervalu duljine $\tau_h$ postoji $s$ s vrijednošću $M_h(s)$ najviše jednakom prosjeku. Za raniji $t$ uzimamo $s=0$, pri velikom $h$ tada je $M_h(0)=0$. Neka je $A_h=\int_0^T\int_{\rho>h}\rho^2$. Iz energije $A_h\to0$ dominiranom konvergencijom. Slijedi

$$
\sqrt h\,M_h(s)\le \frac{\sqrt{h_*}}6 A_h,\qquad
\sqrt h\int_s^t\int g\rho\min(\alpha_+,1/\tau_h)
\le \frac{\sqrt{h_*}}2 A_h.
$$

Oba člana teže nuli. Integracija bilance iz odjeljka 2 i donja ograda iz odjeljka 3 tada daju tvrdnju. Prag $h$ mjeri iznos vrtložnosti i nije Fourierov valni broj.

**Otvorena tvrdnja.** Treba ograničiti zadnji limsup strogo ispod $m_*$. Ako do nastavka ne može doći, proizvoljno visoki pragovi moraju naći tako kratke intervale s normaliziranim neto doprinosom barem $m_*-\epsilon$ za svaki $\epsilon>0$. Nije dovoljno pokazati da postoji jedan smirujući interval.

## 5. Zašto energija sama ne zatvara račun

Na $\mathbb R^3$ skaliranje $u_\lambda(x,t)=\lambda u(\lambda x,\lambda^2t)$ zadržava viskoznost. U odgovarajućim trenucima energija se množi s $\lambda^{-1}$, vrtložnost s $\lambda^2$, volumen s $\lambda^{-3}$, a trajanje s $\lambda^{-2}$. Zato su $\sqrt h M_h$ i $H^{3/2}V_H$ nepromijenjeni kada i prag skaliramo s $\lambda^2$. Trošak $\nu H^2 V_H\tau$ ipak se smanjuje kao $\lambda^{-1}$.

Na primjer, pri udvostručenju $\lambda$ mogući troškovi prema ovoj bilanci tvore konvergentan geometrijski red. Ovo je provjera snage nejednakosti na obitelji različitih rješenja. Ne konstruira jednu putanju s beskonačnom kaskadom. Jednako tako konačna energija i konačan volumen sami po sebi ne dokazuju da takva kaskada nije moguća.

## 6. Što pokazuju simulacije

Ponovno je obrađeno prvo polje iz [VORTEX-DECAY02](VORTEX-DECAY02.md) na fizičkim rezovima kao na 128³, 160³, 192³ i 256³, $\nu=0{,}01$, korak NS integratora 0,005. Vrednovanje je na zatvorenoj Fourierovoj rešetki početnog polja. Na primjer, rez kao na 256³ koristi 128³ faznih čvorova. Isti polinom provjeren je u osam trenutaka na gušćim faznim mrežama, do 384³, bez novih dinamičkih modova. Trapezno je integrirano po vremenu.

Za $H=20$ razdvojimo pokus u $t=0{,}50$ kada u uzorcima nema prekoračenja. Označimo $f_H=V_H/V_{\rm dom}$. Vremenski integral $I_H=\int f_H\,dt$ mjeri srednje ukupno vrijeme koje čestica provede iznad praga za ravnomjernu raspodjelu početnih položaja. Efektivno trajanje $I_H/\max f_H$ predstavlja širinu pravokutnika iste površine i najveće visine. Ono nije vrijeme trajanja svih pojedinačnih vrtloga.

| Mjera, rez kao na 256³ | Prvi dio [0, 0,50] | Drugi dio [0,50, 0,80] |
|---|---:|---:|
| Najveća vrtložnost | 22,45493 | 20,48994 |
| Najveći udio iznad 20 | 4,73976 % | 0,04239 % |
| Prvi i zadnji aktivni uzorak | 0,110 – 0,415 | 0,600 – 0,760 |
| Efektivno trajanje | 0,19737 | 0,09576 |
| $I_{20}$ | 0,00935504 | 0,000040596 |
| Ograda iz ukupne energije $\Delta E/(\nu H^2)$ | 0,15400 | 0,06726 |
| Udio integrala $\rho^2$ na $\rho>20$ u ukupnom integralu $\rho^2$ | 6,5600 % | 0,06134 % |
| $\int P_{20}$ | 0,01423848 | 0,000021687 |
| $\int(L_{\rm iznos}+L_{\rm smjer})$ na $h=20$ | 0,01423849 | 0,000021687 |

Za isti prag dobivamo faktor 111,81 iz najvećeg volumena i faktor 2,061 iz efektivnog trajanja. Njihov je umnožak 230,45. Odgovarajući rezultat na rezu 192³ je 230,54. Iznosi $\int P_{20}$ ovdje su integrali proizvodnje mjere prekoračenja iz odjeljka 2. Njihov omjer je oko 657 i ne označava omjer kinetičkih energija.

Na drugom naletu od 0,50 do 0,68 proizvodnja iznad 20 iznosi $1{,}09662\cdot10^{-5}$, gubitak $1{,}03941\cdot10^{-5}$. Od 0,68 do 0,80 proizvodnja iznosi $1{,}07207\cdot10^{-5}$, a gubitak $1{,}12925\cdot10^{-5}$. Razlika mijenja predznak i $M_{20}$ se vraća na nulu. U cijelom drugom prozoru $M_{10}$ istodobno gubi 0,26856. Slabljenje šireg područja dopušta prolazan rast uskog vrha.

**Ovisnost o pragu.** Za isti rez i iste vremenske prozore omjer prvog i drugog integrala je 2,57 na pragu 12, 5,09 na 16, 18,85 na 18, 44,56 na 19 i 230,45 na 20. Na pragu 21 drugi prozor nema zabilježeno prekoračenje. Kod nižih pragova zabilježena aktivnost može trajati i na granicama prozora. Omjeri su izračunani za ove prozore različitih duljina. Samo za odvojene nalete potpuno unutar prozora možemo ih tumačiti kao omjere cijelih naleta.

### Kontrole početnog polja

Upotrijebljena je obitelj

$$
u_0=(a\cos(3y+2z),b\sin(7x),2b\cos(5x+5y)),\qquad
b=\sqrt{(5{,}0144-a^2)/5}.
$$

Sve imaju $E(0)=1{,}2536$ u prostornom prosjeku. Izvorno polje ima $a=0{,}12$. Za $a=0$ radi se o tri komponente bez ovisnosti o $z$. Ostali ulazi ovise o tri koordinate. Uz četiri nova izbora, deset dodatnih simulacija do $t=1{,}2$ provjerava rezoluciju. Za usporedbu se upotrebljava prozor drugog naleta $[0{,}50,0{,}80]$.

| $a$ | Kasniji vrh na rezu 128³ | Kasniji vrh na 160³ | Kasniji vrh na 192³ | Omjer $I_{20}$ na 192³ |
|---:|---:|---:|---:|---:|
| 0 | 18,242 | 18,240 | — | — |
| 0,06 | 19,413 | 19,416 | — | — |
| 0,12 | 20,473 | 20,477 | 20,490 | 230,54 |
| 0,24 | 21,641 | 21,753 | 21,812 | 34,24 |
| 0,48 | 20,528 | 20,772 | 21,017 | 178,21 |

Na novim kontrolama 128³ ima korak 0,01, a 160³ i 192³ imaju 0,005. Za izvorno polje navodimo 0,005. Pri $a=0{,}48$ omjer integrala je 1010 na 128³ i 274 na 160³, što pokazuje izraženu osjetljivost. Taj slučaj nije razriješen do konvergencije. Za $a=0{,}24$ omjer je oko 35 na 160³ i 34 na 192³. Jednak početni iznos energije i viskoznost ne određuju visinu povratnog vrha.

### Provjere i ograničenja

U svim računima pratimo ostatak $R_h=M'_{h,N}-P_h+L_h$ zbog projekcije i uzorkovanja. Za $h=20$ na dva najviša reza odstupanje promjene $M_h$ od trapeza za $P_h-L_h+R_h$ manje je od $10^{-8}$ u četiri pregledana prozora. Odstupanje ukupne energije manje je od $2\cdot10^{-6}$. U glavnom nizu za $h=10$ dodatno se svakih 0,05 provjerava rastav gubitka prema gradijentu i smjeru. Najveća razlika na rezu 256³ je 0,00162. Ograda iz geometrije iz odjeljka 3 vrijedi na provjerenim uzorcima, ali je slaba. Na [0,50, 0,80] za $h=10$ njezin vremenski integral daje samo 0,0000337, dok je integral ukupnog gubitka 0,92913. Taj jaz sprečava zaključivanje o zatvaranju samo iz geometrijske ograde.

[Provjere i sažeci](../evidence/VORTEX-DECAY03/audit03.json) · [Vremenski niz 256](../evidence/VORTEX-DECAY03/layers-256.json) · [Vremenski niz 192](../evidence/VORTEX-DECAY03/layers-192.json) · [Graf](../evidence/VORTEX-DECAY03/DECAY03.svg)

Za matematičku podlogu pogledati [Burchard, A Short Course on Rearrangement Inequalities](https://www.math.toronto.edu/almut/rearrange.pdf), [klasičnu i kvantitativnu nejednakost za kapacitet](https://cvgmt.sns.it/media/doc/paper/4207/stabisocap.pdf) te [Tao, lokalna teorija i nastavak](https://arxiv.org/abs/1108.1165). Rezultati predstavljaju istraživački izvod i numeričke provjere bez tvrdnje o prvenstvu. Nema prijenosa periodičkih numeričkih vrijednosti u dokaz za $\mathbb R^3$.
