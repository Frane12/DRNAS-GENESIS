# DRNAS NS 1.0 · Što je dokazano i što ostaje otvoreno

## 1. Polazne jednadžbe

Radimo na trodimenzionalnom torusu stranice $2\pi$, s prostornim srednjacima, glatkim početnim podatkom nultog srednjaka, $\nabla\cdot u=0$ i $\nu>0$. Nema vanjske sile. Oznaka $\mathbb P$ predstavlja Lerayevu projekciju. Sljedeći računi vrijede dok je rješenje glatko.

$$
 u_t = \nu\Delta u-\mathbb P[(u\cdot\nabla)u],\quad
 \omega=\nabla\times u,\quad S=(\nabla u+(\nabla u)^T)/2.
$$

Pišemo $E=\langle|u|^2\rangle/2$, $Z=\langle|\omega|^2\rangle/2$,
$P=\langle\omega\cdot S\omega\rangle$, $X=\langle|\Delta u|^2\rangle$ i $D=\nu X$.
Periodičnost i nestlačivost daju $E'=-2\nu Z$ i $Y=Z'=P-D$. Vrijedi $\langle|\nabla\omega|^2\rangle=X$ po Fourierovu rastavu. Ako $Z$ nestane, polje nultog srednjaka je nula i glatko se nastavlja. Inače definiramo

$$
 d\tau=Z\,dt,\qquad \tau(t)=(E(0)-E(t))/(2\nu),\qquad
 H=Y/(2Z^2),\quad G=Y'/(2Z^3).
$$

Za $J=P/(2Z^2)$ i $W=D/(2Z^2)$ vrijedi $H=J-W$.
Diferenciranje daje $J_\tau=U-4HJ$ i $W_\tau=V-4HW$, uz $U=P'/(2Z^3)$ i $V=D'/(2Z^3)$. GENESIS eliminira pomoćne veličine. Simbolička derivacija izravno iz $H$ služi kao druga provjera.

$$
 \boxed{H_\tau=G-4H^2},\qquad \frac{d\log Z}{d\tau}=2H.
$$

GENESIS provjerava algebarske posljedice zadanih bilanci. Bilance se izvode iz PDE-a. U dijelovima 2 i 3 sva polja imaju konačan Fourierov nosač samo u početnom trenutku ili u odabranoj aproksimaciji.

## 2. Točan test trenutne zapreke rastu

Uzmimo glatko polje

$$
 u_0=A(\sin y,\ d\sin z,\ \sin x-\cos x\sin y).
$$

Svaka komponenta ne ovisi o koordinati duž koje se derivira u divergenciji. Srednjak je nula. Pri $A=d=1$ dobiva se

$$
 E_0=7/8,\quad Z_0=1,\quad Y_0=1/4-5\nu/2,\quad
 Y'_0=15/16-5\nu/2+7\nu^2.
$$

**Kako reproducirati račun.** Za $\widehat u_k=-i v_k$ realni su koeficijenti $v_k$ neparni u $k$. Na nenultim valnim brojevima koristimo $\Pi_k=I-kk^T/|k|^2$ i

$$
 L(v)_k=-|k|^2v_k,\qquad B(v,w)_k=-\Pi_k\sum_{p+q=k}(v_p\cdot q)w_q.
$$

Za $r=\nu L(v)+B(v,v)$ i $s=\nu L(r)+B(r,v)+B(v,r)$ računamo

$$
 Y=\sum_k |k|^2 v_k\cdot r_k,\qquad
 Y'=\sum_k |k|^2 (|r_k|^2+v_k\cdot s_k).
$$

Datoteka exact.py računa sve parove bez rezanja spektra. Drugi izvod koristi $\mathbb P(u\times\omega)$ i izravno diferencira $P-D$. Racionalne vrijednosti uspoređujemo u tri točke jer je $Y'$ kvadratni polinom u $\nu$. NHC zasebno provjerava certifikate na racionalnim intervalima za isporučene polinome. Vezu polinoma s početnim podatkom daju prethodni izvodi i dva računa.

Za $\nu=1/10$ imamo $Z'(0)=0$ i $Z''(0)=303/400>0$. Stoga za dovoljno male $t>0$ vrijedi $Z'(t)>0$. Na istoj putanji $H(0)=0$ i $G(0)=303/800$, pa

$$
 \lim_{t\downarrow 0} G(t)/H(t)^2=+\infty.
$$

Time je srušena svaka konačna ograda $G\leq\lambda H^2$ koja bi trebala vrijediti u svakom trenutku s $H>0$ na ovoj putanji. Taj argument koristi kontinuitet, a ne veličinu SAT kataloga. Ograda samo za kasne rekorde ili integrirana ograda ostaju moguće. Ovo je lokalna pojava glatkog rješenja. Iz nje ne slijedi singularnost.

## 3. Dovoljan uvjet za globalni nastavak konkretnog podatka

Za polje nultog srednjaka neka $A_j(f)=\sum_{k\ne0}|k|^j |\widehat f_k|$, s euklidskom normom vektora i Fourierovim koeficijentima normaliziranim prostornim srednjakom. Ovdje indeks na $A_j$ razlikuje normu od amplitude $A$.

**Mali podatak.** Za $a=A_{-1}(u)$ i $b=A_1(u)$ vrijedi

$$
 a'+\nu b\leq A_0(u)^2\leq ab.
$$

Prva procjena slijedi iz divergencijskog oblika nelinearnosti. Derivacija donosi faktor $|k|$ koji se krati s težinom, a norma Lerayeve projekcije je najviše jedan. Druga je Cauchy–Schwarz. Norme diferenciramo gotovo svuda ili koristimo gornju desnu derivaciju. Zbrajanje je dopušteno na kompaktnim glatkim intervalima zbog brzog pada koeficijenata.

Ako u nekom trenutku $a_*<\nu$, kontinuitet daje $a\le a_*$ i $\int b\,dt\le a_*/(\nu-a_*)$ od tog trenutka do svakog kasnijeg glatkog vremena. Vrijedi $\|\nabla u\|_\infty\le b$ i $Z'\le 2 b Z$. Grönwall ograničava $Z$ do svakog mogućeg konačnog kraja. Standardni lokalni teorem u $H^1$ tada produljuje rješenje jer je $\|u\|_{H^1}^2=2E+2Z$ ograničeno. Time slijedi globalna regularnost za ovaj uvjet.

**Prijelaz do malog podatka.** Neka je $v(t)$ eksplicitni solenoidalni polinom s $v(0)=u_0$ i nultim srednjakom. Definiramo

$$
 R=v_t-\nu\Delta v+\mathbb P[(v\cdot\nabla)v],\qquad e=u-v.
$$

Sada $a=A_{-1}(e)$, $b=A_1(e)$. Odaberimo $V\ge\sup_{[0,h]}A_0(v)$ i $I\ge\int_0^h A_{-1}(R)\,dt$. Za trajanja glatkog rješenja

$$
 a'+\nu b\le ab+2V\sqrt{ab}+A_{-1}(R).
$$

Dok je $a\le\nu/4$, primjena $2V\sqrt{ab}\le (\nu/2)b+(2V^2/\nu)a$ daje

$$
 a'+(\nu/4)b\le (2V^2/\nu)a + A_{-1}(R).
$$

Ako je $\rho=2hV^2/\nu<1$, integracija do bilo koje točke i supremum daju $\sup a\le I/(1-\rho)=\eta$. Stroga nejednakost $\eta<\nu/4$ isključuje prvi izlaz. Ista procjena daje $\int b\,dt\le 4(\rho\eta+I)/\nu$. Polinom $v$ ima konačnu integriranu $A_1$ normu. Prethodni argument za $Z$ isključuje gubitak glatkoće prije ili na $h$. Ako

$$
 \boxed{A_{-1}(v(h))+\eta<\nu},
$$

stvarno rješenje zadovoljava uvjet malog podatka od $h$ nadalje. To je dovoljan uvjet. Neuspjeh testa znači samo UNKNOWN.

**Računalni certifikat.** Za $v(t)=\sum_{i=0}^p v_i t^i$ uzimamo $v_0=u_0$ i $v_{i+1}=[\nu L(v_i)+\sum_{j=0}^i B(v_j,v_{i-j})]/(i+1)$. Izračun $R$ zadržava sve modove svih umnožaka sve do stupnja $2p$. Ne pretpostavlja se konvergencija beskonačnog Taylorova reda. Koristimo

$$
 V=\sum_i h^i\overline{A_0(v_i)},\qquad
 I=\sum_{i=0}^{2p}\frac{h^{i+1}}{i+1}\overline{A_{-1}(R_i)}.
$$

Crta označuje racionalnu gornju ogradu. Za svaki nenulti vektorski član u sumi norme stežu se cjelobrojnim korijenom između $m/2^{60}$ i $(m+1)/2^{60}$. Provjeravaju se kvadrati. Samostalni check_arc.py učitava polinom, provjerava početne modove, realnost, srednjak i divergenciju te ponovno gradi cijeli rezidual rotacijskim oblikom uz cjelobrojnu konvoluciju. Svaki je zaključak ograničen na zadane parametre. Analitički dio je matematički argument za čitanje i recenziju, bez formalizacije u dokaznom asistentu.

### Slučaj iz prve kampanje

Za $A=1/32$, $d=1$, $\nu=1/10$, $p=3$, $h=3/2$ certifikat example/arc0.json daje sljedeće stroge racionalne ograde, ovdje oslabljene za čitljivost.

| Veličina | Ograda |
|---|---:|
| $A_{-1}(u_0)$ | $>0.11584$ |
| $V$ | $<0.157322$ |
| $I$ | $<0.000053703$ |
| $\rho$ | $<0.742503$ |
| $\eta$ | $<0.000208554$ |
| $A_{-1}(v(h))$ | $<0.099428673$ |
| $A_{-1}(u(h))$ | $<0.099638<0.1$ |

Svaki je red zaokružen zasebno iz točnih razlomaka. Početna norma prelazi jednostavan prag. Certifikat uspijeva preko prijelaznog intervala. Za $A=1$ isprobani kratki polinom u example/arc1.json nije dao nastavak. Nije utvrđen najveći dopustivi faktor amplitude.

## 4. Kumulativni uvjet za opći problem

Neka su $t_n$ prva vremena dosezanja $Z(t_n)=2^n Z(0)$ na jednoj putanji, $s_n=\tau(t_n)$, $s_0=0$ i $d_n=s_n-s_{n-1}>0$. Vrijedi $H(s_n)\ge0$ za $n\ge1$. Definirajmo potpisani kumulativni doprinos

$$
 B_n=H(0)+\int_0^{s_n}G\,d\tau
     = H(s_n)+4\int_0^{s_n}H^2\,d\tau.
$$

Oznaka $B_n$ ovdje se razlikuje od trenutačne varijable B u izvornoj tablici CAPTURE. Na svakom intervalu $\int H\,d\tau=(\log 2)/2$, čak i uz privremene padove. Cauchy–Schwarz na svakom intervalu daje $B_n\ge (\log 2)^2\sum_{k\le n}1/d_k$.

Još jedna primjena Cauchy–Schwarza na $1/\sqrt{d_k}$ i $k\sqrt{d_k}$ daje

$$
 \frac{n}{\sum_{k\le n} 1/d_k}
 \le \frac{4\sum_{k\le n} k^2 d_k}{n(n+1)^2}
 \le 2\left(\frac1{n^2}-\frac1{(n+1)^2}\right)\sum_{k\le n}k^2 d_k .
$$

Zbrajanje i promjena redoslijeda konačnih suma daju za svaki dosegnuti $N$

$$
 \boxed{\sum_{n=1}^N \frac{n}{B_n}\le
 \frac{2s_N}{(\log 2)^2}\le \frac{E(0)}{\nu(\log 2)^2}.}
$$

**Otvorena meta.** Bilo bi dovoljno iz pune dinamike na istoj putanji za sve dovoljno kasne rekorde izvesti $B_n\le C(u_0,\nu,T)n^2\log(n+1)$ s konstantom konačnom za svaki fiksni konačni horizont $T$, neovisnom o broju dosegnutih rekorda ispod $T$. Uz beskonačno mnogo rekorda dobili bismo divergentni red $\sum1/(n\log(n+1))$, u proturječju s gornjom ogradom. To bi isključilo neograničen $Z$ do konačnog vremena i dalo nastavak. Takva gornja ograda za $B_n$ nije dokazana. U samoj izvedenoj nejednakosti veći $B_n$ olakšava njezino zadovoljenje. Energetska bilanca sama ovaj korak ne zatvara.

U reportu niz records koristi interpolaciju i integriranje trapezima. Rezultati s oznakom REFINE zahtijevaju dodatnu provjeru. Ni uredan niz uzoraka nema snagu prethodnog argumenta za sve indekse. Ne iznosimo tvrdnju o prvenstvu.

## Literatura i područje primjene

- [T. Tao, Localisation and compactness properties of the Navier–Stokes global regularity problem](https://arxiv.org/abs/1108.1165), periodička lokalna teorija u $H^1$, §5.
- [D. M. Ambrose, M. C. Lopes Filho i H. J. Nussenzveig Lopes, Existence and analyticity of the Lei-Lin solution of the Navier-Stokes equations on the torus](https://arxiv.org/abs/2205.12383), kontekst Fourierovih normi i malih podataka.
- [C. Fefferman, Existence and Smoothness of the Navier–Stokes Equation](https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf), razlike između formulacija.

U ovom radu nisu obrađeni vanjska sila, rubovi ni prijenos rezultata s torusa na cijeli prostor.

## 5. Vremenski ponderirana procjena za dodatne pokušaje

Za certifikate s postavkom weighted vrijede iste jednadžbe za pogrešku, uz dvije poboljšane procjene. Korištenje obiju izričito se bilježi. Za $x=t/h$ pišemo $v(t)$ u Bernsteinovoj bazi stupnja $p$. Kontrolne točke su

$$
 c_j=\sum_{i=0}^j \frac{\binom ji}{\binom pi} h^i v_i,
 \qquad v(t)=\sum_{j=0}^p \binom pj x^j(1-x)^{p-j} c_j .
$$

Budući da su težine nenegativne i zbroj im je jedan, $V=\max_j\overline{A_0(c_j)}$ ograničava normu na cijelom intervalu. Provjeritelj koristi ekvivalentan omjer $\binom{p-i}{j-i}/\binom pj$.

Oba programa provjeravaju da su koeficijenti $R_i$ za $i<p$ jednaki nuli. Slijedi $\int_0^t A_{-1}(R)\le I (t/h)^{p+1}$. Označimo $c=2V^2/\nu$ i $\rho=ch$. Iz integrirane nejednakosti prije prvog mogućeg izlaza iz $a\le\nu/4$ dobivamo

$$
 a(t)\le I (t/h)^{p+1}+c\int_0^t a(s)\,ds.
$$

Za $\rho<p+2$ uzmimo $\eta=I/(1-\rho/(p+2))$ i $M(t)=\eta(t/h)^{p+1}$. Tada

$$
 I(t/h)^{p+1}+c\int_0^t M(s)\,ds
 = (t/h)^{p+1}\left[I+\frac{ct}{p+2}\eta\right]\le M(t).
$$

Oduzimanje daje $(a-M)_+\le c\int_0^t(a-M)_+$ pa Grönwall povlači $a\le M$. Kao i prije, potrebni su $\eta<\nu/4$ i $A_{-1}(v(h))+\eta<\nu$. Time je opravdano i korištenje nekih vrijednosti $\rho\ge1$ u ponderiranoj varijanti. Svaki je interval provjeren od početnog trenutka. Ne spajamo različite putanje ni aproksimacije bez kontrole pogreške.

### Dodatna provjera nakon prve kampanje

Traženje s različitim duljinama intervala u mapi adaptive pronašlo je još dva pojedinačna certifikata. Za $d=1$, $\nu=1/10$ i $p=3$ provjerene su sljedeće stroge ograde. Početna norma iznosi $A(3+1/\sqrt{2})$.

| Amplituda | h | Početna norma | Ograda za $\eta$ | Ograda za $A_{-1}(u(h))$ |
|---|---:|---:|---:|---:|
| $9/256$ | $3$ | $>0.13032$ | $<0.001555$ | $<0.097978$ |
| $37/1024$ | $15/4$ | $>0.13394$ | $<0.004620$ | $<0.097211$ |

Oba primjera zadovoljavaju strogi kriterij. Uključeni su u ponovljivi profil research kao example/arc2.json i example/arc3.json. Veće ispitane amplitude s ishodom UNKNOWN ne određuju granicu područja regularnosti.


## 6. P0 — potpisani rekordni budžet (SIGNED-REPLAY72)

Izvor: [#416, SIGNED-REPLAY72](https://github.com/Frane12/DRNAS-GENESIS/issues/416#issuecomment-7840475013).
Za glatko neforsirano rješenje, uz $Z=\|\omega\|_2^2/2>0$, $P=\int\omega^TS\omega$, $D=\nu\|\nabla\omega\|_2^2$, $H=(P-D)/(2Z^2)$ i $d\tau=Z\,dt$, vrijedi
$$
P'=\int (|S\omega|^2-\omega^T(\nabla^2p)\omega+
\nu[2(\Delta\omega)^TS\omega+\omega^T(\Delta S)\omega]).
$$
Stoga
$$
B(t)=H(0)+\int_0^t\frac{P'-D'}{2Z^2}\,dr
=H(t)+4\int_0^t H^2Z\,dr.
$$
Svi doprinosi ostaju potpisani prije zbrajanja. Na periodičkom jednodimenzijskom smičnom toku $Z=Z_0e^{-2\nu k^2t}$ vrijedi $B=\nu k^2(1/Z-2/Z_0)$, pa pozitivan B ne znači rast. Primjenjivati §4 samo na stvarne prve rekordne prijelaze. Prostorna i vremenska konvergencija moraju biti odvojene; fizički rezidual rastava P' ne smije se odbaciti. Otvorena meta je uniformna gornja ograda $B_n\le C(u_0,\nu,T)n^2\log(n+1)$ na istoj putanji. Nije dokazana. Ovaj zapis je istraživački, ne proof memory.

GENESIS: prioritet §4 i ova lema. CORE: potpisana kumulativna ograda. NEMESIS: protuprimjeri i smični kontrolni tok. CAPTURE: prvi rekord, tlak, istezanje, viskoznost i rezidual. NHC: neovisna provjera znakova, normiranja, repova i pretpostavki. Bez univerzalnog zaključka iz konačne kampanje.
