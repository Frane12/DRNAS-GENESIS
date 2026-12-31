# DRNAS | Vrtložnost, sudar svojstvenih vrijednosti i cijena obnove

Neovisna provjera od 31. prosinca 2026. • [CORE 168f8d2, MA1–MA4](https://github.com/Frane12/DRNAS-GENESIS/commit/168f8d20067d71bdfdb3148e0eaf8b47a02b3b4c) • [G1–G4](https://github.com/Frane12/DRNAS-GENESIS/commit/5dea41dfb92d0c28545fe6e55c22eb6ac315c696) • [konvencije rekorda](https://github.com/Frane12/DRNAS-GENESIS/commit/43b0a7f5a40c24a45f4e53d3a964b78ed7c45b7d)

**Rezultat.** Izvod za $C$ prolazi. Za gubitak maksimalnog poravnanja dobiva se slaba jednadžba s mjerom. Za stvarnu proizvodnju $P$ dobiva se glatki potpisani saldo bez izbora svojstvene linije. Na svakom bloku s omeđenim prosječnim satom izlazi strogo veća nužna cijena od $\log 2$ za veličinu definiranu u (15). Neovisna opća gornja ograda ostaje otvorena. Rezerva $3D_3/4$ nije korištena. Repozitorij je samo čitan.

## 1. Dvije jednadžbe bez jaza

Radimo na glatkom prefiksu neforsirane nestlačive 3DNS na $\mathbb R^3$, uz dovoljnu integrabilnost za navedene integracije po dijelovima. Puni tlak je kanonski, $-\Delta p=q=\operatorname{tr}[(\nabla u)^2]$. Uzimamo $(\nabla u)_{ij}=\partial_j u_i$, $S=\mathrm{sym}\nabla u$, $A=\mathrm{skew}\nabla u$, $H=\nabla^2p$, $D_t=\partial_t+u\cdot\nabla$, $L=D_t-\nu\Delta$. Pišemo $w=\omega$, $r=|w|$, $b=Sw$, $C=w\times b$, $s=w\cdot b$. Indeks $i$ ponovljen u gradijentnim članovima zbraja se.

Iz gradijenta jednadžbe brzine i iz rotora slijede
$$
LS=-S^2-A^2-H,\qquad Lw=b,\qquad Av=\tfrac12 w\times v .
$$
Stoga su $Aw=0$ i
$$
Lb=(-S^2-A^2-H)w+S^2w-2\nu(\partial_iS)\partial_iw
=-Hw-2\nu(\partial_iS)\partial_iw . \tag{1}
$$
Ponovnom primjenom pravila produkta, $b\times b=0$, pa
$$
\boxed{LC=-w\times Hw-2\nu w\times[(\partial_iS)\partial_iw]
-2\nu\,\partial_iw\times\partial_i b .} \tag{2}
$$
Ovo je polinomski identitet i pri $w=0$. Nema singularne podjele. U zadnjem članu treba zadržati i $\partial_iw\times S\partial_iw$. Nestala je čista kvadratna proizvodnja deformacije u (1). Pritisak i gradijenti ostaju dinamički vezani uz isto polje. U $L(|C|^2/2)=C\cdot LC-\nu|\nabla C|^2$ prvi član nema utvrđen predznak.

Za usporedbu s ranijim radovima, na $r>0$ vrijedi $C=r^2\chi$ u oznakama [Galanti, Gibbon i Heritage (1997), §3, (34)–(45)](https://www.ma.imperial.ac.uk/~jdg/GGHnonlin.pdf). Nema tvrdnje o povijesnom prvenstvu poništenja.

## 2. Koja je linija odabrana?

Neka je $\lambda=\lambda_{\max}(S)$, $M=\lambda I-S$, $d=w^TMw=\lambda r^2-s$. Ako je $r=0$, tada su $d=C=0$, a smjer nije određen. Za $r>0$ pišimo $\xi=w/r$, $\alpha=\xi^TS\xi$. Kad $C=0$, preostale dvije vrijednosti su
$$
\frac{-\alpha\pm\sqrt{2\operatorname{tr}(S^2)-3\alpha^2}}2 .
$$
To slijedi iz traga nula i zbroja kvadrata. Zato vrijedi
$$
\boxed{d=0\iff C=0,\quad\alpha\ge0,\quad 6\alpha^2\ge\operatorname{tr}(S^2).} \tag{3}
$$
Za $C=0$, obrat predznaka u uvjetu na $\alpha$ uz isti kvadratni test daje minimum. Stroga suprotna kvadratna nejednakost označava srednju vrijednost. Jednakost u kvadratnom testu uključuje sudar, a $S=0$ cijeli prostor. Test se može pisati polinomski sa $s\ge0$, $6s^2\ge r^4\operatorname{tr}(S^2)$.

**Blizu poravnanja.** Neka je $\beta$ najveća svojstvena vrijednost kompresije $S$ na $\xi^\perp$, $\delta=\beta-\alpha$, $c=|C|/r^2$. Rayleighov kvocijent na $\xi$ i na okomitoj ravnini daje donju granicu. Za gornju se donji blok matrice zamijeni s $\beta I$ i koristi norma izvanblokovnog vektora $c$:
$$
\delta_+\le d/r^2\le\frac{\delta+\sqrt{\delta^2+4c^2}}{2}\le\delta_++c . \tag{4}
$$
Ograda je točna pri $C=0$ i ne pojačava pogrešku faktorom inverznog jaza.

## 3. Veza s MA1–MA4 i prijelaz kroz sudar

Na karti jednostavnog vrha biramo lokalni jedinični $e$. Neka su $T=e\otimes e$, $C_S=\sum_i\partial_i e^TM\partial_i e$. Iz $Me=0$ dobivamo $M\partial_i e=(\partial_iS-\partial_i\lambda I)e$, pa je $L\lambda=T:LS-2\nu C_S$. U $L(\lambda r^2-s)$ algebarski član je $-|Mw|^2$ jer $2MS-\lambda^2I+S^2=-M^2$. Dobiva se MA1, odnosno (5) niže s $\mu=2 C_S\,dx\,dt$. Za $w=a e$ vrijedi $(\partial_iM)w=-aM\partial_i e$, pa nastaje točno MA2,
$$
Ld=-2\nu\sum_i(\partial_iw-a\partial_i e)^TM(\partial_iw-a\partial_i e).
$$
To nije obvezno strogo negativno. Na otvorenom području poravnanja kvadrat nestaje.

Za $P_e=I-T$, $a=e\cdot w$, $h_e=P_e w$, projekcija $L(Se)=L(\lambda e)$ daje
$$
M P_eLe=-P_e(A^2+H)e-2\nu P_e(\partial_iS-\partial_i\lambda I)\partial_i e.
$$
Budući da je $P_e Lh_e=S h_e-aP_eLe+2\nu(\partial_i a)\partial_i e$, slijedi MA3 nakon inverzije samo na okomitoj ravnini. Provjera MA4 izravno iz (2) na otvorenom prostoru-vremenu gdje je $b=\alpha w$, $r>0$, daje
$$
P_\xi[Hw+2\nu(\partial_iS-\partial_i\alpha I)\partial_iw]=0,\qquad
P_\xi=I-\xi\otimes\xi .
$$
Uvrštavanje $w=ae$, $\alpha=\lambda$, daje $P_eHe=-2\nu P_e(\partial_iS-\partial_i\lambda I)\partial_i e-2\nu M(\partial_i\log|a|)\partial_i e$, upravo MA4. Verzija s $\alpha$ vrijedi i pri promjeni poretka na otvorenom području poravnanja. Samo $C=0$ u točki ne daje $LC=0$.

**Slaba verzija MA1.** Neka je sada $T$ ortogonalni projektor na cijeli vršni svojstveni prostor podijeljen njegovom dimenzijom. Postoji nenegativna lokalno konačna mjera $\mu=\Delta_x\lambda-T:\Delta_x S$ za koju distribucijski vrijedi
$$
\begin{aligned}
Ld={}&-|Mw|^2+r^2 T:(-A^2)+w^THw-r^2 T:H-\nu r^2\mu\\
 &-2\nu\sum_i(\partial_iw)^TM\partial_iw
 -4\nu\sum_i(\partial_iw)^T(\partial_i M)w .
\end{aligned}\tag{5}
$$
Ovdje su obične gustoće identificirane s mjerama prema $dx\,dt$. U dokazu uzmi $\lambda_\epsilon=\epsilon\log\operatorname{tr}\exp(S/\epsilon)$. Razlika od maksimuma leži između 0 i $\epsilon\log3$. Gradijent po matrici je $T_\epsilon=e^{S/\epsilon}/\operatorname{tr}e^{S/\epsilon}\to T$ točkasto. Konveksnost slijedi, primjerice, iz varijacijske formule $\lambda_\epsilon=\sup_{B\ge0,\operatorname{tr} B=1}(B:S-\epsilon\operatorname{tr} B\log B)$, dobivene dijagonalizacijom i skalarnom optimizacijom. Stoga je $\Delta_x\lambda_\epsilon-T_\epsilon:\Delta_xS\ge0$. Distribucijska granica je pozitivna, dakle mjera. Prve derivacije konvergiraju lokalno u svakom konačnom $L^p$ po dominiranoj konvergenciji. Slijedi $L\lambda=T:LS-\nu\mu$, a $T:S^2=\lambda^2$. Produkt s glatkim $r^2$ daje (5). Na jednostavnoj karti mjera već sadrži uobičajenu zakrivljenost. Samo singularni dio je moguć dodatak pri sudaru.

Za svaki glatki prostorno kompaktno poduprti test $\varphi$ i bilo koji od salda $LF=G$ koristimo
$$
[\int\varphi F]_{t_0}^{t_1}=\iint \varphi G+\iint F(D_t\varphi+\nu\Delta\varphi).
$$
Mjerni član čita se kao uparivanje. Granice vremena uzimaju se tragovima. Nema izostavljenog rubnog toka.

## 4. Fizički sudar pri kojem se $C$ ne mijenja

U cilindričnim koordinatama $\rho,\theta,z$ uzmi $f=b_0+k(\rho-1)^2/2$, $c,k>0$, $b_0>3\nu/2$. Na platou oko $(1,0)$ neka je
$$
u_\rho=\rho f+cz,\quad u_\theta=0,\quad
u_z=-(2f+\rho f')z-cz^2/(2\rho)-c(\rho-1).
$$
Funkcija struje $\psi=-\rho^2 fz-c\rho z^2/2-c(\rho^3/3-\rho^2/2)$ uz $u_\rho=-\psi_z/\rho$, $u_z=\psi_\rho/\rho$ omogućuje gladak kompaktan rez dalje od osi. Lokalna jedinstvenost i simetrija čuvaju osnosimetričnost bez vrtložne komponente brzine. Zato je $C\equiv0$ i u kratkom stvarnom vremenu.

Na $z=0$ deformacija je dijagonalna s vrijednostima $f+\rho f',f,-2f-\rho f'$. Blizu središta su prve dvije najviše. Za $\rho<1$ azimutalna linija je maksimalna, za $\rho>1$ srednja i još uvijek ima pozitivan $\alpha$. U središtu je $w_\theta=2c$, $\Delta r=-c$, $|\nabla\xi|^2=1$, $D_t r=c(2b_0-3\nu)>0$.

Neka je $\gamma$ veća meridionalna vrijednost minus azimutalna. Meridionalna je jednostavna u vlastitom bloku. U središtu je $\nabla_{\rho,z}\gamma=(k,-c)$, pa se ploha sudara nastavlja i u kratko pozitivno vrijeme. Tu je $d=r^2\gamma_+$, stoga $Ld$ ima singularni dio $-\nu r^2|\nabla_x\gamma|^2\delta(\gamma)$. Formula MA1 primijenjena samo s obje strane izostavila bi taj član.

## 5. Zajednički saldo proizvodnje i tlaka

Definiramo $Z=\frac12\int r^2$, $P=\int s$, $D_m=\int|\nabla r|^2$, $D_d=\int(|\nabla w|^2-|\nabla r|^2)$, $D=D_m+D_d$. Tada $Z'=P-\nu D$ i
$$
Z'=\int\lambda r^2-\int d-\nu D_m-\nu D_d .
$$
To je G1. Lokalni zajednički saldo iz (1) je
$$
L(\lambda r^2-d)=Ls=|b|^2-w^THw
 -2\nu\sum_i(\partial_iw)^TS\partial_iw
 -4\nu\sum_i w^T(\partial_i S)\partial_i w . \tag{6}
$$
Mjera iz (5) poništava se između idealnog rada i gubitka. Na $r>0$ vrijedi $|b|^2=(s^2+|C|^2)/r^2$, uz vrijednost nula na nulama. Tako je vidljiv i dio proizvodnje koji ostaje pri $C=0$.

**Dodatno prostorno poništenje.** Neka je $F=(w\cdot\nabla)w=\nabla(r^2/2)-w\times\operatorname{curl}w$. Tada
$$
2\int w^T(\partial_i S)\partial_iw
=-\int w^T\Delta S\,w=\int \Delta u\cdot F=0 . \tag{7}
$$
Zadnja jednakost koristi $\Delta u=-\operatorname{curl}w$ i integraciju gradijenta protiv solenoidalnog polja. S lokalnim rezom ostaju rubni članovi i (7) se ne smije koristiti bez njih.

Pišimo $B=\int|b|^2$, $\mathcal H=\int w^THw$, $M_1=\int\sum_i(\partial_iw)^TS\partial_iw$, $N_1=\int\sum_{ij}S_{ij}\partial_iw\cdot\partial_jw$, $V=\int|\Delta w|^2$. Dobivamo
$$
\boxed{P'=B-\mathcal H-2\nu M_1 .} \tag{8}
$$
Kako je $D'/2=M_1-N_1-\nu V$ po deriviranju vrtložnosti i (7), može se koristiti i
$$
\boxed{(P+\nu D)'=B-\mathcal H-2\nu N_1-2\nu^2 V .} \tag{9}
$$
To su alternativni saldi. Član $V$ ostaje u identitetu, bez ikakve apsorpcije. Za ostatak dokaza dovoljna je (8).

## 6. Jedna geometrijska cijena za dva rada

Na $r>0$ imamo $\xi\cdot\nabla r=-r\operatorname{div}\xi$ i
$$
|F|^2=r^4[(\operatorname{div}\xi)^2+|(\xi\cdot\nabla)\xi|^2]
\le 2 r^4|\nabla\xi|^2 .
$$
U bazi s $\xi=e_3$ treći red $\nabla\xi$ je nula. Kvadrat traga prva dva dijagonalna elementa košta najviše dvostruki zbroj njihovih kvadrata, a treći stupac je zaseban. Time je dokazano $|F|\le\sqrt2\,r\sqrt{|\nabla w|^2-|\nabla r|^2}$ gotovo svuda, uz standardne Soboljevljeve derivacije na nulama.

Neka je $C_0$ konstanta za $\|v\|_6\le C_0\|\nabla v\|_2$ na $\mathbb R^3$. Budući da su $P=-\int u\cdot F$, $\mathcal H=-\int\nabla p\cdot F$, za realne $a,b_1$ primijenimo Hölder s eksponentima $6,3,2$ na $a u+b_1\nabla p$, $r$ i korijen usmjerenog gubitka. U homogenoj $H^1$ normi vrijedi ortogonalnost
$$
\|\nabla(a u+b_1\nabla p)\|_2^2=2Za^2+b_1^2\|q\|_2^2 .
$$
Koristimo $\|r\|_3\le(2Z)^{1/4} C_0^{1/2}D_m^{1/4}$. Optimizacija po oba koeficijenta daje
$$
\boxed{\frac{P^2}{2Z}+\frac{\mathcal H^2}{\|q\|_2^2}
\le 2C_0^3(2Z)^{1/2}D_m^{1/2}D_d .} \tag{10}
$$
Kada je $q=0$, odgovarajući rad je nula i član se izostavlja. Nulto polje je trivijalno. Ista jednadžba (8) zadržava predznak $\mathcal H$. (10) je ograda, bez dodavanja novoga rada. Daje i izravnu gornju procjenu
$$
P'\le B-2\nu M_1+\|q\|_2
\sqrt{2C_0^3(2Z)^{1/2}D_m^{1/2}D_d-P^2/(2Z)} .
$$
Nije dobivena dovoljno mala konstanta za zbroj desnih strana. Posebno $B$ može ostati velik pri $C=0$.

**Visoki pojas.** Za bilo koji solenoidalni $v$ s $Z(v)\le R$ definiraj
$$
y=\nu^3 Q(v)/R^3,\quad m=\nu^4D_m(v)/R^3,\quad
d_*=\nu^4D_d(v)/R^3,\qquad Q(v)=P(v)-\nu D(v).
$$
Iz dijela (10) za $P$ slijedi
$$
y\le K m^{1/4}d_*^{1/2}-m-d_*\le B_0 d_*^{2/3}-d_*,
\quad K=2^{5/4}C_0^{3/2},\quad B_0=3(K/4)^{4/3}.
$$
Druga nejednakost je maksimum po $m\ge0$. Posebno
$$
d_*\ge c_0(y_+)^{3/2},\qquad c_0=B_0^{-3/2} . \tag{11}
$$
Za $v_j=P_{>K_j}u$ na $I_j=[t_j,t_{j+1}]$, $R_j=Z(t_j)$, $R_{j+1}=2R_j$ prvi dosezi, uzmi $R=2R_j$, $L_j^0=R_j^2|I_j|/\nu^3$. Za $S_j=\int_{I_j}Q(v_j)\,dt/R_j$ iz (11) i Höldera dobivamo
$$
 B_j^{\rm ideal}-S_j\ \ge\frac{\nu}{R_j}\int_{I_j}D_d(v_j)\,dt
 \ \ge\frac{c_0(S_j)_+^{3/2}}{2^{3/2}\sqrt{L_j^0}}. \tag{12}
$$
Doista, u vremenu $d\tau=R^2dt/\nu^3$ interval ima duljinu $4L_j^0$, $\int y\,d\tau=S_j/2$ i lijevi viskozni integral je $2\int d_*\,d\tau$. Nema filtrirane jednadžbe bez komutatora. Ovo je globalna prostorna ocjena. Ne lokalizira cijenu u cilindru G3. Ako je $S_j\to1$ i $L_j^0$ omeđen, dobiva se uniformna cijena izravno, bez analitičnosti. Za neomeđene satove vidljiv je točan gubitak u ovoj procjeni.

## 7. Potpisana kumulativna kompenzacija na jednoj putanji

Na cijeloj povijesti neka je $R(t)=\max_{s\in[t_0,t]}Z(s)$. Skoro svuda $R'=1_{\{Z=R,\ Z'>0\}} Z'$. Definiraj
$$
d\tau=\frac{R^2}{\nu^3}dt,\quad
h=\frac{\nu^3 R'}{R^3},\quad
k=\frac{\nu^4 D}{R^3}=m+d_*,\quad f=\frac{\nu^3 P}{R^3},\quad
\mathcal Q=\frac{\nu^6}{R^5}(B-\mathcal H-2\nu M_1).
$$
Ovdje $m,d_*$ označavaju puno polje s trenutačnim $R$. Kad $h>0$, vrijedi $f=h+k$ i $d_*\ge c_0 h^{3/2}$. Drugdje je $h=0$ i $\mathcal Q$ ostaje u cijelosti. Po (8)
$$
\boxed{\frac{df}{d\tau}=\mathcal Q-3h^2-3hk .} \tag{13}
$$
Za blok od $n$ potpunih rekordnih intervala od $t_a$ do $t_{a+n}$ uvedi
$$
\mathcal L=\int \frac{Z^2}{\nu^3}\,dt,\quad
\mathcal I=\frac13\int\mathcal Q\,d\tau
=\frac{\nu^3}{3}\int\frac{B-\mathcal H-2\nu M_1}{R^3}\,dt,\qquad \ell=\log2 .
$$
Sat $\mathcal L$ pokriva mjeru skupa $\{h>0\}$ u vremenu $\tau$ jer je tamo $Z=R$. Iz $\int h\,d\tau=n\ell$, Cauchyja i Höldera izlazi
$$
\boxed{\mathcal I=\frac{f_{\rm kraj}-f_{\rm početak}}3
 +\int(h^2+hk)\,d\tau
\ \ge\ \frac{\Delta f}{3}+\frac{(n\ell)^2}{\mathcal L}
 + c_0\frac{(n\ell)^{5/2}}{\mathcal L^{3/2}} .} \tag{14}
$$
**Pojačanje u trenucima rasta rekorda.** Na $\{h>0\}$ imamo $Z=R$, $m>0$. Neka je
$$
\pi_p^2=\frac{\nu^6}{R^6}\,\frac{2Z\,\mathcal H^2}{\|q\|_2^2}
$$
uz vrijednost nula ako $q=0$. Tada (10) daje $(h+m+d_*)^2+\pi_p^2\le K^2\sqrt m\,d_*$. Minimum od $(h+m)^2/\sqrt m$ je pri $m=h/3$. Stoga na istim vremenima
$$
d_*\ge c_0 h^{3/2}+\frac{\pi_p^2}{K^2\sqrt m}.
$$
Desna strana (14) može se povećati za $\int_{\{h>0\}}h\pi_p^2/(K^2\sqrt m)\,d\tau$. Puni predznak tlaka ostaje u $\mathcal I$ čak i kada $h=0$. Ovo pojačanje procjenjuje već postojeći $h d_*$ iznutra. Ne zbraja dva neovisna troška.

Zadnji član u (14) koristi samo $h d_*$. To je dio $hk$ nastao pri deriviranju težine. Nijedan gubitak nije drugi put oduzet od $Z'$ ili $S_j$.

Na krajevima koji su prvi dosezi vrijedi $Z'\ge0$, dakle $0\le k\le f\le Kk^{3/4}$, pa $f\le K^4$. Ako početak nije prvi doseg, za fiksan početak dovoljan je konačni $f(t_a)$. Nadalje $\mathcal L\le 2\sum_{j=a}^{a+n-1} X_j$, $X_j=R_j\int_{I_j} Z\,dt/\nu^3$. Zato uz $n^{-1}\sum X_j\le M_0<\infty$ dobivamo
$$
\boxed{\mathscr R_n:=\frac{\sqrt{\mathcal L\,\mathcal I}}{n},\qquad
\liminf_{n\to\infty}\mathscr R_n
\ge \sqrt{\ell^2+\frac{c_0\ell^{5/2}}{\sqrt{2M_0}}}>\ell .} \tag{15}
$$
Granica je duž takvih blokova, s prvim dosezima na krajevima. $\mathcal I$ je pozitivna za dovoljno velike $n$ po (14). Za konačne blokove treba koristiti (14) s rubom. Alternativno (9) daje isti račun s $f+\!k$, izvorom iz (9) i $2hk$ umjesto $hk$. Te se verzije ne zbrajaju.

**Što bi zatvorilo ovu granu.** Bilo bi dovoljno dobiti neovisnu gornju ogradu $\mathcal L\mathcal I\le n^2(\log 2)^2+o(n^2)$ na neograničenom nizu takvih blokova. Ovo je novodefinirani test za derivaciju proizvodnje. Nije utvrđena jednakost s ranijim testom idealnog rada. Dokaz (15) ne daje tu gornju ogradu. Za sporije satove ostaje (14), a primjenom po jednom rekordu i zbrajanjem dobiva se, uz $\mathcal L_j=\int_{I_j} Z^2dt/\nu^3$,
$$
\mathcal I-\ell^2\sum_j \mathcal L_j^{-1}
\ \ge\ \Delta f/3+c_0\ell^{5/2}\sum_j\mathcal L_j^{-3/2}.
$$
To postavlja nužan uvjet i za dio sporih nizova. Nema opće tvrdnje o divergentnosti posljednje sume.

## 8. Kontraprimjeri s punim tlakom na cijelom prostoru

**Cijelo polje može istodobno imati $C=0$, $Z'>0$, $P'>0$ i povoljan tlak.** Neka je $\sigma=\rho^2$, $g=e^{-\sigma-z^2}$, $\psi=\rho^2(1-z)g$ i koristimo istu konvenciju funkcije struje kao u §4. Tada
$$
u_\rho=\rho[2z(1-z)+1]g,\qquad
u_z=2(1-\sigma)(1-z)g,\qquad u_\theta=0 .
$$
Polje je glatko, brzo opada i $C\equiv0$ po simetriji. Za $\nu=1/500$ egzaktni integrali su

| Veličina | Vrijednost na početku |
|---|---:|
| $P$ | $32\sqrt3\,\pi^{3/2}/243$ |
| $D$ | $1953\sqrt2\,\pi^{3/2}/32$ |
| $D_d$ | $311\sqrt2\,\pi^{3/2}/16$ |
| $B$ | $30417\pi^{3/2}/16384$ |
| $\mathcal H$ | $-97061\pi^{3/2}/143360$ |
| $M_1$ | $64\sqrt3\,\pi^{3/2}/27$ |

Slijedi $Z'=0.3088559559\ldots$, $P'=14.0161928986\ldots$, $(P+\nu D)'=14.1032584009\ldots$. Znakovi traju na kratkom intervalu po glatkoći. Stoga su i kratkovremenski integrali s pozitivnom težinom strogo pozitivni. Ovo nije primjer cijelog udvostručenja.

**Provjera tlaka.** Za $w_\theta=\rho W g$ vrijedi $\operatorname{div}F=-2\partial_\sigma(\sigma W^2g^2)$. Računa se $\mathcal H=\int(-\Delta)^{-1}q\,\operatorname{div} F$. Oba faktora prije inverzije su polinomi puta $g^2$. U Fourierovim varijablama množenje sa $\sigma,z$ prelazi u $-\Delta_{k_\perp},i\partial_{k_z}$. U Parsevalovu integralu za svaki homogeni član stupnja $l$ uz $e^{-|k|^2/4}$ faktor $|k|^{-2}$ daje omjer radijalnih momenata $1/[2(l+1)]$. Tako je dobiven puni tlak u priloženom egzaktnom računu. Ne izvodi se predznak iz samog $q$.

**Oba predznaka neograničenog $P'$ uz gotovo iste niže norme.** Za prethodno polje $U$ uzmi $u_\epsilon(x)=U(x)+\eta\epsilon^{3/5}U(x/\epsilon)$, $\eta=\pm1$. Za svaki $\epsilon>0$ ovo je jedno legalno početno polje s jednim tlakom. Dodatak teži nuli u $H^2$ jer je norma druge derivacije reda $\epsilon^{1/10}$. Zato $Z,D,P$ konvergiraju prethodnima, a $Z'>0$ za male $\epsilon$. Također $B,\mathcal H$ konvergiraju jer gradijenti konvergiraju u $L^4$ i kanonski Hessian je omeđen multiplikator iz $q\in L^2$ u $L^2$. U $M_1$ vlastiti član dodatka iznosi $\eta\epsilon^{-1/5}M_1(U)$. Miješani članovi iščezavaju. Naime, član s dvije druge derivacije dodatka i glatkim $S(U)$ je $O(\epsilon^{1/5})$, a član s jednom drugom i jednom prvom derivacijom dodatka je $O(\epsilon^{6/5})$ po promjeni varijable. Članovi linearni u dodatku također teže nuli. Stoga
$$
P'(u_\epsilon)=-2\nu\eta\epsilon^{-1/5}M_1(U)+O(1).
$$
Čak i uz $C\equiv0$ i pozitivan rast nema univerzalne točkaste kontrole $P'$ samo omeđenošću tih nižih normi. Trajanje takvog signala može se smanjivati. Primjer ne pobija moguću kumulativnu gornju ogradu na kasnim rekordima s prethodnim zaglađivanjem.

## 9. Opseg provjere

- Analitički su izvedeni (1)–(14), uključujući prijelaz kroz sudar. (15) je uvjetan rezultat za niz potpunih blokova s navedenim satom.
- Egzaktne simboličke provjere pokrivaju lokalni sudar i Gaussovo polje s kanonskim tlakom.
- Za zasebnu provjeru su na tri periodična solenoidalna polja s $|k|^2<10$ izračunati $p$ iz Poissona i $u_t$ iz izvorne jednadžbe brzine. Na mreži $25^3$ sve potrebne četverostruke frekvencijske sume stanu do 12 po osi. Najveći skalirani reziduali bili su $1.46\,10^{-14}$ za (2), $5.97\,10^{-14}$ za MA1 i $6.39\,10^{-15}$ za MA3. Za MA1 i MA3 odabrana je po jedna jednostavna točka po polju. Periodična provjera nije dokaz za $\mathbb R^3$.
- Nije provedena vremenska simulacija niza rekorda. Nije dokazana gornja ograda iz §7, isključenje grane A ili B, ni globalna regularnost. Potpuni potpisani izvor u (8) uključuje sve interakcije punog polja. Nema zasebne procjene svih trijada iz $C$.
