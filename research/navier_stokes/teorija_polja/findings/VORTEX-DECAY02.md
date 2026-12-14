# VORTEX-DECAY02 · Koliko dugo može rasti lokalni vrh?

14. 12. 2026. · [Programi i provjere](../evidence/VORTEX-DECAY02/) · [Početna bilanca](VORTEX-DECAY01.md) · [Početno polje](RAW-SHELL-NS03.md)

**U promatranom pokusu dogodile su se dvije stvari.** U intervalu od 0,490 do 0,495 promijenilo se mjesto najveće uzorkovane vrtložnosti. Potom je vrtložnost na istoj čestici porasla s 18,204 u 0,50 na 20,490 u 0,68. U tom razdoblju mjera jake vrtložnosti $Z_{12}$ pala je 52,21 %, a ukupna kinetička energija 27,79 %. Usporavanje i zaustavljanje rasta najvećim dijelom objašnjava povećanje lokalnog viskoznog gubitka. Rastezanje se održalo blizu početne razine.

![Dvije čestice i dva doprinosa rastu](../evidence/VORTEX-DECAY02/DECAY02.svg)

## 1. Što se mijenja na jednoj čestici

Neka je $X'=u(X,t)$, $A_{ij}=\partial_j u_i$, $S=(A+A^\top)/2$, $\omega=\nabla\times u$, $\rho=|\omega(X,t)|$, $\xi=\omega/\rho$ za $\rho>0$. Točka nad simbolom je materijalna derivacija $D_t=\partial_t+u\cdot\nabla$. Polje je nestlačivo i bez vanjske sile. Iz $\dot\omega=A\omega+\nu\Delta\omega$ slijedi

$$
\gamma=\frac{\dot\rho}{\rho}=\alpha-d,\qquad
\alpha=\xi^\top S\xi,\qquad d=-\nu\frac{\xi\cdot\Delta\omega}{\rho}.
$$

Lokalno $d$ može biti negativan jer difuzija može unositi vrtložnost. U prostornom maksimumu $\rho$ vrijedi $d=\nu|\nabla\xi|^2-\nu\Delta\rho/\rho\ge0$. Na izračunanoj Fourierovoj putanji mjerimo i $R=\gamma_N-\alpha+d$ zbog projekcije. $\gamma_N$ se računa izravno iz desne strane Galerkinova sustava.

U prvom polju NS03, $u_0=(0{,}12\cos(3y+2z),\sin(7x),2\cos(5x+5y))$, $\nu=0{,}01$, uvedimo faze $(a,b,c)=(3y+2z-\pi/2,7x,5x+5y-\pi/2)$ na torusu. U odnosu na svaki kut iz $\{0,\pi\}^3$ početna brzina je neparna. Invarijantnost jednadžbe na središnju inverziju i jedinstvenost glatkog rješenja čuvaju neparnost. Svako takvo središte je točno mirujuća materijalna čestica, a njezin gradijent brzine može biti velik.

Prva praćena čestica je kut 7, $(\pi,\pi,\pi)$, druga kut 4, $(\pi,0,0)$. Svaki predstavlja više ekvivalentnih točaka fizičkog torusa. Brojevi ispod su za rez kao na $256^3$ i $\Delta t=0{,}005$.

| t | Prva $\rho$ | Druga $\rho$ | Rastezanje druge $\alpha$ | Gubitak druge $d$ | $Z_{12}$ |
|---:|---:|---:|---:|---:|---:|
| 0,40 | 20,384 | 15,524 | 3,268 | 1,414 | 2,978 |
| 0,50 | 17,857 | 18,204 | 3,351 | 2,057 | 1,610 |
| 0,60 | 14,515 | 20,017 | 3,364 | 2,774 | 0,880 |
| 0,68 | 11,688 | 20,490 | 3,315 | 3,321 | 0,770 |
| 0,80 | 7,986 | 19,433 | 3,114 | 3,976 | 0,541 |

Od 0,50 do 0,68 porast $d$ je 1,26455, a pad $\alpha$ je 0,03611. Prvi doprinos objašnjava oko 97,2 % pada razlike $\alpha-d$ između tih krajnjih trenutaka. To nije postotak nestale energije. Integrali $\alpha$, $d$, $R$ redom su 0,603900, 0,485586 i −0,00000946. Stvarni logaritam porasta je 0,118306, razlika prema trapeznoj kvadraturi oko 0,00000185.

Od 0,50 do 0,68 maksimum na mreži faza podudara se s drugom česticom u svakom uzorku do $3\cdot10^{-14}$. Neposredno prije prijelaza najveća vrijednost bila je malo izvan prvog kuta. Točne lokacije neprekidnog prostornog maksimuma u svim trenucima nisu certificirane.

**Susjedne čestice.** U vremenu 0,50 postavili smo oko drugog središta po 14 čestica na trima udaljenostima, u šest osnih i osam dijagonalnih smjerova. Integrirana je njihova stvarna putanja uz Fourierovo vrednovanje brzine i kubnu Hermiteovu interpolaciju u vremenu. U svih 42 slučaja $\rho(0{,}68)>\rho(0{,}50)$. Postoje simetrični parovi pa to nisu 42 neovisna statistička uzorka. Na radijusu 0,05 porast je bio od 10,40 % do 23,52 %, a uzorkovani vrhovi unutar promatranog prozora od 0,660 do 0,715. Rezultat se odnosi na susjedstvo odabrane točke. Ne daje identitet cijele vrtložne cijevi.

## 2. Uvjetna ograda trajanja i visine jednog rasta

Na intervalu rasta počevši od $t_0$ neka su $\rho_0>0$, $\gamma_0>0$ i za cijeli rast do prvog zastoja neka vrijedi

$$
\ddot\rho\le -\eta\rho^3,\qquad \eta>0 .
$$

Ovo je provjerljiva pretpostavka. Omjer $\chi=-\ddot\rho/\rho^3$ je bezdimenzijski. Množenjem s $2\dot\rho$ slijedi da $\dot\rho^2+\eta\rho^4/2$ ne raste. Uz to je $\dot\gamma=\ddot\rho/\rho-\gamma^2\le-\eta\rho_0^2-\gamma^2$. Integracijom uz $a=\rho_0\sqrt\eta$ dobivamo

$$
\boxed{\rho_{\rm vrh}\le\rho_0\left(1+\frac{2\gamma_0^2}{\eta\rho_0^2}\right)^{1/4}},
\qquad
\boxed{t_{\rm vrh}-t_0\le \frac{1}{a}\arctan\frac{\gamma_0}{a}}.
$$

Vrijeme je ograničeno pod pretpostavkom da glatko rješenje i nejednakost traju do zastoja ili izračunanog roka. Za $t_0=0{,}50$ i probnu vrijednost $\eta=1/80$ desne strane daju vrh do 21,1121 i vrijeme do 0,7784 u simulaciji s najvišim rezom. Izračunani vrh je 20,48994 i interpolirana nula $\gamma_N$ je na 0,67918. Omjer je ispitan u vremenskim uzorcima, bez intervalnog dokaza između njih. Vrijednost $\eta$ je istraživački izbor nakon uvida u grublje putanje. Ovo nije slijepa prognoza.

## 3. Odakle dolazi usporavanje

Za puni operator označimo $H=\nabla^2p$. Iz $\dot A=-A^2-H+\nu\Delta A$ i komutatora materijalne derivacije s Laplaceovim operatorom slijedi

$$
\ddot\omega=-H\omega+\nu\mathcal V,
$$

$$
\mathcal V=2(\Delta A)\omega+2A\Delta\omega+
2\sum_i(\partial_i A)\partial_i\omega-(\Delta u\cdot\nabla)\omega
-2\sum_{ij}S_{ij}\partial_{ij}\omega+\nu\Delta^2\omega .
$$

Doista, $\dot{\Delta\omega}=\Delta\dot\omega-(\Delta u\cdot\nabla)\omega-2\sum_{ij}S_{ij}\partial_{ij}\omega$. U razvoju $\dot{A\omega}$ poništavaju se dva člana s $A^2\omega$. Diferenciranje norme daje

$$
\frac{\ddot\rho}{\rho}=|\dot\xi|^2-\xi^\top H\xi+\frac{\nu}{\rho}\xi\cdot\mathcal V.
$$

U ovim središtima $\nabla\omega=0$ zbog simetrije. U 0,68 doprinos okretanja smjera je +0,07582, tlaka +12,77644, a zbroj viskoznih članova −20,28496. Ukupno je −7,43270. U ovom trenutku tlačni doprinos podupire rast, a viskozni ga članovi nadjačavaju. Pojedini viskozni članovi imaju oba predznaka.

Izraz s tlakom računa se za trenutačni trigonometrijski polinom iz $\Delta p=-\mathrm{tr}(A^2)$ s dovoljno velikom mrežom za cijelu kvadratnu konvoluciju. Odvojeno računamo drugu derivaciju samog konačnog sustava $\ddot v=DF_N(v)F_N(v)$. Simetrična razlika desne strane u smjeru $F_N(v)$ algebarski je točna za kvadratni polinom u egzaktnoj aritmetici. Puna i projicirana derivacija mogu se razlikovati. U 0,68 puni i projicirani $\chi$ su 0,017704 i 0,017686 na najvišem rezu, ali 0,024071 i 0,017707 na rezu $128^3$. Za zaključke o drugim derivacijama gruba mreža nije bila dovoljna.

## 4. Točan 3D protuprimjer obveznom usporavanju

Nije dopušteno pretpostaviti $\chi\ge\eta>0$ uvijek kad raste najjača vrtložnost. Čak ni $\chi\ge0$ ne vrijedi općenito. Na torusu izaberimo

$$
u_0=(\tfrac1{10}\sin z,\sin x,\sin(y-x)),\qquad \nu=\tfrac1{100}.
$$

Ovo polje ima nultu divergenciju i ovisi o sve tri koordinate. Vrtložnost je $(\cos(y-x),\cos(y-x)+\tfrac1{10}\cos z,\cos x)$. Globalni maksimum njezine norme ima kvadrat $321/100$ i postiže se u četiri točke, izražene u jedinicama $\pi$, $(0,0,0),(0,1,1),(1,0,1),(1,1,0)$. U svakoj su točki zasebno koordinate $(y-x,z,x)$ na vrhu kosinusa po apsolutnoj vrijednosti. U tim nezavisnim koordinatama Hesseova matrica kvadrata norme je dijagonalna i negativno definitna. Središnja inverzija održava te točke stacionarnima. Po glatkoći i kompaktnosti neko kratko vrijeme maksimum ostaje među njima.

U ishodištu izravnim izvodom iz početnog polja dobivamo

$$
\omega=(1,11/10,1),\quad
\dot\omega=(2/25,979/1000,9/100),\quad
\ddot\omega=(-127/7500,-25877/300000,-2177/30000).
$$

Za račun se piše $\widehat u_k=i b_k$ i $Q_k(b,c)=\sum_{p+q=k}(b_p\cdot q)\Pi_k c_q$. U trenutku nula vrijedi $b'=Q(b,b)-\nu|k|^2 b$ i $b''=Q(b',b)+Q(b,b')-\nu|k|^2 b'$. Uključeni su svi izlazni modovi obiju derivacija. Materijalna i obična vremenska derivacija u tim središtima se poklapaju jer ista čestica miruje za sva razmatrana vremena.

U prve dvije točke nalazimo

$$
\frac{\dot\rho}{\rho}=\frac{12469}{32100}>0,\qquad
\frac{\ddot\rho}{\rho}=\frac{32550457}{343470000}>0.
$$

U posljednje dvije prva stopa je $-13531/32100$. Zato se na početku izdvajaju upravo dvije rastuće točke i obje se u kratkom otvorenom vremenskom intervalu ubrzavaju. Njihov maksimum je konveksan na dovoljno kratkom intervalu. Periodičko skaliranje $u_m(x,t)=m u(mx,m^2t)$ za cijeli $m$ također daje proizvoljno velike početne vrhove. To mijenja početne podatke. Ovaj protuprimjer pobija samo obvezno usporavanje, ne regularnost.

[Provjerivač s razlomcima](../evidence/VORTEX-DECAY02/example02.py) · [Sve početne derivacije](../evidence/VORTEX-DECAY02/example02.json)

## 5. Uvjet za nastavak koji dopušta nalete ubrzanja

Pretpostavimo glatko rješenje na svakom kompaktnom dijelu $[0,T)$, $T<\infty$, na $\mathbb R^3$ ili periodički, s dovoljno glatkim početnim podatkom konačne energije i enstrofije. Na svakoj materijalnoj putanji iz oznake $a$ stavimo

$$
r=\sqrt{h^2+|\omega|^2},\qquad
F=(r^4+2\dot r_+^2/\eta)^{1/4},\qquad h,\eta>0,
$$

gdje $\dot r_+=\max(\dot r,0)$. Odaberimo $h$ fiksan i pretpostavimo $\sup_a F(a,0)=F_0<\infty$, što vrijedi za glatke periodičke podatke i za Schwartzove podatke. Ova zamjena uklanja dijeljenje nulom. Za rast vrijedi egzaktno

$$
\frac{d}{dt}\log F=\frac{\dot r(\ddot r+\eta r^3)}{\eta r^4+2\dot r^2}
\quad(\dot r>0).
$$

Za $\dot r\le0$ derivacija je $\dot r/r$. Uz $z=\dot r/r^2$ i $z/(\eta+2z^2)\le1/(2\sqrt{2\eta})$ dobivamo

$$
\log \frac{F(a,t)}{F(a,0)}
\le B(a,t)=\frac{1}{2\sqrt{2\eta}}
\int_0^t {\bf 1}_{\dot r>0}
\left[\frac{\ddot r}{r^2}+\eta r\right]_+\,d\tau.
$$

Za račun bez diferenciranja singularne norme vrijedi $r\dot r=\omega\cdot\dot\omega$ i $r\ddot r=|\dot\omega|^2+\omega\cdot\ddot\omega-\dot r^2$. Desna se strana može razviti u članove iz odjeljka 3. Velike vrijednosti $B$ mogu se pojaviti na malom dijelu putanja.

**Dovoljan je sljedeći uvjet na volumenu početnih oznaka.** Za neke $p>3/2$, $C<\infty$ i sve dovoljno velike $s$ neka vrijedi

$$
\sup_{t<T}|\{a:B(a,t)>s\}|\le C e^{-p s}.
$$

Dokaz. Materijalni tok čuva volumen. Iz $\rho\le F_0 e^B$ slijedi $|\{\rho(t)>K\}|\le C(F_0/K)^p$ za dovoljno velike $K$, jednoliko u vremenu. Integracijom po razinama dobivamo $\int_{\rho>K}\rho^{3/2}\le C' K^{3/2-p}\to0$. U jednadžbi enstrofije član rastezanja na tom skupu ograničen je s

$$
\|\rho{\bf1}_{\rho>K}\|_{3/2}\|S\|_6\|\omega\|_6
\le C''\|\rho{\bf1}_{\rho>K}\|_{3/2}\|\nabla\omega\|_2^2.
$$

Posljednja nejednakost slijedi iz Soboljevljeve nejednakosti i Plancherela, a periodički $S$ i $\omega$ imaju srednju vrijednost nula. Odabirom dovoljno velikog fiksnog $K$ ovo se apsorbira u viskoznost. Na ostatku je doprinos najviše $K\|S\|_2\|\omega\|_2\le K\|\omega\|_2^2$. Gronwall i lokalna teorija u $H^1$ daju nastavak. Time je dokazana implikacija uz pretpostavljeni uvjet na volumenu.

**Otvoreno ostaje upravo dokazati tu procjenu iz dinamike.** Prebrojavanje nekoliko putanja ne daje gornju ogradu volumena. Za $\eta=1/80$, $h=1$ na osam središta u [0,40, 0,80] najveća razlika između promjene $\log F$ i trapeznog integrala potpisane derivacije u četiri izračuna manja je od 0,00016. To provjerava račun na uzorcima. 

### Dodatna provjera na 512 prostorno raspoređenih putanja

Uz iste $h$ i $\eta$ izabrano je 512 pseudonasumičnih, ravnomjerno raspoređenih oznaka na faznom torusu u vremenu 0,38 (sjeme 14122026). Linearna preslika faza ima konstantan broj listova, pa je to odgovarajuća distribucija za volumensko uzorkovanje ovog polja. Na oba reza koriste se iste oznake. Računa se prirast $B$ samo od 0,40 do 0,80. Brzina se duž putanje vrednuje Fourierovom sumom, a derivacije regulariziranog iznosa iz pet vremenskih uzoraka. Pragovi su dijagnostički.

| Rez | $B>1$ | $B>2$ | $B>4$ | $B>8$ |
|---|---:|---:|---:|---:|
| 128³ | 59 | 36 | 17 | 2 |
| 160³ | 60 | 33 | 17 | 1 |

Kod koraka 0,005 njih 16 od 17 iznad 4 je zajedničko. Ponovno je integrirano 36 odabranih putanja s $B>2$ na barem jednom rezu, s korakom putanje smanjenim do 0,00125. Korak NS integratora ostao je 0,005. U odabranom podskupu na oba se reza tada izdvojilo istih 17 iznad 4 i po jedna iznad 8. Najveći iznosi su 9,518 i 9,242. Na finijem prostornom rezu najveća promjena $B$ pri posljednjem prepolovljenju koraka putanje još je 0,223. Najveća pogreška integrirane logaritamske jednakosti tada je 0,0484 ili manja. Rezultati o krajnjim vrijednostima ostaju osjetljivi. Iz jednog intervala i toliko uzoraka ne može se ocijeniti asimptotska eksponencijalna ograda potrebna za dokaz.

[Uparene vrijednosti](../evidence/VORTEX-DECAY02/compare02.json) · [Gušće praćenje na 128³](../evidence/VORTEX-DECAY02/fine-lat-128-0.005.json) · [Gušće praćenje na 160³](../evidence/VORTEX-DECAY02/fine-lat-160-0.005.json)

## 6. Provjera rezolucije i ponavljanje

Tri početna vala generiraju zatvorenu cjelobrojnu mrežu $k=(7b+5c,3a+5c,2a)$, gdje su $a,b,c$ ovdje frekvencijski indeksi faza. Zbroj i razlika modova ostaju u mreži. Primjenjuje se isti izvorni rez $\max |k_i|<N/3$ na fizičke valne brojeve. U faznim koordinatama koristimo više od trostrukog najvećeg zadržanog indeksa po osi, tako da kvadratna konvolucija ne onečišćuje zadržane modove. U izračunu za $N=256$ to je FFT od $128^3$ na fazama, a ne izravna mreža od $256^3$ čvorova. Račun zadržava sve modove koje to početno polje može proizvesti unutar navedenog fizičkog reza. Za druga početna polja ta redukcija općenito ne vrijedi.

| Rez kao na | Korak | Nula stope druge čestice | Uzorkovani vrh te čestice od 0,50 do 0,80 | Najveći $\lvert R\rvert$ u [0,50, 0,68] |
|---|---:|---:|---:|---:|
| 96³ | 0,010 | 0,67208 | 20,29902 | 0,42825 |
| 128³ | 0,010 | 0,67796 | 20,47308 | 0,08942 |
| 128³ | 0,005 | 0,67796 | 20,47308 | 0,08942 |
| 160³ | 0,010 | 0,67902 | 20,47678 | 0,03023 |
| 160³ | 0,005 | 0,67902 | 20,47678 | 0,03023 |
| 192³ | 0,005 | 0,67914 | 20,49019 | 0,00152 |
| 256³ | 0,005 | 0,67918 | 20,48994 | 0,000063 |

Nula stope procijenjena je linearnom interpolacijom susjednih uzoraka. Na najvišem rezu minimum uzoraka $\chi_N$ u [0,50, 0,80] iznosi 0,014667, dok je u 0,40 samo 0,00353. Vrijednost $1/80$ zato ne pokriva ni cijeli raniji uspon iste čestice. Pri rezovima 96 i 128 rekonstruirani su izvorni fizički čvorovi za vremena 0, 0,2, 0,4, 0,5 i 0,6. Razlika u energiji, najvećoj uzorkovanoj vrtložnosti i $Z_{12}$ prema VORTEX-DECAY01 manja je od $1{,}1\cdot10^{-14}$. To je provjera konzistentnosti programa.

[Sažetak sedam integracija](../evidence/VORTEX-DECAY02/review02.json) · [Provjera integrala na osam čestica](../evidence/VORTEX-DECAY02/bursts02.json) · [Naredbe za ponavljanje](../evidence/VORTEX-DECAY02/reproduce02.sh)

Za matematički kontekst pogledati [Chae i Constantin o Hessianu tlaka za Eulerov sustav](https://arxiv.org/abs/2012.11948), [Chae o smjeru i iznosu vrtložnosti](https://ems.press/journals/rmi/articles/4744) te [Tao o lokalnoj teoriji i nastavku](https://arxiv.org/abs/1108.1165). Viskozni članovi i uvjetna procjena u ovom zapisu izvedeni su zasebno. Nije utvrđeno prvenstvo ni bezuvjetna regularnost.
