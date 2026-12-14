# H12 · Dvije nove ograde za istu jednadžbu pogreške

Radimo na normiranom torusu $[0,2\pi]^3$, bez sile i s nultom sredinom. Za referencu $v$, $e=u-v$, $A=-\Delta$, $N(w)=-\mathbb P(w\cdot\nabla w)$ i $f=v_t+\nu Av-N(v)$ vrijedi

$$
e_t+\nu Ae=DN(v)[e]+N(e)-f.
$$

Označimo $a=\|e\|_2$, $b=\|\nabla e\|_2$, $D=\|Ae\|_2$ i $S_w=\operatorname{sym}\nabla w$. Osnovne su procjene iz [POWER35](../RAW-STRAIN-POWER35/DERIVATION.md), [ADAPT36](../RAW-STRAIN-ADAPT36/DERIVATION.md) i [DISSIPATION40](../RAW-H12-DISSIPATION40/DERIVATION.md). Sve se primjenjuju na glatkim intervalima. Nepoznata pogreška može imati beskonačan spektar.

## 1. TRANSFER41 · Zajedničke faze deformacije

Neka je $F$ gornja ograda Frobeniusove norme $S_v$ u svim točkama i vremenima jedne ćelije. Za simetričnu matricu bez traga $S$ vrijedi $\|S\|_{op}\le\sqrt{2/3}\|S\|_F$ i $\|\operatorname{dev}(S^2)\|_F=\|S\|_F^2/\sqrt6$. Zato su istodobno valjane

$$
\|S_v\|_{\infty,op}\le G,\qquad
4\left|\int\operatorname{tr}(S_vS_e^2)\right|\le G b^2,
\qquad G=\sqrt{2/3}F .
$$

Druga nejednakost koristi $\|S_e\|_2^2=b^2/2$. Isto tako je $4|\int\operatorname{tr}(S_v^2 S_e)|\le G\|\nabla v\|_2 b$. To dopušta zamjenu ranijih koeficijenata $g$ i $\gamma g$ s $\min(g,G)$ i $\min(\gamma g,G)$ u njihovim zasebnim ulogama. Koeficijent $m$ za $S_{Av}$ zadržan je iz prethodne usporedbe. Za integralnu procjenu iz RELATIONS37 zadržana je prijašnja ograda.

### Od mreže do cijelog prostora i cijele ćelije

Na sredini ćelije $s=1/2$ koristimo [cjelobrojnu transformaciju](cube.cpp) na mreži $N=128$. Šest komponenti stvarnog simetričnog tenzora spremljeno je u tri kompleksne transformacije. Redoslijed je xx, yy, zz, xy, xz, yz. Tri posljednja kvadrata ulaze dvaput.

Neka je $F_0$ gornja ograda najveće mrežne vrijednosti, uključujući pogrešku aritmetike. Svaku prostornu točku interpoliramo po osima između susjednih čvorova, s nenegativnim težinama zbroja jedan. Težinska sredina pomaka je nula, miješani drugi momenti su nula, a svaki dijagonalni drugi moment je najviše $\pi^2/N^2$. Taylorov ostatak jedne Fourierove faze nakon linearnog člana ima modul najviše $|k\cdot\delta|^2/2$. Za solenoidalni mod vrijedi $\|\widehat S_v(k)\|_F=|k||\widehat v_k|/\sqrt2$. Ako su $v_{k,j}$ četiri Bernsteinove kontrole kubika i $v_{k,*}$ vrijednost u sredini, dobivamo

$$
F:= F_0+
\frac{\pi^2}{2N^2}\sum_k |k|^2\frac{|k||v_{k,*}|}{\sqrt2}
+\max_{0\le j\le3}\sum_k\frac{|k||v_{k,j}-v_{k,*}|}{\sqrt2}.
$$

Desnu stranu uzimamo kao ogradu. Vremenski dio slijedi iz konveksnosti Bernsteinove reprezentacije sa zajedničkim težinama. Nema pretpostavke da se maksimum nalazi na mreži.

### Računalna ograda za transformaciju

[phase.py](phase.py) računa tablicu sinusa i kosinusa uz Machinovu formulu za π i ograde alternirajućih redova. U jedinicama $T=2^{20}$ svaka komponenta faktora rotacije odstupa najviše za 1, dakle kompleksna pogreška je najviše $2/T$ nakon dijeljenja. Svaka ulazna komponenta zaokružena je prema dolje u jedinicama $U=2^{36}$. Za jednu upakiranu transformaciju zbroj apsolutnih cjelobrojnih komponenti provjeren je do $2^{41}$. Nema preklapanja ulaza jer su svi indeksi strogo unutar polovice mreže.

Na 21 razini svaki put od ulaza do izlaza ima umnožak faktora modula najviše $L=(1+2/T)^{21}$, a pogrešku umnoška najviše $L-1$. Za svaki izlaz postoji najviše $N^3-1$ unutarnjih operacija s dodatnom pogreškom manjom od 2 u cjelobrojnim jedinicama. Stoga je za pojedinu kompleksnu komponentu dovoljno

$$
\delta=(L-1)(2^{41}+8192)+L(8192+2N^3).
$$

U $F_0$ dodajemo $3\delta/U$ zbog devet komponenti Frobeniusove norme. Sve međuvrijednosti manje su od $2^{42}$ po modulu. Umnošci s faktorima do $2^{20}$ i njihovi parni zbrojevi stanu u predznačeni 64-bitni cijeli broj. Zbroj kvadrata koristi 128 bitova. Na izdvojenom maksimumu dodatno se provodi izravno zbrajanje Fourierova reda.

## 2. SELF42 · Lokalizacija kubičnog člana

Koristimo [Becknerov teorem 1](https://doi.org/10.1073/pnas.72.2.638) za eksponent $p=3/2$ na euklidskom prostoru. Pri konvenciji $f(x)=\int e^{ik\cdot x}\widehat f(k)\,dk$ i mjerama $dx/(2\pi)^3$, $dk$, norma inverzne transformacije iz $L^{3/2}$ u $L^3$ omeđena je s $\sqrt3/2$. To slijedi zamjenom varijable iz konvencije s $2\pi$ u fazi. Ovu konstantu primjenjujemo tek na funkciju s kompaktnim nosačem na cijelom prostoru.

Za $\mu>0$ i skalarnu $f\in H^1$ s kompaktnim nosačem Hölderova nejednakost s težinom $\mu^2+|k|^2$ i $\int(\mu^2+|k|^2)^{-3}\,dk=\pi^2/(4\mu^3)$ daju

$$
\int |f|^3\frac{dx}{(2\pi)^3}
\le \frac{3\sqrt3}{8}\frac{\pi}{2\mu^{3/2}}
\left(\mu^2\|f\|_2^2+\|\nabla f\|_2^2\right)^{3/2}.
$$

Za $\tau\ge1$ na $[-\pi,\pi]$ uzmimo funkciju $w$ jednaku jedan do udaljenosti $\pi/(2\tau)$ od ruba. U rubnom pojasu ona je $\sin(\tau(\pi-|x|))$. Neka $W$ bude umnožak triju takvih težina. Za pomak $z$ uzmimo $f_z(x)=W(x)|S_e(x+z)|_F$ u kocki, produženo nulom. Trag na rubu je nula. Po dijelovima vrijedi $-W\Delta W\le3\tau^2 W^2$, a na unutarnjim spojevima prva derivacija je kontinuirana. Integracija po dijelovima daje

$$
\|\nabla f_z\|_2^2\le\int W^2\left(|\nabla S_e(x+z)|_F^2+3\tau^2 |S_e(x+z)|_F^2\right)\frac{dx}{(2\pi)^3}.
$$

Koristili smo $|\nabla |S_e|_F|\le|\nabla S_e|_F$ gotovo svuda. Označimo $M=((\mu^2+3\tau^2)b^2+D^2)/2$. Kvadratni izraz u prethodnoj Fourierovoj procjeni omeđen je s $M$ jer je $0\le W\le1$. Njegov prosjek po svim translacijama omeđen je s $\langle W^2\rangle M$. Koristeći $X^{3/2}\le M^{1/2}X$ za $0\le X\le M$ i prosjek lijeve strane dobivamo faktor

$$
r_\tau=\frac{\langle W^2\rangle}{\langle W^3\rangle}
=\left(\frac{1-1/(4\tau)}{1-(1-4/(3\pi))/(2\tau)}\right)^3 .
$$

Za $b>0$ odaberimo $\mu^2=(D/b)^2+3\tau^2$. Budući da je $P(e)=-\frac43\int\operatorname{tr}(S_e^3)$, slijedi

$$
\boxed{|P(e)|\le C_\tau b^3\big((D/b)^2+3\tau^2\big)^{3/4},\qquad C_\tau=\frac{\pi}{4\sqrt2}r_\tau.}
$$

Za $b=0$ proizvodnja je nula. Dodatak $3\tau^2$ je cijena lokalizacije. Koeficijent $C_\tau$ ne može se sam uvrstiti umjesto stare konstante $6/7$.

### Primjena na radijus i tangentu

Za $b<R$, $x=D/b$, $d=3\tau^2$ i $s=x^2+d$ maksimiziramo $C_\tau R s^{3/4}-\nu s+\nu d$ na cijeloj nenegativnoj poluosi. Rezultat je valjana gornja ograda

$$
k_\tau(R)=\frac{27(C_\tau R)^4}{256\nu^3}+3\nu\tau^2 .
$$

[self42.py](self42.py) koristi minimum stare procjene i ovih pet izbora za $\tau=1,2,4,8,16$. Pri računanju $C_\tau$ koristi $22/7$ i korijen zaokružen prema gore. Za tangentu $s^{3/4}\le3s/(4y)+y^3/4$ stavljamo $\beta=3C_\tau R/(4y)\le\nu$, $\eta=\nu-\beta$. Iz $D^2\ge 2L b^2-L^2a^2$ slijedi

$$
\tfrac12(b^2)'\le
(\ell+C_\tau R y^3/4+\beta d-2\eta L)b^2+
(m+\eta L^2)A_i^2+r_1 R.
$$

Ovdje je $\ell$ odabrana ograda miješanog člana iz prvog odjeljka. Uvijek se prvo potvrđuje cijeli korak unutar istog radijusa. Poboljšanja tangentom prihvaćaju se samo kad dodatno smanjuju izlaz. Viskoznost je u svakom izrazu raspodijeljena jednom. Ulaz sljedećeg podintervala je prethodna izlazna ograda. Za trenutačni predznak $Z'$ nova funkcija $k$ koristi se u [LOCAL38](../RAW-LOCAL38/DERIVATION.md) na isti način, jer je minimum rastućih funkcija neopadajući.

Izvodi su kandidati za neovisnu stručnu provjeru. Računska ponavljanja testiraju implementaciju na istom polju.

## 3. Dodatna provjera nakon CORE42 · Linearni dio promjene enstrofije

U gornjoj ogradi za $Z'$ ranije se član $4|\int\operatorname{tr}(S_v^2S_e)|$ procjenjivao s $\ell\sqrt{M_1}B$, gdje $M_j$ omeđuje $\|A^{j/2}v\|_2^2$, $B$ omeđuje gradijent pogreške, a $A_i$ njezinu brzinu. Za isti član vrijedi i ograda $2\ell\sqrt{M_2}A_i$.

Za dokaz stavimo $Q(S)=\operatorname{dev}(S^2)$ na prostoru realnih simetričnih matrica bez traga. Budući da je $\|Q(S)\|_F=\|S\|_F^2/\sqrt6$, polarizacija daje

$$
\|\operatorname{dev}(ST+TS)\|_F\le\frac{2}{\sqrt6}\|S\|_F\|T\|_F .
$$

Za jedinične matrice po normi to slijedi primjenom trokutne nejednakosti na $[Q(S+T)-Q(S-T)]/2$, a opći slučaj slijedi homogenošću. Za $Q_v=Q(S_v)$ slijedi $\|\nabla Q_v\|_2\le(2/\sqrt6) F\|\nabla S_v\|_2$. Iz Parsevala i solenoidalnosti imamo $\|A^{-1/2}S_e\|_2=a/\sqrt2$ i $\|\nabla S_v\|_2=\|Av\|_2/\sqrt2$. Nulta frekvencija $S_e$ iščezava. Dakle

$$
4|\langle Q_v,S_e\rangle|
\le 4\|\nabla Q_v\|_2\|A^{-1/2}S_e\|_2
\le 2\sqrt{2/3} F\sqrt{M_2}A_i.
$$

Budući da i $F=\sqrt2g$ iz prethodne procjene vrijedi kao zasebna gornja ograda, možemo zadržati isti izbor $\ell$ kao u prvom odjeljku. U [naknadnom računu](slope.py) zamjenjujemo samo linearni doprinos izrazom

$$
\boxed{\ell\min(\sqrt{M_1}B,2\sqrt{M_2}A_i).}
$$

Program na svakom podkoraku prvo reproducira staru racionalnu gornju ogradu za $Z'$ iz arhive. Zatim provjerava da nova nije veća. Nema izmjene referentnog polja, radijusa, podjele koraka ili prenesene pogreške. Ova provjera predznaka ne produljuje samu kontrolu pogreške.


## UNIFIED48 — proširenje računalnog kapaciteta

U CI 49262904655 konfiguracije 5120 i 6144 prekinute su u `phase.estimate` s kodom 1, jer je `cube.cpp` odbijao više od 4096 ulaznih modova. To nije matematički neuspjeh. Neka je m=max(4096, broj stvarnih redaka ulaza), m<=6144. U staroj ogradi svako 8192 zamjenjuje se s 2m (po dvije cjelobrojne komponente za svaki ulaz jedne kompleksne transformacije). Dakle delta=(L-1)(2^41+2m)+L(2m+2N^3), uz L=(1+2/T)^21. Provjera L(2^41+2m+2N^3)<2^42 ostaje egzaktna. Za najviše 6144 retka lijeva je strana približno 2.199116e12, strogo manje od 2^42. Granice pojedinih koeficijenata, L1 zbroja 2^41, frekvencija, cjelobrojnog preljeva i neovisne izravne sume nisu relaksirane. Stara ograda ostaje identična za najviše 4096 modova. Lokalna deterministička regresija s 4096, 5120 i 6144 različitih legalnih modova blizu L1 granice i četiri testa odbijanja prošla je; ne predstavlja PDE certifikat. Novi workflow ponavlja samo dvije prekinute konfiguracije iz istog zamrznutog ranga, uz provjeru SHA256. Bez promjene početnog uvjeta, viskoznosti, prenošenja pogreške ili kriterija uspjeha.
