# VORTEX-DECAY05 · Koliko rastezanja mora preživjeti kroz vrijeme?

14. 12. 2026. · [Prethodni izvod](VORTEX-DECAY04.md) · [Podaci i kod](../evidence/VORTEX-DECAY05/) · [Vremenski niz](../evidence/VORTEX-DECAY05/series05.csv) · [Ponoviti račun](../evidence/VORTEX-DECAY05/reproduce05.sh)

**Što se dogodilo u pokusu.** U drugom naletu uz osnovni prag 20 gotovo cijeli viskozni gubitak u bilanci koncentracije dolazi od difuzije iznosa vrtložnosti kroz rub odabranog područja. Doprinos rastezanja ostaje pozitivan. Uz rastući prag izmjerena koncentracija može početi padati čak i kad bi pri trenutačno fiksiranom pragu rasla.

**Što slijedi matematički.** Na $\mathbb R^3$ izvodimo donju granicu prosjeka koji bi morao biti dosegnut pri mogućem gubitku glatkoće. Račun zadržava predznak rastezanja i dopušta prag koji raste kao inverz preostalog vremena. Za bezuvjetni nastavak nedostaje gornja ograda tog prosjeka. Rezultat je uvjetan i ne pretpostavlja da u pokusu postoji vrijeme singularnosti.

![Dvije usporedbe na istom periodičkom polju](../evidence/VORTEX-DECAY05/DECAY05.svg)

## 1. Mjera koncentracije koja slijedi aktivno područje

Polazimo od glatkog nestlačivog rješenja bez vanjske sile, s viskoznošću $\nu>0$. Neka su $\omega=\nabla\times u$, $\rho=|\omega|$, $\xi=\omega/\rho$ za $\rho>0$, $S=(\nabla u+\nabla u^\top)/2$ i $\alpha=\xi^\top S\xi$. Na nulama vrtložnosti integrande s faktorom $\rho$ i omeđenim $\alpha$ uzimamo kao nulu. Iz rotacije jednadžbe količine gibanja slijedi

$$
(\partial_t+u\cdot\nabla)\omega=(\omega\cdot\nabla)u+\nu\Delta\omega,\qquad
(\partial_t+u\cdot\nabla)\rho=\rho\alpha-\nu\rho|\nabla\xi|^2+\nu\Delta\rho
\quad(\rho>0).
$$

Uvedimo dva praga. Osnovni prag $k\ge0$ biramo unaprijed. Iznad njega tražimo razinu $H$ koja maksimizira umnožak udaljenosti od $k$ i ukupnog prekoračenja iznad $H$,

$$
D(h,t)=\int(\rho-h)_+\,dx,\quad
F_k(t)=\sup_{h>k}(h-k)D(h,t).
$$

Ovo je druga mjera od logaritamski ponderirane u DECAY04. Za $f=(\rho-k)_+$ imamo egzaktno

$$
\boxed{F_k=\frac14\sup_{0<|A|<\infty}
\frac{(\int_A f\,dx)^2}{|A|}}\quad\text{i}\quad
4F_k\le\int f^2\le Y:=\int\rho^2.
$$

Doista $D(k+m,t)=\sup_A(\int_A f-m|A|)$ za $m>0$. Zamjena redoslijeda dvaju suprema i maksimum kvadratne funkcije u $m$ daju jednakost. Nejednakost slijedi iz Cauchyjeve. Prema tome vrlo visok vrh pridonosi ovisno i o prostoru koji zauzima.

Na $\mathbb R^3$ uzimamo glatke brzo opadajuće početne podatke, fizičke integrale i konačno $T$. Na svakom kompaktnom podintervalu glatkoće $D$ je ograničen i pri $h\downarrow0$. Naime $\|\omega(t)\|_1\le\|\omega(0)\|_1+\int_0^t\|\omega\|_2\|S\|_2\,dr$ po konveksnoj aproksimaciji norme, a zadnji integral kontrolira energija. Ako je $F_k>0$, maksimum se postiže u unutrašnjosti. Za bilo koji maksimizator $H$ pišimo

$$
m=H-k,\qquad v=|\{\rho>H\}|,\qquad D(H,t)=mv,\qquad F_k=m^2v .
$$

Treća jednakost slijedi jer konveksnu funkciju $D$ odozgo dodiruje $F_k/(h-k)$. U točki dodira derivacije su jednake, pa razina $\rho=H$ ima mjeru nula. U odabranom području srednja vrtložnost iznosi $k+2m$.

## 2. Točan doprinos pomicanja praga

Neka je $k=k(t)$ nenegativna glatka funkcija, $F(t)=F_{k(t)}(t)$. Uvedimo

$$
P=\int_{\rho>H}\rho\alpha,\quad
A=\int_{\rho>H}\rho|\nabla\xi|^2,\quad
Q=-\int_{\rho>H}\Delta\rho .
$$

Na regularnoj razini vrijedi $Q=\int_{\rho=H}|\nabla\rho|\,dS_x$ po teoremu divergencije. Gotovo svuda na $F>0$ vrijedi

$$
\boxed{F'=m(P-\nu A-\nu Q)-k'mv.}
$$

Za dokaz u danom trenutku zamrznemo $H$ u izrazu $(H-k(t))D(H,t)$. On tada dodiruje $F$ odozdo. Transportni integral iščezava zbog nestlačivosti. Član $-k'D$ dolazi iz promjene osnovnog praga. Ako je $H$ nejedinstven, formula vrijedi za svaki maksimizator u trenucima diferencijabilnosti. Lokalna Lipschitzova neprekidnost u vremenu slijedi iz prikaza $F=\sup_{m>0}mD(k(t)+m,t)$. Za promjenu polja pri fiksnom pragu razlika se integrira samo na uniji dvaju nadpragovnih skupova, a $m|\{\rho>m\}|^{1/2}\le\|\omega\|_2$. Za promjenu praga pri fiksnom polju koristimo $m|\{\rho>m\}|\le\|\omega\|_1$. Obje procjene su jednolike po $m$. Na nulama $F$ stavljamo $F'=0$ gotovo svuda.

Za $\mathbb R^3$, $c=(36\pi)^{1/3}$, vrijedi

$$
Q\ge\frac{c^2}{2}\,m v^{1/3},\qquad
\frac{F'}{F}\le
\frac{P-\nu A}{m v}-\frac{c^2}{2}\frac{\nu}{v^{2/3}}-\frac{k'}m.
$$

Kratka provjera uključuje i kritične razine. Za $K_d(r)=(d-|r-H|)_+/d^2$ drugi diferencijski kvocijent $D$ ograničen je odozgo drugim kvocijentom funkcije dodira. Stoga je $\int K_d(\rho)\le 2v/m+o(1)$. Koarealna formula i izoperimetrija daju $\liminf\int K_d(\rho)|\nabla\rho|\ge c v^{2/3}$. Integracijom po dijelovima $\int K_d(\rho)|\nabla\rho|^2\to Q$. Cauchyjeva nejednakost spaja te tri procjene. Dijelimo samo pri $F>0$. Konstanta se odnosi na novu mjeru s osnovnim pragom $k$, uz drugu normalizaciju od one u DECAY04.

## 3. Koliko je stvarno iskorišteno rastezanje?

Sljedeći dokaz do kraja odjeljka 5 odnosi se na $\mathbb R^3$. Uvedimo $X=\int|\nabla\omega|^2$. Iz pune jednadžbe vrtložnosti slijedi

$$
\tfrac12Y'=\int\rho^2\alpha-\nu X
=\int\min(\rho,k)\rho\alpha+\int f\rho\alpha-\nu X .
$$

Uz Frobeniusovu normu i $\operatorname{tr} S=0$ vrijedi $|\alpha|\le\sqrt{2/3}|S|$. Zbog nestlačivosti $\|S\|_2^2=Y/2$ i $\|\nabla S\|_2^2=X/2$. Prvi je integral odozgo ograničen s $kY/\sqrt3$. Za drugi definiramo omjer

$$
\eta_k=
\frac{[\int f\rho\alpha]_+}
{\sqrt{2/3}\,(\int f\rho^2)^{1/2}(\int f|S|^2)^{1/2}},
\qquad 0\le\eta_k\le1.
$$

Kad je nazivnik nula stavljamo $\eta_k=0$. Pozitivni dio uzimamo nakon prostorne integracije, pa negativno rastezanje umanjuje rezultat. Omjer također uključuje geometriju smjera i prostornu raspodjelu intenziteta.

**Ponderirana procjena.** Za glatko skalarno, vektorsko ili matrično polje $B$ u $H^1$ vrijedi

$$
\int f|B|^2\le\sqrt{6/\pi}\sqrt{F_k}\,
\|\nabla B\|_2^{3/2}\|B\|_2^{1/2}.
$$

Neka je $f^*(s)$ padajuće preslagivanje po volumenu. Iz odjeljka 1 imamo $\int_0^s f^*(r)\,dr\le2\sqrt{F_k s}$. Primjenom Hardy–Littlewoodove nejednakosti pa integracijom protiv padajuće funkcije $(|B|^*)^2$ dobivamo

$$
\int f|B|^2\le\sqrt{F_k}\int_0^\infty s^{-1/2}(|B|^*(s))^2\,ds .
$$

Ovaj prijelaz slijedi već za indikatore početnih intervala pa po prikazu slojevima za svaku nenegativnu padajuću težinu. Ne pretpostavlja točkastu ogradu $f^*(s)\le\sqrt{F_k/s}$. U radijalnom zapisu $s=(4\pi/3)|x|^3$ gornji integral ima težinu $\sqrt{3/(4\pi)}|x|^{-3/2}$. Hölder s eksponentima $4/3$ i $4$, Hardyjeva nejednakost za težinu $|x|^{-2}$ s konstantom 4 te Pólya–Szegő za $|B|$ daju prikazanu konstantu.

Uvrštavanjem $B=\omega,S$ dobivamo

$$
\frac12Y'\le\frac{k}{\sqrt3}Y+
\sqrt{2/\pi}\,\eta_k\sqrt{F_k}\,X^{3/4}Y^{1/4}-\nu X .
$$

Maksimum po $r\ge0$ funkcije $b r^{3/4}-\nu r$ iznosi $27b^4/(256\nu^3)$. Za $r=X/Y$ dobivamo, na $Y>0$,

$$
\boxed{
(\log Y)'\le\frac{2k}{\sqrt3}
+C_0\,\frac{\eta_k^4F_k^2}{\nu^3},\qquad C_0=\frac{27}{32\pi^2}.
}
$$

Četvrta potencija dolazi iz optimizacije naspram viskoznosti. Ova nejednakost zasebno vrijedi za svaki $k$ u danom trenutku. U njoj ne deriviramo $F_k$.

## 4. Nužan vremenski prosjek za mogući gubitak glatkoće

Pretpostavimo radi izvoda da je $T$ prvo konačno vrijeme preko kojeg nema glatkog nastavka. Tada $Y$ mora biti neomeđen prema $T$ po lokalnoj teoriji u $H^1$ i energetskoj ogradi brzine. Za $k=0$ imamo $F_0\le Y/4$ i $\eta_0\le1$. Iz prethodnog odjeljka slijedi $Y'\le C_0Y^3/(16\nu^3)$. Integracija derivacije $Y^{-2}$ do niza trenutaka uz $Y\to\infty$ daje

$$
Y(t)\ge\sqrt{8/C_0}\,\frac{\nu^{3/2}}{\sqrt{T-t}} .
$$

Sada uzmimo

$$
\delta(t)=T-t,\qquad k(t)=k_0+\frac{a}{\delta(t)},\qquad
k_0\ge0,\quad 0\le a<\sqrt3/4 .
$$

Za fiksni $s<T$ uvedimo logaritamsko vrijeme $\tau(t)=\log((T-s)/(T-t))$ i bezdimenzijsku mjeru $Z(t)=\sqrt{\delta(t)}\,F_{k(t)}(t)/\nu^{3/2}$. Integracijom prethodne procjene dobivamo

$$
\log\frac{Y(t)}{Y(s)}
\le \frac{2k_0}{\sqrt3}(t-s)+\frac{2a}{\sqrt3}\tau(t)
+C_0\int_s^t\frac{\eta_{k(r)}^4 F_{k(r)}^2}{\nu^3}\,dr .
$$

Donja ograda za $Y$ daje na lijevoj strani barem $\tau(t)/2$ umanjeno za fiksnu konstantu. Dijeljenje s $\tau(t)$ daje nužan uvjet

$$
\boxed{
\liminf_{t\uparrow T}\frac{1}{\tau(t)}
\int_s^t \eta_{k(r)}^4 Z(r)^2\,\frac{dr}{T-r}
\ge \frac{32\pi^2}{27}\left(\frac12-\frac{2a}{\sqrt3}\right).
}
$$

Za izbor $a=\sqrt3/8$ desna strana iznosi $8\pi^2/27=2{,}924327\ldots$ Za slom bi korijen srednjeg kvadrata $\eta_k^2 Z$ u logaritamskom vremenu imao donji limes barem $1{,}710066\ldots$ Svako prepolovljenje preostalog vremena ima jednaku težinu $\log 2$. Tvrdnja vrijedi za dugoročni prosjek i dopušta pojedina razdoblja slabljenja.

**Dovoljno za nastavak.** Za jedan izbor $s,k_0,a$ dovoljan je donji limes strogo manji od desne strane. To dopušta i neke divergentne integrale koji rastu dovoljno sporo. Procjena nije potvrda da sva rješenja ispunjavaju taj uvjet.

## 5. Veza s potpisanim radom i geometrijom ruba

Zapišimo $F=F_{k(t)}$, $\eta=\eta_{k(t)}$. Iz $(\delta F^2)'=-F^2+2\delta F F'$ slijedi točno

$$
\int_s^t\eta^4F^2\,dr
=\delta(s)F(s)^2-\delta(t)F(t)^2
+\int_s^t\left[2\delta F F'-(1-\eta^4)F^2\right]\,dr.
$$

Zato isti donji limes iz odjeljka 4 pri slomu mora vrijediti i za

$$
\frac{1}{\nu^3\tau(t)}\int_s^t
\left[
2\delta F m\left(P-\nu A-\nu Q-k'v\right)
-(1-\eta^4)F^2
\right]\,dr .
$$

Na $F=0$ integrand uzimamo kao nulu. Fiksni početni član podijeljen s $\tau$ iščezava, a završni član u gornjoj jednakosti je nepozitivan. Pri traženju gornje ograde smijemo $Q$ zamijeniti njegovom donjom ogradom iz odjeljka 2. Zadržavanje $Q$ daje jaču informaciju ako ga možemo samostalno procijeniti iz geometrije. Sam identitet s $F'$ preuređuje bilancu i ne kontrolira njezinu veličinu.

Na regularnoj razini neka su $I=\int_{\rho=H}|\nabla\rho|^{-1}\,dS_x$ i $J=\int_{\rho=H} dS_x$. Za $J_0=c v^{2/3}$ u $\mathbb R^3$ vrijedi

$$
\frac{Q}{mJ_0^2/(2v)}
=
\underbrace{\left(\frac{J}{J_0}\right)^2}_{\text{površina}}
\underbrace{\frac{2v}{mI}}_{\text{promjena volumena s pragom}}
\underbrace{\frac{QI}{J^2}}_{\text{nejednolikost gradijenta}} .
$$

Svaki faktor je najmanje jedan na regularnoj optimalnoj razini. Redom koristimo izoperimetriju, $I=\partial_h^2 D(H,t)\le2v/m$ i Cauchyjevu nejednakost. Za isti volumen velika površina može višestruko povećati zajamčeni gubitak. Faktor površine ne razlikuje veću razvedenost od većeg broja odvojenih dijelova.

**Zašto dosadašnja energija nije dovoljno jaka.** Energija daje $\nu\int_0^T Y\,dt\le E(0)$ pa kontrolira i $\int F\,dt$. Skalarni profil $F=C\nu^{3/2}/\sqrt{T-t}$ ima konačan integral i logaritamski divergentan integral kvadrata. To pokazuje prazninu u procjeni. Profil sam po sebi nije konstruirano rješenje Navier–Stokesovih jednadžbi.

## 6. Provjera na periodičkom polju

Upotrijebljena je ista nestlačiva 3D evolucija kao u [DECAY04](VORTEX-DECAY04.md), na torusu stranice $2\pi$ s $\nu=0{,}01$ i

$$
u_0=(0{,}12\cos(3y+2z),\ \sin(7x),\ 2\cos(5x+5y)).
$$

Periodičke tablice koriste **prostorne prosjeke** umjesto fizičkih integrala. Ispituju bilancu i geometriju. Ne primjenjuju konstantu prosjeka za slom na $\mathbb R^3$. Riječ je o novoj obradi pohranjenih Fourierovih polja. Tri fizička reza imaju $\max_i|q_i|<N/3$ za $N=128,192,256$, gdje je $q$ valni vektor. Periodički NS integrator koristi korak 0,005 i zatvorenu Fourierovu rešetku početnog polja. Najveći fizički rez koristi dinamičku mrežu 128³ u fazama. Gušće mreže služe integraciji istoga polinoma.

Za svaki osnovni prag sortiramo uzorke $f$ silazno. Među svim nepraznim početnim segmentima uzimamo najveći kvadrat njihova zbroja podijeljen s četiri puta broj članova segmenta i ukupan broj čvorova. To je diskretni maksimum iz odjeljka 1. U [provjerama](../evidence/VORTEX-DECAY05/audit05.json) je algoritam testiran i izravnim prolaskom svih podskupova na 500 malih slučajeva, uključujući izjednačene vrijednosti. Vremenski integrali aproksimirani su trapeznom formulom.

### 6.1. Rastezanje se održava, a koncentracija pada

U sljedećoj tablici prikazan je udio $\int m\nu Q\,dt/\int m\nu(Q+A)\,dt$ na rezu 256. To je udio **unutar viskoznog člana ove bilance**. Ne označava postotak ukupne kinetičke energije fluida.

| Osnovni prag $k$ | Raniji prozor 0 – 0,50 | Kasniji prozor 0,50 – 0,80 |
|---:|---:|---:|
| 0 | 42,06 % | 36,01 % |
| 12 | 96,65 % | 97,14 % |
| 16 | 98,67 % | 98,83 % |
| 20 | 99,63 % | 99,90 % |

Kod $k=0$ odabir $H$ i dalje je pozitivan. Kod $k=20$ gubitak je mjeren preko optimiziranog ruba $H>20$. Za taj osnovni prag u oba prozora na uzorkovanoj mreži nemamo negativan dio rastezanja iznad $H$. Za $k=0$ u prvom prozoru negativni dio poništava 19,66 % pozitivnog doprinosa. Za drugi prozor taj omjer iznosi 2,53 %. Stoga se ne može općenito odbaciti predznak rastezanja.

**Rast i pad drugog naleta za $k=20$.** Jedinica u svim brojčanim stupcima je $10^{-6}$ u normiranju simulacije. Gubici su ispisani kao pozitivne veličine koje se oduzimaju.

| Interval | Rastezanje | Promjena smjera, gubitak | Rubni gubitak | Neto iz članova | Izravni $\Delta F$ |
|---|---:|---:|---:|---:|---:|
| 0,50 → 0,68 | 95,095 | 0,094 | 90,025 | +4,976 | +4,940 |
| 0,68 → 0,80 | 92,387 | 0,093 | 97,210 | −4,916 | −4,940 |

Prozori imaju različite duljine. Iz njihovih integrala ne zaključujemo da je prosječna stopa rastezanja u drugom manja. Bitan je odnos proizvodnje i gubitka u svakom intervalu. Promjena predznaka potvrđena je i iz izravne promjene koncentracije. Ostatak u podintervalima iznosi približno 0,73 % i 0,48 % izmjerene promjene. U cijelom kasnom prozoru izravna promjena je nula, pa relativnu pogrešku prema njoj ne definiramo.

Maksimalni $F_{20}$ drugog naleta na rezovima 128, 192, 256 iznosi redom $4{,}215$, $4{,}962$, $4{,}940$ puta $10^{-6}$. Grublji rez osjetno podcjenjuje mali vrh. Na dva finija reza razlika je oko 0,44 %. Udio rubnog gubitka na tim rezovima iznosi 99,9000 % i 99,9002 %. Ovo je provjera osjetljivosti, bez certificirane pogreške kontinuuma.

### 6.2. Pomicanje praga mijenja predznak

Ovdje je zadano $k(t)=16+\sqrt3/[8(0{,}90-t)]$, uz promatranje do $t=0{,}80$. Vrijednost 0,90 odabrana je izvan prozora radi provjere pokretnog praga. Nema pretpostavke ni detekcije singularnosti u 0,90.

| $t$ | $k$ | $H$ | Dinamika $m(P-\nu A-\nu Q)$ | Pomak $-k'mv$ | Zbroj | Izravno iz $\partial_t\omega$ uz pomak |
|---:|---:|---:|---:|---:|---:|---:|
| 0,66 | 16,902 | 17,718 | +0,02345 | −0,03080 | −0,00736 | −0,00735 |
| 0,67 | 16,941 | 17,758 | +0,01478 | −0,03284 | −0,01805 | −0,01804 |
| 0,68 | 16,984 | 17,799 | +0,00626 | −0,03470 | −0,02845 | −0,02859 |

Na sva tri trenutka predznak se razlikuje i na rezu 192. Rez 256 ovdje je uzorkovan svakih 0,01, rezovi 128 i 192 svakih 0,005. Pad uz prag koji se podiže sam po sebi ne dokazuje da je prestalo napajanje vrtloga.

### 6.3. Koliko je jaka stvarna geometrija?

Za periodičku kocku stranice $L=2\pi$ i volumni udio $b=v/L^3$ koristimo donju ogradu za površinu po jedinici volumena

$$
j_0=L^{-1}\max\{0,\ c b^{2/3}-6b,\ c(1-b)^{2/3}-6(1-b)\}.
$$

Za svaku os možemo odabrati presjek površine najviše jednake prosječnoj, odnosno proizvoljno blizu toj granici. Rezanje torusa dodaje dvije strane za svaku os. Nakon euklidske izoperimetrije oduzimamo najviše $6v/L$ dodane površine. Ponovimo postupak na komplementu. U faktorima iz odjeljka 5 koristimo $b,j_0$ te $I,J,Q$ po jedinici volumena. Izračun je osjetljiv na presjeke, gradijente i procjenu površine, posebno kod tankih slojeva.

U $t=0{,}68$ za $k=20$ dobiveno je $H\approx20{,}13890$. Držimo $H$ fiksiran na vrijednosti iz osnovne kvadrature, a koarealne integrale provjeravamo na gušćim faznim mrežama trokutastom jezgrom poluširine $0{,}2m$.

| Mreža za kvadraturu | $(J/j_0)^2$ | $2b/(mI)$ | $QI/J^2$ | Umnožak |
|---|---:|---:|---:|---:|
| 384³ | 180,51 | 3,323 | 1,271 | ≈ 762 |
| 512³ | 179,47 | 3,333 | 1,271 | ≈ 760 |

Dominantan je kvadrat omjera površina. Po procjeni na mreži 512³ površina je oko 13,4 puta veća od korištene donje ograde. U samoj periodičkoj geometriji postoji ponavljanje, jer matrica prijelaza na faze ima apsolutnu determinantu 70. Također je korištena konzervativna ograda nakon rezanja torusa. Stoga faktor 760 ne prenosimo na pojedinačni vrtlog ili na opće rješenje na $\mathbb R^3$.

Rubni gubitak u vremenskoj seriji dobiven je integracijom $-\Delta\rho$ nad $\rho>H$ uz $-\Delta\rho=-\xi\cdot\Delta\omega-\rho|\nabla\xi|^2$. Neovisna provjera integrira $K_d(\rho)|\nabla\rho|^2$. Za $t=0{,}65,0{,}68,0{,}70$ na mreži 512³ uz $d=0{,}2m$ razlike prema integriranju po dijelovima s istim glatkim prijelazom manje su od 0,84 %. Za najužu jezgru $d=0{,}1m$ na mreži 256³ razlika doseže 9,3 %. Procjena na razini iz konačne mreže ne jamči da je to egzaktni optimizator u kontinuumu. [Provjera 192 i 256](../evidence/VORTEX-DECAY05/edge05.json) · [384](../evidence/VORTEX-DECAY05/dense05-384.json) · [512](../evidence/VORTEX-DECAY05/dense05-512.json).

### 6.4. Koliko mijenja zadržavanje smjera?

Na rezu 256, za $k=20$, omjer $\int\eta_k^4 F_k^2 dt/\int F_k^2 dt$ približno je 0,000534 u prvom prozoru i 0,00427 u drugome. Četvrta potencija i labavost Cauchyjeve ograde mogu snažno smanjiti taj omjer. Ne radi se o udjelu disipirane energije ni o postotku poništavanja predznaka. U kasnom prozoru veći omjer prati mnogo manja apsolutna koncentracija. Ova dijagnostika na rezu 256 koristi korak uzorkovanja 0,02, na ostala dva 0,01. Vrijednosti za rez 192 su 0,000534 i 0,00427.

## 7. Točno što ostaje za zatvaranje

Nužni donji prosjek iz odjeljka 4 i potpisani oblik iz odjeljka 5 daju precizan cilj. Treba ograničiti koliko često koncentracija može istodobno imati dobro usklađeno rastezanje, malu relativnu površinu i slabe viskozne gubitke dok prag raste. U pokusu bi zamjena stvarne površine minimalnom izgubila velik dio glavnog mehanizma. Za proizvoljnu putanju zasad nemamo procjenu koja isključuje opetovane takve intervale.

**Matematička podloga.** A. Burchard, [A Short Course on Rearrangement Inequalities](https://www.math.toronto.edu/almut/rearrange.pdf), za preslagivanje, koarealnu formulu i izoperimetriju. T. Tao, [Localisation and compactness properties of the Navier–Stokes global regularity problem](https://arxiv.org/abs/1108.1165), za okvir lokalne teorije i nastavka. Izvodi s pragom $k(t)$ dani su ovdje radi provjere. Bibliografsko prvenstvo i neovisna recenzija nisu utvrđeni.
