# Što prethodi preokretu enstrofije?

Nastavak [karte događaja na 25f222be](PHYSICS_FIRST_WHOLE_FLUID_EVENT_MECHANISM.md). Analiza sačuvanih periodičkih polja i zapisa, uključujući naknadno objavljene kontrole do `4cd148b4`. Nema novog vremenskog koraka, interpolacije polja, dodatne sile ni novog ponderiranja.

**Glavni nalaz za Taylor–Green pri ν = 0,02.** Vrtložnost razvija finije gradijente već dok ukupna enstrofija pada. Kad se rast enstrofije poslije usporava, proizvodnja još raste. Između dva sačuvana očitanja na 1,665 i 2,7225 potrošnja se povećala za oko 0,0510, a proizvodnja za 0,0272. U istom razmaku najviše se promijenila **brzina povećanja proizvodnje**. Pala je s oko 0,04539 na 0,00526. Brzina povećanja potrošnje ostala je visoka i čak se malo smanjila. To razdvaja povećanje iznosa potrošnje od njezina ubrzavanja.

**Granica zaključka.** Za tu viskoznost nedostaju puna međupolja oko četiri ključna događaja. Točan položaj izvora, smjer vrtložnosti i oba tlačna doprinosa u tim trenucima ostaju **neprovjereni**. Za druge putanje gdje polja postoje mogu se odvojiti stvarni potpisani doprinosi. Negativan doprinos tlačne zakrivljenosti može trajati i dok se proizvodnja obnavlja.

[Preglednik parova spremljenih polja](early_signal_physics/presjeci.html) · [Podaci i upute za provjeru](early_signal_physics/README.md) · [Tablica svih razlučenih prijelaza u 46 serija](early_signal_physics/data/events.csv)

![Taylor pri viskoznosti 0,02. Različita vremena vrha relativne prednosti, stope rasta, enstrofije i proizvodnje.](early_signal_physics/taylor.png)

## 1. Četiri različita pitanja o istom fluidu

Na kocki perioda $2\pi$ uglate zagrade označavaju prostorni prosjek. Koristimo dosadašnje oznake

$$
Z=\tfrac12\langle|\omega|^2\rangle,\qquad
F=\langle\omega^T S\omega\rangle,\quad
D=\nu\langle|\nabla\omega|^2\rangle,\quad
Y=Z'=F-D,\qquad L=F/D .
$$

Ovdje je $L$ omjer. U izvoru `shift_feedback` stupac Z označava $2Z$ pa je pretvorba izvršena jednom. Kad je $D>0$ vrijedi $Y'=D L'+D'(L-1)$. Za $F>0$ vrijedi i $L'/L=F'/F-D'/D$. Na nuli proizvodnje ostaje prva jednadžba. Moguće je da $L'<0$, $Y'>0$ i $Y>0$ istodobno.

Vrijeme je u jedinici simulacije $\mathsf T$, duljina u $\mathsf L$. Brzina je u $\mathsf L/\mathsf T$, kinematička viskoznost u $\mathsf L^2/\mathsf T$, tlak po gustoći u $\mathsf L^2/\mathsf T^2$. Deformacija $S$, vrtložnost i relativne stope imaju dimenziju $\mathsf T^{-1}$, Hessian tlaka i $Z$ imaju $\mathsf T^{-2}$. Veličine $F,D,Y$ su u $\mathsf T^{-3}$, a njihovi izvodi u $\mathsf T^{-4}$. Promjena između presjeka je desna vrijednost umanjena za lijevu, bez dijeljenja duljinom intervala.

### Taylor–Green, ν = 0,02, 32³ i 48³

| Raspon vremena | Što se mijenja | Fizičko značenje |
|---|---|---|
| 0,6975 – 0,7200 | $Y$ iz − u + | Proizvodnja preuzima vodstvo nakon početnog pada enstrofije. |
| 1,4400 – 1,4625 | $L'$ iz + u − | Potrošnja počinje rasti brže u odnosu na vlastiti iznos. |
| 1,6650 – 1,6875 | $Y'$ iz + u − | Apsolutna brzina povećanja potrošnje prelazi onu proizvodnje. Enstrofija još raste. |
| 2,7225 – 2,7450 | $Y$ iz + u − | Potrošnja premašuje proizvodnju. Enstrofija doseže lokalni vrh. |
| 2,8575 – 2,8800 | $F'$ iz + u − | Tek sada pada sama proizvodnja. |

To su parovi susjednih uzoraka iz [izvornog slijeda](PHYSICS_FIRST_WHOLE_FLUID_EVENT_MECHANISM.md). Razmak od prvog relativnog signala do vrha enstrofije iznosi **1,2600 – 1,3050**, od maksimuma $Y$ do tog vrha **1,0350 – 1,0800**, a proizvodnja doseže vrh **0,1125 – 0,1575** poslije njega. Riječ je o razlikama granica opaženih intervala. Između uzoraka nisu zajamčene jedinstvene nule.

| Vrijeme na 48³ | $F$ | $D$ | $Y$ | $F'$ | $D'$ | $Y'$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0,045 | −0,045 | 0,078125 | −0,005400 | 0,083525 |
| 0,6975 | 0,048169 | 0,048827 | −0,000658 | 0,063319 | 0,015852 | 0,047467 |
| 1,4400 * | 0,09145 | 0,06909 | 0,022368 | — | — | — |
| 1,6650 * | 0,10240 | 0,07850 | 0,023900 | 0,04539 | 0,04469 | 0,00070 |
| 2,7225 | 0,129595 | 0,129511 | 0,000084 | 0,005261 | 0,042508 | −0,037247 |

\* Sačuvane su zaokružene vrijednosti $L,Y$ i na 1,665 [relativne stope](PHYSICS_FIRST_COMMON_PRETURN_SEQUENCE_AND_SCALE_MECHANISM.md) 0,44324 i 0,56928. Korišteno je $D=Y/(L-1)$ na istom čvoru i $F=D+Y$. Na 2,7225 koristimo izvorne vrijednosti prije prijelaza. Tada su relativne stope 0,04060 i 0,32822. Nedostajući izvodi ostaju prazni.

Na 1,665 potrošnja ima veću relativnu stopu, a proizvodnja još veću apsolutnu stopu. Do 2,7225 promjene iznose $\Delta F'\simeq-0{,}040125$ i $\Delta D'\simeq-0{,}002178$, pa je $\Delta Y'\simeq-0{,}037947$. Drugi početak usporedbe daje drugi odgovor. Od 0,6975 do 2,7225 proizvodni dio $\Delta F'=-0{,}058058$ uključuje −0,043657 od promjene primatelja i −0,014400 od povrata obaju faktora advekcije. Uz $\Delta D'=+0{,}026656$ dobivamo $\Delta Y'=-0{,}084714$. Ovdje su pri $f=u_t$ i $N=-\Pi[(u\cdot\nabla)u]$ ta dva dijela $F'$ jednaka $\langle(-\Delta)f\cdot N\rangle$ i $\langle(-\Delta)u\cdot DN(u)[f]\rangle$. Uključuju projekciju. Ti se dijelovi ne mogu pripisati zasebno Hessianu i orijentaciji.

[Izvorni lijevi čvorovi za sve pomake](early_signal_physics/data/original_turns.csv) · [Preračun i oznaka zaokruženih vrijednosti](early_signal_physics/data/original.json)

## 2. Što se može utvrditi prije ranog Taylorova signala?

### Egzaktno na početnom polju

Za $u_0=(\sin x\cos y\cos z,-\cos x\sin y\cos z,0)$ Poissonova jednadžba daje $p_0=(\cos 2x+\cos 2y)(2+\cos 2z)/16$. Uz $\mathcal L=-\Delta$ vrijedi $\mathcal L u_0=3u_0$ i $\mathcal L N_0=8N_0$. Izravna racionalna integracija daje

$$
\langle|N_0|^2\rangle=1/64,\quad
\langle|S_0\omega_0|^2\rangle=1/32,\quad
-\langle\omega_0^T H_{p,0}\omega_0\rangle=3/64 .
$$

Dakle, u početnom trenutku uzdužni tlačni član pojačava proizvodnju. U omjeru $k_\omega^2=\langle|\nabla\omega|^2\rangle/(2Z)$ brojnik razlike $k_\omega^2-3$ je $\langle u\cdot(\mathcal L^2-3\mathcal L)u\rangle$. Operator poništava $u_0$ i viskozni dio $u_t(0)$. Prvi nenulti koeficijent dolazi iz nelinearnog odziva

$$
k_\omega^2(t)=3+\frac{8(8-3)}{3/4}\frac{t^2}{64}+o(t^2)
=3+\tfrac56 t^2+o(t^2).
$$

**Skala $\ell=1/k_\omega$ počinje se skraćivati uz $Z'(0)<0$.** Prostorna RMS deformacija zadovoljava $S_{\mathrm{rms}}=\sqrt{\langle S:S\rangle}=\sqrt Z$ za solenoidalni fluid. Ona se tada smanjuje. To je svojstvo početnih izvoda i ne određuje trajanje tog režima. [Racionalna provjera](early_signal_physics/data/initial.json)

### Što mjere spremljeni čvorovi

Vrijedi $\ell^2=2\nu Z/D$ i $D'=DY/Z-2D\ell'/\ell$. Već na 0,6975 imamo $Y<0$ i $D'>0$ pa se skala i tada skraćuje. Čak i uz najveći sačuvani $Z$ na cijeloj seriji slijedi $\ell\le0{,}56648$ u tom čvoru, manje od početnih 0,57735. Na 1,44 i 1,665 iz zaokruženih podataka izlaze približne **gornje granice** 0,4762 i 0,4468. Njihova usporedba sama ne određuje znak trenutnog izvoda. Izvorni zapis bilježi pozitivan $D'$ na uzorcima od oko 0,17 do 4,08.

Na 2,7225 je $Z=0{,}39170118$, $\ell=0{,}347819$ i $S_{\mathrm{rms}}=0{,}62586$. Od $D'=0{,}0425082$ dio $DY/Z$ daje 0,0000276, a dio promjene skale 0,0424806. Udio potonjeg u **trenutnom $D'$** je 99,935 % na 48³ i 99,939 % na 32³. Budući da $Y$ tada gotovo nestaje, velik udio proizlazi i iz samog identiteta. Iz toga se ne može zaključiti koliki je doprinos pojedinoga lokalnog uzroka.

Dodatno možemo izdvojiti koliko stvaranja gradijenata traži isti zapis. Za $X=2Z$, $N_\omega=D/\nu$, $M=\langle|\Delta\omega|^2\rangle$ vrijedi $N_\omega^2\le XM$. Viskozni dio izvoda $k_\omega^2$ je $-2\nu(MX-N_\omega^2)/X^2\le0$. Za dva nelinearna člana iz §3 slijedi

$$
V+B_s=D'+2\nu^2 M\ \ge\ D'+D^2/Z\ \ge\ D'+D^2/Z_{\max,\mathrm{uzorci}} .
$$

Na 48³ iznosi desne strane na 0,6975 i 2,7225 su 0,021938 i 0,085329. Na 32³ uz vrh dobivamo 0,084766. Dakle, u tim stanjima stvaranje gradijenata prevladava nad difuzijom, a pri vrhu je barem jedan od dva potpisana doprinosa na 48³ dosegnuo 0,04266. **Koji** od njih nosi taj iznos ostaje neprovjereno. [Račun iz izvornih čvorova](early_signal_physics/data/original_gradient_sources.json)

### Smjerovi u prostoru i materijalne zone

Stvarna energija prirasta $\langle|u(x+h)-u(x)|^2\rangle/2$ pri $|h|=2\pi/32$ počinje rasti u smjeru z u 0,3600 – 0,3825, a u x i y u 1,1025 – 1,1250. Za $2\pi/16$ prijelaz u x i y dolazi u 1,2825 – 1,3050. Pad pri većem od ta dva razmaka kreće u x i y u 2,0025 – 2,0250, u z u 3,0375 – 3,0600. Pri manjem razmaku odgovarajući padovi su u 2,2950 – 2,3175 i 3,2850 – 3,3075. Vrijeme ovisi o smjeru i duljini. Smjer $h$ ne određuje orijentaciju vrtložnosti.

Za idealno simetričan Taylorov podatak osam oktanata ostaje materijalno. Refleksija svake koordinate uz promjenu predznaka odgovarajuće komponente brzine čuva početni podatak, jednadžbu i simetričan Fourierov rez. Po jedinstvenosti na glatkom intervalu normalna brzina na ravninama 0 i $\pi$ je nula. Tamo nema normalnog advektivnog toka ni toka $p u\cdot n$, a parnost $|\omega|^2$ daje nulti normalni difuzijski tok enstrofije. Svaki oktant ima isti prosjek skalarnog salda. To ostavlja potpuno otvorenu preraspodjelu **unutar** oktanta. Za praćenje konkretne jezgre i okolnog fluida oko 1,45 – 2,87 nisu sačuvane oznake ni potrebna međupolja. Kasnije zone iz §6 pripadaju drugoj putanji.

Na cijelom intervalu 0 – 12 postoje samo [integrirani neto unosi energije po pojasevima](../global_exchange/results_public.json) za ovu provjeru na 48³. Redom iznose −0,06092191, +0,04485430, +0,01536381, +0,00070307, +0,00000073, 0 i 0. Zbroj je nula do zaokruživanja. Vrijeme rada pojedinog para donora iz tog se integrala ne može odrediti.

## 3. Kako odvojiti deformaciju, smjer i puni tlak

**Egzaktne jednadžbe.** Pišemo $A=\nabla u$, $S=\mathrm{sym}\,A$, $\Omega=A-S$, $B=\nabla\omega$, $H_p=\nabla^2p$ i $J_{ij}=(\partial_jS_{ik})\omega_k$. Indeks derivacije je drugi. Puni tlak rješava $-\Delta p=\mathrm{tr}(A^2)$ s nultom sredinom. Za punu NS tangentu $g=0$. Za tangentu pohranjene Galerkinove dinamike $g=-(I-P_K)N$, gdje je $P_K$ spektralni rez. To je razlika dvaju izvoda u istom stanju. Uvijek zadržavamo puni tlak i posebno iskazujemo rez.

Uz $W_\omega=\nu\Delta\omega+\mathrm{curl}\,g$ i $W_S=\nu\Delta S+\mathrm{sym}\nabla g$, materijalni izvodi su

$$
D_t\omega=S\omega+W_\omega,\qquad
D_t S=-S^2-\Omega^2-H_p+W_S,\qquad
D_t B=SB-BA+J+\nabla W_\omega .
$$

### Dva prikaza istog izvoda proizvodnje

Neka su $A_*=\langle|S\omega|^2\rangle$, $P_\parallel=-\langle\omega^T H_p\omega\rangle$ te

$$
V=2\nu\langle S:BB^T\rangle,\quad B_s=-2\nu\langle S:B^TB\rangle,\quad
D_\Delta=-2\nu^2\langle|\Delta\omega|^2\rangle .
$$

$V$ mjeri rastezanje komponenata gradijenta vrtložnosti, a $B_s$ deformaciju prostornih smjerova tih gradijenata. Dvije orijentacije ne moraju pridonositi jednako. Koristimo [globalno poništenje](PHYSICS_FIRST_GLOBAL_GRADIENT_GEOMETRY_EXCHANGE.md). Ako je $c=\mathrm{curl}\,\omega$, onda

$$
\langle B:J\rangle=-\tfrac12\langle\omega^T\Delta S\,\omega\rangle
=-\tfrac12\langle c\cdot(\omega\cdot\nabla)\omega\rangle=0
$$

jer je $(\omega\cdot\nabla)\omega=\nabla(|\omega|^2/2)-\omega\times c$ i $\nabla\cdot c=0$. Poništenje je globalno. Na zoni treba sačuvati rubne članove. Integracija po dijelovima daje $2\nu\langle\Delta\omega\cdot S\omega\rangle=-V$. Rez nema izravan doprinos u $D'$ zbog disjunktnih Fourierovih potpora. Za $R=2\langle(\mathrm{curl}\,g)\cdot S\omega\rangle+\langle\omega^T(\mathrm{sym}\nabla g)\omega\rangle$ slijedi

$$
F'=A_*+P_\parallel-V+R,\qquad D'=V+B_s+D_\Delta,\qquad
Y'=A_*+P_\parallel-2V-B_s-D_\Delta+R .
$$

Isti $V$ smanjuje $F'$ i povećava $D'$ kad je pozitivan. Faktor dva nastaje oduzimanjem izvoda. Bilanca $Y=F-D$ još uvijek ima samo jednu potrošnju.

Drugi prikaz daje izravno promjenu smjera. Stavimo $\alpha=\omega^TS\omega/|\omega|^2$, $\tau=S\omega-\alpha\omega$ i na $\omega=0$ oba izraza postavimo na nulu. Gdje je $\omega\ne0$, smjer $\xi=\omega/|\omega|$ ima materijalni izvod $(I-\xi\xi^T)(S\omega+W_\omega)/|\omega|$. Diferenciranje $|\omega|^2\xi^T S\xi$ daje

$$
\begin{aligned}
I_\omega &= 2\langle\alpha\omega\cdot(S\omega+W_\omega)\rangle,\\
O_\omega &= 2\langle|\tau|^2+\tau\cdot W_\omega\rangle,\\
S_m &= -A_*+P_\parallel+\langle\omega^T W_S\omega\rangle,\\
F' &= I_\omega+O_\omega+S_m .
\end{aligned}
$$

To su promjena intenziteta vrtložnosti, promjena njezina smjera i promjena deformacije koju nosi isti fluid. $\Omega\omega=0$. Sva tri integranda imaju nultu vrijednost pri nestanku vrtložnosti. Pojedinačni $O_\omega$ može oslabjeti uz rast ukupnog $F'$. Ova dva prikaza se ne zbrajaju.

Poprečni tlačni član je $P_\perp=-\langle\tau\cdot H_p\omega\rangle$. Po $\tau\cdot\omega=0$ nestaje derivacija $\alpha$ iz kontrakcije s $\tau$. Dobivamo

$$
\tfrac12\frac{d}{dt}\langle|\tau|^2\rangle=
-\langle\alpha|\tau|^2\rangle+P_\perp+
\langle\tau\cdot[W_S\omega+(S-\alpha I)W_\omega]\rangle.
$$

Funkcija $|\tau|^2$ je pri nultoj vrtložnosti reda $|\omega|^2$ pa i tamo izvod postoji. $P_\perp$ ima dimenziju $\mathsf T^{-5}$ i utječe na razvoj poprečnog rastezanja. U $F'$ je uzdužni član s dimenzijom $\mathsf T^{-4}$. Tablica [fields.csv](early_signal_physics/data/fields.csv) sadrži i RMS obiju komponenata $H_p\omega$ te trag i beztragni dio uzdužnog člana.

### Kako isti tlak utječe na buduću potrošnju

Za $C_B=BB^T-B^TB$ i $G=\langle S:C_B\rangle$ vrijedi $2\nu G=V+B_s$. Ako je $Q_B=SB-BS$, onda $S:\mathrm d C_B[X]=2Q_B:X$. Time se [pet doprinosa razvoju geometrije](PHYSICS_FIRST_PRESSURE_GEOMETRY_FEEDBACK.md) dobiva izravno iz $D_tS,D_tB$.

$$
\begin{aligned}
G'_{\mathrm{NS}}={}&\langle -S^2:C_B+2Q_B:Q_B\rangle
+\langle-\Omega^2:C_B-2Q_B:B\Omega\rangle\\
&-\langle H_p:C_B\rangle+2\langle Q_B:J\rangle
+\nu\langle\Delta S:C_B+2Q_B:\Delta B\rangle .
\end{aligned}
$$

Treći član $K_H$ je u $\mathsf L^{-2}\mathsf T^{-4}$. Za $G'_K$ dodaje se točno $\langle(\mathrm{sym}\nabla g):C_B+2Q_B:\nabla\mathrm{curl}\,g\rangle$. Provjeren je i $D''=2\nu(G'_K-\nu M')$ neovisnim izvodom iz ubrzanja. U [geometry.csv](early_signal_physics/data/geometry.csv) ostaju rotacija, tlak, varijacija deformacije, viskoznost i korekcija reza zasebno. Globalna nula $\langle B:J\rangle$ ne opravdava izostavljanje $\langle Q_B:J\rangle$.

## 4. Što se mijenja u stvarno sačuvanim poljima?

**Numerički nalaz.** Arhiv sadrži 10 646 vremenskih redaka u 46 serija. Detaljni dio koristi 753 puna Fourierova stanja sedam konfiguracija na 32³, 32³ uz pola koraka i 48³. Još 63 puna stanja pokrivaju kontrole iz ostalih sedam konfiguracija. Vremenski korak mjerenja izvoda je finiji od razmaka punih polja. Sve tri mrežne varijante iste konfiguracije računamo kao kontrole, a brojimo ih zasebno samo kad provjeravamo ponovljivost.

- U svih [34 zabilježena pada $L'$ kroz nulu](early_signal_physics/data/relative.csv) oba rubna uzorka imaju $Y>0$ i $\ell'<0$. Između njih $F'/F$ se smanjio, a $D'/D$ povećao.
- Na 21 paru punih presjeka s takvom promjenom znaka, **i na 21 neposredno prethodnom paru**, $\ell$ se skratila, RMS deformacija porasla, $V$ i $B_s$ porasli, pozitivni $O_\omega$ oslabio, a $K_H$ postao negativniji. Prije prijelaza su oba uzorka još imala $L'>0$. Vremenski redoslijed unutar pojedinog para ostaje nepoznat.
- Ista kombinacija promjena pojavila se u **339 od 642** ostala para s pozitivnim rastom na oba kraja. Čak i kad izuzmemo neposredne prethodnike ostaje 318 od 621. To je naknadna usporedba na istim serijama. Ne daje vrijeme preokreta.
- Tijekom 21 prijelaza uzdužni tlačni doprinos se smanjio u 6, a poprečni u 3 para. $K_H$ je negativan u svih 753 polja, uz oba predznaka ukupnog $G'_K$. Negativan tlačni doprinos može kočiti stvaranje gradijenata dok oni i dalje nastaju.

[Parovi i svi ostali intervali](early_signal_physics/data/all_intervals.csv) · [Provjere predznaka](early_signal_physics/data/window_checks.json) · [Materijalni rastav](early_signal_physics/data/material.csv)

### Zašto pad omjera ponekad prati i povećanje $Y'$

Slijede promjene između **punih** presjeka oko pada $L'$ na 48³. Sve brojke u posljednjih šest stupaca su u $10^{-3}\,\mathsf T^{-4}$. Prva tri doprinosa zbrojena daju promjenu $F'$. Oduzimanjem promjene $D'$ dobiva se posljednji stupac.

| Konfiguracija | Presjeci | $\Delta I_\omega$ | $\Delta O_\omega$ | $\Delta S_m$ | $\Delta F'$ | $\Delta D'$ | $\Delta Y'$ |
|---|---|---:|---:|---:|---:|---:|---:|
| Taylor, ν = 0,004 | 1,3 → 1,4 | +11,517 | −0,518 | −6,411 | +4,589 | +2,539 | **+2,050** |
| Smicanje 0,12 | 0,9 → 1,0 | +16,605 | −18,251 | +0,581 | −1,064 | +1,371 | −2,436 |
| Smicanje 0,24 | 0,8 → 0,9 | +12,745 | −15,393 | +1,287 | −1,361 | +1,300 | −2,661 |
| Fazni par + | 0,4 → 0,5 | +16,687 | −18,993 | +0,795 | −1,510 | +1,353 | −2,863 |
| Fazni par − | 1,4 → 1,5 | +18,867 | −18,705 | −0,312 | −0,150 | +1,457 | −1,606 |
| NEMESIS near | 0,003 → 0,0035 | −1,211 | −0,435 | +0,640 | −1,006 | +0,257 | −1,263 |
| NEMESIS tuned | 0,020 → 0,022 | −4,488 | −0,366 | +3,806 | −1,048 | +1,037 | −2,086 |

U Tayloru pri ν = 0,004 intenzitet više nego nadoknađuje pad druga dva doprinosa. $F'$ se povećava. Ipak $F$ raste toliko da $F'/F$ pada s 0,96314 na 0,91306, dok $D'/D$ raste s 0,90781 na 0,96857. U smicanju 0,12 pozitivan učinak intenziteta gotovo se poništava sa slabljenjem doprinosa promjene smjera. U oba NEMESIS polja slabi i doprinos intenziteta. Pad $O_\omega$ ne dokazuje da se svaka pojedina vrtložnica zakrenula izvan smjera rastezanja.

[Promjene na svim parovima s pozitivnim F](early_signal_physics/data/rate_changes.csv) uključuju izravnu provjeru $\Delta(F'/F)=\Delta F'/F_+-(F'_-/F_-)\Delta F/F_+$ i jednako za $D$. Indeksi označavaju lijevu i desnu stvarnu vrijednost. [Pojedini članovi na prijelazima](early_signal_physics/data/field_changes.csv) omogućuju provjeru i drugim rastavom iz §3.

### Usporedba preokreta i povrataka

Vrijeme pada izvoda u tablici dolazi iz gušćih skalarnih redaka na 48³. Oznaka „do kraja” znači da promjena nije opažena u promatranom rasponu. Usporedba vrijedi za numeričku evoluciju sa svojim rezom.

| Polje | $L'$ iz + u − | $Y'$ iz + u − | Što se dogodilo s enstrofijom i tlakom |
|---|---|---|---|
| Taylor ν = 0,004 | 1,34 – 1,36 | 4,64 – 4,66 | $Y(6)=+0{,}01891$. Poprečni tlak prelazi iz − u + u 1,3 – 1,4, što se preklapa s prvim signalom. Izvod poprečnog kvadrata prelazi u + u 1,4 – 1,5. Uzdužni tlak prelazi u − u 4,9 – 5,0. $F'$ pada kroz nulu u 5,36 – 5,38. Kasna osjetljivost na rez je velika. |
| 2D3C, smicanje 0 | 0,90 – 0,92 | 3,80 – 3,82 | $Y(5{,}2)=+0{,}50387$. Kod $u=(a(y,t),0,w(x,y,t))$ tlak je prostorno konstantan jer je $\mathrm{tr}(A^2)=0$. Oba signala mogu nastati i bez tlačne zakrivljenosti. |
| Smicanje 0,12 | 0,90 – 0,92 | 3,92 – 3,94 | $Y(5{,}2)=+0{,}51166$. Poprečni član iz + u − u 0,6 – 0,7 pa opet u + u 0,8 – 0,9. Uzdužni iz − u + tek u 1,2 – 1,3. |
| Smicanje 0,24 | 0,88 – 0,90 | 4,08 – 4,10 | $Y(5{,}2)=+0{,}51444$. Prijenos kinetičke energije u pojas $[2,4)$ vraća se u + u 5,18 – 5,20. Neto rast enstrofije tog pojasa pritom ostaje negativan. Potrebno profinjenje. |
| Fazni par + / − | 0,46 – 0,48 / 1,40 – 1,42 | nema do 2 | $Y(2)=+0{,}59471$ / $+0{,}38905$. Uzdužni tlak prelazi u + poslije prvog signala u paru +, a prije njega u paru −. |
| NEMESIS near, ν = 0,007905729 | 0,0030 – 0,0031 | isti raspon | $Y$ prelazi u + u 0,0008 – 0,0009, zatim u − u 0,0053 – 0,0054. Poprečni član ostaje negativan u spremljenim poljima. |
| NEMESIS tuned, ν = 0,007945 | 0,0200 – 0,0205 | isti raspon | $Y(0{,}04)=+0{,}000103$. Poprečni član prelazi u + već u 0,010 – 0,012. Promijenjeni su i početni podatak i ν. |

U izvornom `shear32half` pri ν = 0,004 padovi su u 0,899912 – 0,908911 i 3,881043 – 3,889425. Na $t=4$ još je $Y=+0{,}694505$. Za tu seriju postoje [zasebni tenzorski sažeci](early_signal_physics/data/original_geometry.csv) na dva udvostručenja. Drukčiji raspored koraka u `s12` čuvamo zasebno. [Arhivska MAC usporedba](PHYSICS_FIRST_PRETURN_HISTORY_AND_PRESSURE_ORDER.md) također bilježi drukčiji slijed. Pri Tayloru na 96³ uzdužni tlak prelazi u − u 4,5188 – 4,5367, poslije relativnog signala i prije pada $Y'$ u 4,7632 – 4,7802. Raniji privid vrha oko 7,063 ne opstaje na finijoj mreži prema [novijoj provjeri na mainu](PHYSICS_FIRST_ADVERSARIAL_SINGULARITY_STRESS.md).

## 5. Gdje se rast usporava i kako se opet pojača?

### Svaki primatelj i svaki uređeni par donora

Za projekcije u pojaseve $u_r$ pišemo $n_{pq}=-(u_p\cdot\nabla)u_q$. Za cijelu periodičku domenu svaki solenoidalni primatelj poništava gradijent tlaka pri sparivanju. Za energiju uzimamo $\langle u_r\cdot n_{pq}\rangle$, za enstrofiju $\langle\mathcal L u_r\cdot n_{pq}\rangle$. Derivacija drugog izraza uključuje po jedan član s izvornim $f=u_t$ u svakome od $r,p,q$. U $D'_r$ nelinearni je dio $2\nu\langle\mathcal L^2u_r\cdot n_{pq}\rangle$, a difuzija dolazi samo jednom po primatelju. Svi $f$ uključuju projiciranu silu i viskoznost.

Obrađeno je svih **94 125** uređenih trojki na 753 stanja, uključujući nule i povrate. Pojasevi su $[0,2),[2,4),[4,8),[8,16),[16,32)$ u $|k|$. Iznad njih nema podrške na tim rezovima. U [tablici primatelja](early_signal_physics/data/recipients.csv) sačuvana su i dva prazna pojasa iz izvornika. [Puna matrica](early_signal_physics/data/ordered.csv.gz)

Pri smicanju 0,12 na 48³ između 3,9 i 4,0 vrijedi $\Delta F'=-0{,}000868$, $\Delta D'=+0{,}017302$ i $\Delta Y'=-0{,}018169$. Uzdužni tlak tada **povećava** svoj doprinos za 0,001911, a orijentacijski doprinos raste za 0,007707. U potrošnji se zbrajaju $\Delta V=+0{,}013198$, $\Delta B_s=+0{,}016811$ i $\Delta D_\Delta=-0{,}012707$. Glavni neposredni učinak na pad $Y'$ ovdje je pojačana brzina rasta potrošnje. To se razlikuje od kasnijeg dijela ranog Taylora pri ν = 0,02.

| Veličina | [0,2) | [2,4) | [4,8) | [8,16) | [16,32) |
|---|---:|---:|---:|---:|---:|
| $Y_r$ u 4,0 | +0,03656 | −0,18915 | +0,76289 | +0,08539 | +0,00276 |
| $\Delta Y'_r$ od 3,9 do 4,0 | −0,02523 | +0,04864 | −0,06109 | +0,01943 | +0,000074 |

Najveći pad doprinosa $Y'$ dolazi upravo iz pojasa koji najviše hrani $Y$. Znak jedne stope ne otkriva znak njezine promjene.

U `near` pri 0,003 → 0,0035 raspad $\Delta Y'$ u jedinicama $10^{-3}\,\mathsf T^{-4}$ glasi −0,75565 od $A_*$, −0,11575 od uzdužnog tlaka, −0,26912 od $-2V$, −0,12687 od $-B_s$ i +0,00430 od $-D_\Delta$. Rez je manji od $10^{-12}$ u tim jedinicama. Zbroj −1,26309 prati stvarni kasniji pad enstrofije. U `tuned` pri 0,020 → 0,022 tlak djeluje u suprotnom smjeru, +1,65062 u istim jedinicama, dok je ukupna promjena −2,08587. Do kraja te serije nema opaženog pada enstrofije.

### Ponovno jačanje na već spremljenom jakom 3D polju

Neovisno su pročitana još [1 775 redaka osam kontrola](early_signal_physics/data/stress.csv) i [17 objavljenih tenzorskih presjeka](early_signal_physics/data/stress_geometry.csv) iz [prvih šest kontrola](PHYSICS_FIRST_ADVERSARIAL_SINGULARITY_STRESS.md) i [dviju finijih mreža](PHYSICS_FIRST_CUMULATIVE_PRESSURE_COMPENSATION.md). Riječ je o istom početnom podatku s $Z_0=1000$, ν = 0,01 na 48³, 64³, 80³, 96³, 112³, 128³ i vremenskim polovicama na 48³ i 80³. Nije ponovljena optimizacija ni evolucija. Ovi zapisi nisu uključeni u prethodnih 46.

U svih osam povijesti $L'$ promijeni predznak u − blizu 0,0005, $\ell$ se kroz uzorke skraćuje, $D''>0$, a $Y$ i $Y'$ ostaju pozitivni. Nakon najmanjeg opaženog $Y'$ na svakoj mreži slijedi njegovo ponovno povećanje prije izvornog upozorenja o repu ili do planiranog kraja. Na 80³ uz pola koraka i 96³ minimum je u 0,0061446 odnosno 0,0061434. Na 112³ i 128³ je u 0,00613426 i 0,00613395. Na 48³ smješten je kasnije, oko 0,00657.

| 96³ | $L$ | $F'$ | $D'$ | $Y'$ |
|---|---:|---:|---:|---:|
| 0,00614336, minimum $Y'$ | 129,48 | 2 405 964 | 89 533 | 2 316 431 |
| 0,01194713, prvi uzorak udvostručenja | 63,88 | 4 567 407 | 300 612 | 4 266 796 |
| 0,01420645, zadnji čvor prije upozorenja | 46,01 | 5 751 537 | 503 913 | 5 247 624 |

Od minimuma do zadnjeg retka tablice $\Delta F'=+3\,345\,573$ nadjačava $\Delta D'=+414\,380$. Povećanje $Y'$ od 2 931 193 nastaje dok i sama brzina povećanja potrošnje raste. Na udvostručenju je $P_\parallel=-31{,}52\cdot10^6$ i $K_H=-10{,}24\cdot10^9$ u pripadnim različitim jedinicama. Geometrijski doprinos deformacije u $G'$ je $+19{,}79\cdot10^9$, pa i nakon rotacije, tlaka, heterogenosti i viskoznosti ostaje $G'_{\mathrm{NS}}=+4{,}34\cdot10^9$ i $G'_K=+3{,}66\cdot10^9$. To je primjer obnovljenog jačanja usprkos oba negativna tlačna člana. Nema tenzorskog presjeka točno u minimumu pa ostaje neprovjereno kada je promjena svakog člana započela. Upozoravajući završni redak na 96³, 0,01426368, zadržan je u izvornom zapisu.

### Isti 80³ zapis otkriva što se prvo obnovilo

Na 80³ uz pola koraka postoje i gušći izvorni rastavi $F'$ po članovima jednadžbe. Svih 333 retka u `n80half`, `signed80half` i `signed80split` jednaka su u svim zajedničkim stupcima. Brojimo jednu putanju. U ovom rastavu konvekcija i tlak nose izvorni Galerkinov rez. Ovdje je Hessian **rezanog** tlaka. U §3 za $P_\parallel$ koristimo puni Hessian s odvojenom korekcijom reza.

| Uzorak | Vrijeme | Izmjereni događaj |
|---:|---:|---|
| 63 | 0,00239251 | Najmanji konvektivni doprinos u $F'$ |
| 165 | 0,00610865 | Najmanji $F'$ |
| 166 | 0,00614456 | Najmanji $Y'$, još uvijek pozitivan |
| 177 | 0,00653894 | Najveći pozitivni beztragni tlačni doprinos |

Konvektivni doprinos počinje se vraćati znatno prije ukupnog $F'$. Od minimuma $Y'$ do kraja na 0,012 ima **166 uzastopnih intervala**. U svakom od njih raste $Y'$, konvektivni doprinos raste, a tlačni doprinos i viskozni doprinos u $F'$ postaju negativniji. Raste i $D'$. Ukupna razlika u $10^6\,\mathsf T^{-4}$ glasi

$$
\Delta Y' = \underbrace{22.84619}_{\mathrm{konvekcija}}
-\underbrace{20.71980}_{\mathrm{tlak}}
-\underbrace{0.10133}_{\mathrm{viskoznost\ u\ proizvodnji}}
-\underbrace{0.19709}_{\Delta D'}=1.82797 .
$$

Tlačni dio već sadrži −11,98948 od traga i −8,73033 od beztragnog dijela. Beztragni doprinos doseže maksimum jedanaest uzoraka **nakon** početka oporavka $Y'$. Ovdje jača konvektivni doprinos dovoljno da prevlada sve tri suprotne promjene. Vremena ekstrema odnose se na čvorove. Propisana dinamika nije mijenjana. [Svaki korak rastava](early_signal_physics/data/stress_feedback.csv) · [Otisci i zbrojevi](early_signal_physics/data/stress_feedback.json)

## 6. Što se događa istom komadu fluida?

**Zasebna kasna putanja.** Za Taylor–Green pri ν = 0,002 na 96³, 128³ i 160³ koriste se već spremljene [materijalne oznake i kanali](spatial_zone_replay/channels_summary.json) u razdoblju 35,095386 – 38,935386. MAC račun koristi reflektirani oktant, diskretni simbol derivacije i fizičke rezove $|k|=4,16$. A je na početku tog razdoblja petina ćelija s najvećim $|\omega_H|^2/2$, B je komplement. Oznaka se konzervativno prenosi kroz iste stadije bez ponovnog izbora jezgre. Postoji numerička difuzija oznake. Lokalna bilanca koristi izvorni MAC gradijentni produkt, koji se točno zbraja do globalnog diskretnog $Z$. Lokalna gustoća tog produkta i lokalna gustoća kvadrata rotora nisu zamjenjive.

U [324 sačuvana vremenska retka](early_signal_physics/data/channels.csv) provjeren je saldo $Y_{H,B}=C_{AB}+C_{BB}+V_B+M_B$. Prvi indeks u $C$ označava zonu izvora projicirane sile, drugi označava primatelja. $M_B$ je izvod pomične oznake, $M_A+M_B=0$. Puni tlak već je u $C$. Tlačni dijelovi maskiranih izvora poništavaju se u zbroju po izvorima za fiksnog primatelja. Njihovo ponovno dodavanje promijenilo bi rezultat.

Na 23 [puna tenzorska čvora](early_signal_physics/data/tensor_totals.csv) provjereno je svih $2^2\cdot3^4=324$ interakcija za svaku od dviju bilanci, energije i enstrofije. Za 128³ ima 17 čvorova, za druge dvije mreže po tri. Dva indeksa primateljskih pojaseva zadržana su jer projekcije unutar zone gube globalnu ortogonalnost. U sva 23 čvora obje zone imaju **negativan** ukupni $Y$, a B ima negativan kinetički tlačni rad. Ipak, na 37,015386 visoki pojas u B raste na sve tri mreže.

Na 128³ u tom času dobivamo

| Doprinos u B | $Y$ u $\mathsf T^{-3}$ |
|---|---:|
| niski pojas | −0,001233240 |
| srednji pojas | −0,002209333 |
| visoki pojas | +0,000110948 |
| svi križni primateljski članovi | +0,000115453 |
| cijela B | **−0,003216171** |
| cijeli fluid A + B | **−0,004930760** |

Od unosa iz A u visoki pojas B od +0,000480503, par srednji–srednji daje +0,000459947. To je udio u konkretnom kanalu. Na istom čvoru zasebno je izmjeren jednak ulaz i izlaz 0,06533994 u $\mathsf T^{-1}$ kroz trenutačni profil oznake A. Uz ulazni i izlazni tlak 0,00088855 i 0,00028076 rad je +0,000039713 u A i suprotan u B u $\mathsf L^2\mathsf T^{-3}$. To je tok energije zbog tlaka. Ne dodaje se saldu enstrofije i ne mjeri neto prolazak čestica kroz idealnu materijalnu plohu.

### Zašto je visoki pojas u B prvo pao pa opet rastao?

Na 128³ uz minmod promjene četiriju članova između stvarnih susjednih uzoraka daju sljedeću razliku u $10^{-6}\,\mathsf T^{-3}$.

| Vrijeme | $\Delta C_{AB}$ | $\Delta C_{BB}$ | $\Delta V_B$ | $\Delta M_B$ | $\Delta Y_{H,B}$ |
|---|---:|---:|---:|---:|---:|
| 35,0954 → 35,1554 | +40,713 | −40,264 | +0,873 | −11,893 | **−10,571** |
| 35,7554 → 35,8154 | +10,660 | −5,515 | +0,577 | −2,053 | **+3,669** |

Pri prvom prijelazu promjene dvaju izvora skoro se poništavaju. Preostala promjena triju članova bez pomaka oznake bila bi pozitivna. Pad doprinosa gibanja oznake prevladava. Pri povratku se taj doprinos i dalje smanjuje, ali povećani unos iz A sad nadjačava oba nepovoljna pomaka. Sam zbroj $C_{AB}+C_{BB}+V_B$ ostaje negativan na sva četiri čvora. Iznos pomičnog člana zato je bitan i za sam znak. Ovo je rastav izmjerenih razlika. Nema simulacije sa zamrznutom oznakom.

Visoki pojas globalno se vraća u + u 36,0554 – 36,1154. Visoki pojas u A prelazi u + u 36,2954 – 36,3554 i pada u − u 38,1554 – 38,2154. Uz upwind na 128³ pad i povrat B pomaknuti su u 35,3354 – 35,3654 i 35,5454 – 35,5754. Na 96³ i 160³ minmod taj par prijelaza B nije opažen. Stoga je pripisivanje prvoga pada promjeni oznake **ovisno o diskretizaciji**. Puna matrica po pojasevima nema čvorove na oba kraja tih kratkih epizoda. Dominacija srednjeg para u obližnjem čvoru ne identificira koji je par izazvao sam povrat.

Kroz cijeli prozor na 128³ uz minmod Simpsonov zbroj za B daje +0,00185046 iz A, +0,00226136 iz B, −0,00412752 od viskoznog člana i +0,00035950 od gibanja oznake. Razlika krajnjih pohrana iznosi +0,0003438000 u $\mathsf T^{-2}$, a pogreška integrala je $2{,}04\cdot10^{-9}$. [Svi povratci](early_signal_physics/data/zone_events.csv) · [Doprinosi prijelazima](early_signal_physics/data/zone_changes.csv) · [Oba ruba, dvije kvadrature i dvije gustoće](early_signal_physics/data/zone_integrals.csv)

## 7. Kontrole i granice zaključka

**Isti polinom, dva izvoda.** Neka je $h=(I-P_K)\Pi(u\times\omega)$. Deriviranjem rotacijskog oblika proizvodnje po smjeru $h$ dobivamo

$$
Y'_{\mathrm{NS}}-Y'_K=\langle|\nabla h|^2\rangle+
\langle\mathcal L u\cdot(h\times\omega+u\times\mathrm{curl}\,h)\rangle .
$$

Član s izvodom primatelja daje prvi kvadrat, a $D'$ se ne mijenja jer $h$ nema zajedničkih modova s $u$. Zadržana su oba redoslijeda miješanih članova. NS tangenta iskazuje trenutačan izvod na punoj jednadžbi kroz konkretno spremljeno polje. Ne znamo bi li kontinuumska putanja prošla kroz drugi čvor para.

| Pad iz + u − između dvaju punih polja | Galerkin | Isti znak na oba kraja uz pune NS tangente |
|---|---:|---:|
| $L'$ | 21 | 21 |
| $Y'$ | 15 | 7 |
| $F'$ | 5 | 0 |

Riječ je o susjednim punim presjecima, različite gustoće od izvornih skalarnih redaka. Na Tayloru pri ν = 0,004 i 48³ u 1,3 → 1,4 imamo $L'_K$ od +0,39333 do −0,39462 i $L'_{\mathrm{NS}}$ od +0,39358 do −0,39379. Na istoj mreži u 4,7 pak $Y'_K=-0{,}018931$, a $Y'_{\mathrm{NS}}=+0{,}488169$. Razlika +0,507100 dolazi iz +1,996176 − 0,158939 − 1,330138. Čak i kada bi kvadrat bio velik, miješani članovi nisu zanemarivi. [Izvodi i svi predznaci](early_signal_physics/data/tangents.csv)

- **Izvorni Taylor ν = 0,02.** Obje mreže imaju 534 koraka do 12. Razlika u zajedničkoj relativnoj normi H² na kraju je 0,00589834. Izvorna stroga kontrola nije prošla. Ovdje nema neovisne vremenske polovice za taj rani slijed. [Izvorna ograničenja](../shift_feedback/README.md)
- **Prostorna i vremenska osjetljivost.** Na smicanju 0,12 u 4,0 Galerkinov $Y'$ na 32³ iznosi −0,020329, uz pola koraka −0,020331, ali pune tangente daju oko +0,03987. Na 48³ odgovarajući iznosi su −0,013668 i −0,005579. Na Tayloru ν = 0,004 u 6,0 $Y$ prelazi s 0,15377 na 32³ preko 0,01891 na 48³ do 0,01147 na 64³ s korakom 0,01. Maksimalni udjeli repa su 0,33051, 0,11372 i 0,03233. U smicanju 0,24 na 48³ najveći omjer koraka i preporučenog koraka iznosi 1,129. Ti su rezultati označeni za profinjenje. [Sve kontrole](early_signal_physics/data/controls.csv)
- **Algebra i tlak.** Uz $3K<N$ za uređene trilinearne radove i više od $4K$ čvorova po osi za četvrti stupanj, najveći apsolutni defekt $Y'_r$ prema izvornim pojasevima iznosi $4{,}45\cdot10^{-14}$. Za trag Hessiana je ispod $2{,}71\cdot10^{-15}$ RMS, za rastav $G'$ ispod $1{,}1\cdot10^{-12}$, za $D''$ ispod $4{,}56\cdot10^{-15}$. Neovisna rotacijska provjera izvoda ima defekt ispod $3{,}90\cdot10^{-14}$. To su aritmetičke provjere. Veličina izostavljene pune sile je zaseban stupac `residual_rms`. [Provjere](early_signal_physics/data/checks.json)
- **Orijentacija zahtijeva zasebnu kontrolu.** Podjela smjerova sadrži omjer pa konačna kvadratura ne integrira sve članove egzaktno. Na 63 čvora oko ranih prijelaza pad $O_\omega$ ostaje na svih 42 para i na gušćoj i na pomaknutoj kvadraturi te u punoj tangenti. Najmanji pad na gušćoj mreži iznosi oko 0,000366. Razlike prema osnovnoj kvadraturi dosežu 0,0000223 i 0,0000522. U kasnim poljima razlika izravnog i materijalnog izvoda poprečnog kvadrata doseže **0,01611**. Za taj član nema potvrde kvantitativne konvergencije kroz cijelu putanju.
- **Povratci i nule.** Zadržani su svi izvorni uzorci, uključujući nule, promjene suprotnog smjera i zadnji čvor. Pri popisu predznaka iznosi do $10^{-9}$ po apsolutnoj vrijednosti ostaju nerazlučeni. Stupac `unresolved` broji takve međučvorove. Nisu umetnute nule između sačuvanih vremena. [Doseg svakog signala](early_signal_physics/data/signals.csv)

**Fizikalni zaključak.** Vrtložnost može dobivati finije gradijente dok joj ukupna jačina pada. Rastuća potrošnja može sustići proizvodnju koja još raste. Doprinos orijentacije može oslabjeti, a učinak intenziteta to više nego nadoknaditi. Isti tlak može djelovati suprotno na trenutnu proizvodnju i na stvaranje budućih gradijenata. Prostorni prijenos može vratiti rast jednom pojasu dok ukupni rast obje zone ostaje negativan. Redoslijed i trajanje tih promjena ovise o istom polju i cijeloj njegovoj povijesti. Za izvorni Taylor u ključnim trenucima **ostaje neprovjeren** pojedinačni doprinos lokalnoga tlaka, zakretanja, deformacije i međupojasnog rada. Ovdje nema tvrdnje o globalnoj regularnosti. ¾D₃ ostaje netaknuto.
