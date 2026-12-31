# NEMESIS · može li se H obnoviti između dva rekorda?

**NUMERIČKI, periodički problem. GLOBAL REGULARITY — OPEN.** [Analitički audit i otvorena nejednakost (G9)](../H_SIGNED_BLOCK_SOURCE_AUDIT.md) · [izvorni prioritet](../PRIORITY_H_REGENERATION_SIGNED_BLOCKS.md) · [prognoze i kriteriji](PLAN.md).

U pokusu quick s malom 3D smetnjom dobivamo četiri udvostručenja na istoj putanji. Unutar dovršenog bloka J=2 vide se tri odvojena povrata kinetičke energije u niski pojas i jedan pad enstrofije s povratkom na rekord. Prva dva dotoka prate **pad** H, treći prati njegov **rast**. Znak primitka pojasa sam ne određuje znak obnove. Ograničenja ispod odnose se na konačne diskretne račune. Nema certifikata kontinuirane 3DNS na torusu ni prijenosa na $\mathbb R^3$.

![Četiri dosega i povratak H u pokusu quick](quick.png)

## Razina provjere

- [status po putanji i bloku, SHA-256, divergencije i ostaci](status.csv) · [usporedbe rezova i koraka](convergence.csv)
- [potpune potpisane bilance](blocks.csv) · [prvi dosezi, prijelazi i povratci po svim pojasevima](histories.json) · [izvorne serije](data/)
- [stvarni svježi rad na pulseBhalf](fresh_pulseBhalf.csv) · [vremenski trokuti na pulseA](order_.0125.json) · [neuspjela kvadratura](quadrature_fail.json)

Zapis koristi prostorne prosjeke na $[0,2\pi]^3$, $E=\langle|u|^2\rangle/2$, $Z=\langle|\omega|^2\rangle/2$, $h_0=0.05$. U svakoj formuli isti je početak $a=0$. Stupci err1 i err3 daju potpisani integral iz (1) odnosno (3) umanjen za izravni prosjek. U (3) koristi se stvarna tangenta diskretnog sustava $R/\mu=(Y'+2D')/(Y+2D)-Y/(2Z)$ samo gdje je $A>h_0$. Usporedba ispituje derivacije, kvadraturu i rubove jedne putanje. Oba računa koriste iste podatke. Točnost kontinuiranog rješenja iz njih ne slijedi.

| Putanja | J | Kraj bloka | $\overline L_H$ | $\Delta_J$ | err1 | err3 | Jensen | Pad E |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ref 64³ | 1 | 3,765478 | 1,050225 | 0,246759 | −4,48e−7 | −3,65e−7 | 0,019400 | 0,020258 |
| ref 96³ | 1 | 3,754145 | 1,054430 | 0,246640 | −4,55e−7 | −3,73e−7 | 0,019319 | 0,020168 |
| ref 96³ pola | 1 | 3,754144 | 1,054430 | 0,246640 | −5,69e−8 | −4,67e−8 | 0,019319 | 0,020168 |
| pulseBhalf | 1 | 6,354413 | 0,014395 | 0,288157 | −4,17e−8 | −2,27e−8 | 0,021864 | 0,131678 |
| long5half | 2 | 6,583953 | 0,053799 | 0,000036 | −4,35e−10 | −3,45e−11 | 0,00005255 | 0,00010927 |
| quickBhalf | 2 | 13,068933 | 0,037522 | 0,033212 | −2,17e−7 | −2,03e−8 | 0,00267048 | 0,02675712 |
| inv72half, 2D3C | 4 | 27,426177 | 0 | 0 | −4,39e−10 | +3,64e−10 | 0,00011090 | 0,00761626 |

Na referentnom 96³ s pola koraka maksimum H je pri 1,155896, prvi doseg pri 2,074685. Povrat u niski pojas traje od 3,870776 do 5,416778, tek nakon J=1. H pada s 0,076997 na 0,023032. Neto primici ispod 2, od 2 do 4 i od 4 naviše su +0,025408, −0,083369 i +0,057961. Vrh je 6,379427 puta početni Z. Otvoreni J=2 ne dobiva Jensenovu cijenu. Na [0,9] ostatak Z iznosi −1,06615e−4, energije −5,84e−7.

## Zašto je J=2 važan

Na quickBhalf prvi dosezi su 1,466639, 2,533104, 4,009339 i 13,068933. Pri 8,291638 Z doseže 15,68632 početnih Z. H je najniži u tom izletu pri 9,625495. Z prestaje padati pri 11,040751, nakon pada od 4,903 %, te ponovno doseže prethodni rekord pri 12,742521. H je počeo rasti 1,41526 vremena prije minimuma Z i 3,11703 prije povratka na rekord. To je redoslijed na ovom polju.

| Pozitivan niski dotok unutar J=2 | H na početku | H na kraju | primitak ispod 2 | od 2 do 4 | 4 i više |
|---|---:|---:|---:|---:|---:|
| 3,832685 do 5,137381 | 0,026927 | 0,011014 | +0,015516 | −0,080465 | +0,064949 |
| 7,018870 do 8,421970 | 0,002543 | −0,000171 | +0,011059 | −0,016434 | +0,005375 |
| 10,180374 do 11,628850 | −0,000776 | 0,000713 | +0,008514 | −0,006477 | −0,002037 |

Od ukupnog pada E unutar bloka 0,01319864 otpada na vrijeme izvan fronte, 0,01087742 na rez praga, 0,00001058 na Jensenov jaz i 0,00267048 na donju cijenu. Ostatak je pogreška integracije. Nijedna cijena ne pribraja se dvaput.

**KONTRATEST izostavljanju povrata.** Koristimo točno preslikavanje $u_c(t)=cu(ct)$ s $\nu_c=c\nu$, pri čemu se H i A dijele s c, vremena množe s $1/c$, a prag ostaje 0,05. Pri $c=0.005$ na quickBhalf obje početne vrijednosti logaritma ostaju nula. U J=2 doprinos prije bloka je +5,692825, na fronti unutar bloka −1,355926, a izvan nje unutar bloka **+0,028647**. Izravno je 4,365547 s $\Delta_2=0,545086$. Izostavljanje samo tog izleta griješi mnogo više od ostataka 6,14e−7 i 1,32e−6. U neskaliranom slučaju obnova tijekom izleta ostaje ispod praga. Na pulseBhalf uz $c=0.02$ doprinos izvan fronte u J=1 je +0,268399 i početni $L_A(0)=2,442620$. Ta potonja kontrola testira i nenulti rub izvan teorijskog izbora praga. Preslikane putanje nisu novi neovisni pokusi.

## Polja, tlak i vremenski redoslijed

Referenca je nezavisno implementirana prema javnoj definiciji u prioritetu. MAC ima centrirani konzervativni tok kroz pozitivne stranice, Poissonovu projekciju u svakoj fazi SSPRK3, diskretni simbol Laplacea i stvarni radijus za razvrstavanje. FFT se koristi za projekciju i dijagnostiku. To je prostorna diferencijska shema. Parametri pilota i naknadnih kontrola su u cases.py, more.py i runs.py. U oba 3D rješavača tangenta je polarizacija projicirane desne strane na $u\pm u_t$.

U spectral.py su svi pravokutni rezovi $(k_x,k_y,k_z)$, $\nu$, koraci, pomaci i krajevi u polju large. RK4 koristi puni rotacijski oblik s Lerayevom projekcijom, bez forsiranja i s više od $3K_i$ točaka u svakom smjeru za kvadratni produkt. Pomak 0,37 dijela mreže unosi se fazom i uklanja na povratku u Fourierov prostor. Za maskirane kontrakcije četiri faktora razmak je veći od $4K_i$. Nema pretpostavke sferne rezolucije iz pravokutnog reza.

Polazna familija je $u_0=(\sin y+\epsilon\cos(z+\phi),\epsilon\sin z,\beta\cos x+\epsilon\cos y+P)$. Za long i referencu $P=0$. Za dodatne pakete definiramo $G=1+1.6\cos y+0.9\cos(2y)$, $P=\beta\sqrt{r/(4Z_p)}\,p$, $Z_p=\langle|\nabla p|^2\rangle/2$.

| pokus | p | r | β | ε | ν |
|---|---|---:|---:|---:|---:|
| pulse A/B/Bhalf | $G\cos(5x)$ | 3 | 1,5 | 1e−5 | 0,0016 |
| pulse C | isto | 3 | 1,5 | 0,001 | 0,0016 |
| deep | $G(\cos(6x)-0.4\sin(6x)\sin y)$ | 5 | 1,5 | 1e−8 | 0,00014 |
| quick | isto | 3 | 0,85 | 1e−6 | 0,0001 |

Polja su solenoidalna. Pomoćna pretraga search.py radi u invarijantnom podprostoru s dva vala bez nagiba. Odabrani kandidati nakon promjene faze i dodavanja smetnje ponovno se rješavaju od nule u 3D. Neovisni invariant.py koristi zatvorenu dinamiku 2D3C, $\epsilon=0$, $P=0$, $\beta=1.5$, $\nu=2\cdot10^{-6}$ i konačan rez po y. Njegov J=4 za $c=0.0005$ daje 4,015039 i $\Delta_4=0,014476$. Riječ je o kontroli drukčije klase.

### Stvarni svježi doprinos i trzaj

Za pulse spremamo polja svakih 0,25 do 7. fresh.py ih ponovno provjerava tijekom evolucije. Na svakoj snimci koristi se $K=0.85(1+Z)^{3/10}$, $M=2^{100}(1+Z/\nu^2)$, $N=2^{100}M$, $q_0=(8\mu)^{1/3}$, $L_{\rm low}=\min(q_0/4,(\mu\sqrt Z)^{2/7})$, $c_\theta=c=2^{-100}$. To je numerički izbor parametara maski. $L_{\rm low}<1$, obje gornje granice leže iznad reza, niski primatelji prazni, $X_*=X$. Izlazni rez iz MID-OUTPUT ispod je prve nenulte ljuske. Za Hessian ostaju $q>q_0$ osim parova najveće ljuske m s $m\ge8q$ i $q^5\le8\mu m^2$. Razlike kumulativnih kvadrata uključuju oba poretka i jednu dijagonalu. Srednja vrijednost kvadrata deformacije na torusu izdvojena je u stupcu mean, izvan pozitivnih dijadskih izlaza. Taj izbor utječe na broj. U punoj usporedbi R_exact_field srednja vrijednost je uključena. Diskretna evolucija ima vlastiti R_Gal i razliku cut. Maske se ne koriste u rješavaču jednadžbe.

Na ovim prefiksima $s=0$, $f=P_t(u-e^{-\nu tL}u_0)$ i $h=f-tP_te^{-\nu tL}F(0)$. Jednadžba za $\mathcal H$ izračunana je punom projiciranom tangentom, uključujući $\nu(LF-DF[u]Lu)$. Za pulseBhalf u 3,75 vrijedi $A=0,053014$, $R_{\mathrm fresh}=+0,196173$, $R_{\mathrm Gal}=-0,055817$ i $R_h=19,931072$. Uklonjeni početni član može biti velik na konačnom vremenu. To je konkretna provjera zašto se u (3) ne smije zamijeniti brojnik. Na B i Bhalf najveća razlika h prema trapeznom integralu stvarnog trzaja pada s 0,002814 na 0,000704, a za $R_h$ s 0,010479 na 0,002625. Najveći ostatak jednadžbe za trzaj na tim snimkama je 1,43e−14. Uzorci nisu kontinuirani integral (4).

Za pulseA na istom zamrznutom završnom polju pri 3,75 order.py razdvaja dva trokuta. Polovica diskretne dijagonale ide svakom. Stupci B_Nv i B_vN u tablicama snimaka odnose se na simetrična mjesta forme, dok se ovdje razvrstava prema vremenu izvora.

| korak | kasnije $\mathcal H_N$ | kasnije $\mathcal H_\nu$ | zbroj na jednom mjestu | u kvadratu oba mjesta |
|---|---:|---:|---:|---:|
| 0,025 | +0,143660 | −0,503549 | −0,359889 | −0,719777 |
| 0,0125 | +0,143738 | −0,503676 | −0,359937 | −0,719875 |

Razlika trokutnog zbroja prema izravnoj polarizaciji je ispod 5e−15. Razlika krajnjeg koeficijenta polja na dva koraka iznosi najviše 4,42e−7. Predznaci se ovime ne generaliziraju.


## Prostorna i vremenska provjera, uključujući neuspjehe

Na quick mijenjamo rezove A (9,96,3), B (11,112,4) i C (14,120,5). Btime je B s 0,0125 umjesto 0,025. Bhalf dodaje pomak mreže na Btime. C ide do 13,25, ostali do 14,25.

| Provjera do J=2 | najveća relativna razlika prva četiri vremena | apsolutna razlika prosjeka | najveći rubni udio D na drugoj putanji |
|---|---:|---:|---:|
| A prema B | 2,45e−10 | 2,79e−14 | 5,36e−7 |
| B prema Btime | 1,28e−6 | 6,18e−10 | 5,36e−7 |
| Btime prema Bhalf | 8,88e−16 | 1,87e−16 | 5,36e−7 |
| Btime prema C | 3,08e−11 | 6,79e−14 | 4,14e−9 |

Na A rubni udio D doseže 0,06565 i zato zadržavamo upozorenje iako se vremena slažu. C daje $t_4=13.0689331233$. Na quickBhalf do 14,25 najveće divergencije polja i desne strane su 8,40e−15 i 1,68e−14, najveći apsolutni zbroj nelinearnih primitaka pojaseva 2,33e−16, pogreška zbroja Y po pojasevima 2,46e−14. Ostaci E i Z do kraja su −2,01e−11 i −1,00e−6. U tim pokusima s malim 3D smetnjama nije dokazana stabilnost prema velikim promjenama početne geometrije.

- **FAIL prostornog zgusnuća.** Za mix se četvrti doseg mijenja s 5,9274 na 6,0386, za jet osmi s 8,2121 na 6,7487. Na long je $t_8$ redom 17,8457, 17,0156 i 16,9883 s rubnim udjelom D 0,787 do 0,856. Nijedan od tih 3D rezultata ne potvrđuje J=4. Dobar rezultat long do J=2 ima ograničen vremenski doseg.
- **FAIL deep.** A i Bhalf se do četvrtog dosega razlikuju za 6,08 % uz velike repove. B i Bshift pri 0,025 završili su prekoračenjem raspona FP64 neposredno nakon posljednjih konačnih redaka pri 18,275 i 18,35. Izvorni brojevi ostaju u CSV-u. Naknadno za usporedbu obrađujemo zajednički prefiks samo do 14, prije snažnog rasta repa na B. Polovični korak Bhalf dolazi do 19,5 uz visok rep i ostatak Z oko −2,16. Numerička nestabilnost ne daje dokaz singularnosti.
- **FAIL kvadrature.** Kod malih skaliranih pragova prvi račun s 12 Gaussovih čvorova po intervalu griješio je i za 0,446. Sačuvan je u quadrature_fail.json. Sada se uz pragove dodaje 14 geometrijskih podjela sa svake dostupne strane. Kontrola inv72half pri $c=0.0005$ daje za J=4 pogreške manje od 2e−9. Nema opće intervalne garancije.

Za svaki zapis interpoliramo Z i Y zasebnim Hermiteovim kubicima iz $(Z,Y)$ i $(Y,Y')$, D iz $(D,D')$, E iz $(E,-2\nu Z)$, tokove kubičnim splajnom. Maksimum koristi sve ekstreme kubika Z i povratke na prethodnu razinu. Znakovi se traže na osam podintervala između uzoraka uz dodatne rezove. Podaci ne isključuju nevidljive dodire ni oscilacije ispod razlučivosti. raw_band_contacts bilježi pronađene kontakte i nagibe, all_bands ima unutarnje prijelaze s nagibom iznad $10^{-10}c^4$ po apsolutnoj vrijednosti. Vrlo rani mali prijelazi mogu biti interpolacijski artefakti. F_net, F_up i F_loss integriraju sve znakove, uključujući slabe. Rubovi pojaseva su 0, 2, 4, 8, 16 i beskonačno.

U blocks.csv early, on_in i off_in razlažu integral iz (1) na prefiks, frontu unutar bloka i ostatak bloka. on i off već uključuju prefiks. Ne zbrajati ta dva rastava. edgeH i edgeA su rubne vrijednosti koje se **oduzimaju**. Za complete=False masa još nije puna, L je samo djelomični integral podijeljen s $J\log 2$, a price je prazan. U status.csv globalni ostaci vrijede do kraja obrađenog zapisa, lokalni su u blocks.csv. tail mjeri udio D iznad $L_h>(2\sin(\pi/3)/h)^2$ za MAC ili u modovima s barem jednom komponentom od 80 % odgovarajućeg reza nadalje za Galerkin. To je opservacija unutar reza. Rep izvan reza nije certificiran.

WITHIN ispituje samo unaprijed postavljene tolerancije 1 % za vremena i 0,01 za prosjek. Dodatna zastavica REFINE_TAIL je naknadno upozorenje iznad 2 % rubnog D. PILOT je istraživački pokus. NUMERICAL je konačna diskretna kontrola. Nijedan status ne dokazuje beskonačnu povijest. Ukupno je obrađeno 40 izvornih zapisa, među njima dva prekinuta, i 17 skaliranih provjera. Broj 169 uključuje nedovršene retke i ponavljanja istih podataka pri skaliranju.

## Ponavljanje

Pokrenuti iz ovog direktorija. Korišteni su Python 3, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, matplotlib, g++ sa C++17 i libfftw3.so.3. Bez mrežnih ulaza.

```bash
bash reproduce.sh check
bash reproduce.sh full
```

Prva naredba obnavlja integrale iz serija i provjerava spremljene tablice, reference, rezove, rubove, kvadraturu i trokute. Druga kompajlira i ponavlja sve simulacije u novom privremenom direktoriju. Zahtijeva prostor za privremena puna polja. Na drugom procesoru očekuju se razlike zaokruživanja, posebno u nedovoljno razlučenim pokusima. Početne prognoze u PLAN.md su radni zapis po fazama. Nema tvrdnje o vanjski ovjerenoj preregistraciji.
