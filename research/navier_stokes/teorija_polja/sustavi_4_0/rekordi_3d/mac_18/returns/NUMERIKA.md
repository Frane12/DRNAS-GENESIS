# Provjera istih polja i vremena

Početni main je bio 8f1ca5414fe23b164070ddeb56ebd64c9530e06c. Tijekom rada provjereni su i uključeni [audit 64³](../../../systems_adversarial/ARCHIVE_SHEAR64_SIGNED_SUBTRACTION_AUDIT.md), [materijalni prijenos](../../../systems_adversarial/MATERIAL_TRACER_FORWARD_DUALITY.md) i [usporedba 64³ i 96³](../../../systems_adversarial/ARCHIVE_SHEAR64_96_MATCHED_AUDIT.md). Svi rezultati u ovom dokumentu su numerički za konačne prefikse na periodičkoj kocki stranice $2\pi$. Nema prijenosa certifikata na $\mathbb R^3$.

## Izvori i dvije normalizacije

- [ZA_CODEX.md je u paketu zadt](https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadt/DRNAS_Codex_globalni_mehanizam_po_klasama.zip). Provjeren SHA-256 paketa i sve stavke njegova manifesta. Sadrži tri rekordna polja, završno polje, tablice i CPU izvor.
- [Povezani 64³](https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/DRNAS-1798571103928-64x3-1798571120199.zip), [arhivirani 64³ na pola koraka](../../../../../mobile_archives/DRNAS-1798567840679-64x3-1798567886865/README.md) i [dodatni puni 96³](https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/DRNAS-1798654265967-96x3-1798654315241.zip) provjereni su postojećim verify_transit.py. Posljednji ZIP ima drugo ime od onog u uputi. Bitovno se podudaraju sva četiri dostupna polja i band_dynamics.csv iz paketa. To nisu dvije neovisne putanje.
- Referentne izvorne tablice history.csv koriste $E=\langle|u|^2\rangle/2$ i $Z=\langle|\omega|^2\rangle/2$. Novu Z, Y, Zpp i pojasni Zdot iz feedback i band_dynamics dijelimo s dva. F je već rad na kinetičkoj energiji. Izvoz u [reference.json](reference.json) bilježi izvore, sve prijelaze i rubne ostatke. Za arhivske procjene koristimo zapisanu mrežu vremena i njezine stvarne krajeve.

### Rekonstrukcija

Na 64³ od prve brzine i prihvaćenih koraka ponovljen je SSPRK3 u FP64. Kasnije brzine nisu asimilirane. Svih osam provjerenih brzina na svakoj mreži ima relativnu pogrešku $L^2$ ispod $8,53\cdot10^{-7}$. Oba prelaska ponovno su dobivena na istim indeksima. Na 96³ ponovljen je isporučeni C++ MAC izvor s korakom 0,0125 do 5,2. Najveća apsolutna razlika cijelog CPU CSV-a iznosi $5,16\cdot10^{-14}$ ili manje. Za prvi doseg praga koristimo kubičnu Hermiteovu rekonstrukciju Z iz Z i Y. Za znakove koristimo linearni presjek između razlučenih suprotnih znakova. Brojevi u PRIJELAZI i ostalim izvještajima dobiveni linearnom interpolacijom Z zato se malo razlikuju. U blizini nule prag za prikaz predznaka je $10^{-9}$. To je numerička konvencija bez intervalskog certifikata.

| MAC zapis | 2Z₀ | 4Z₀ | F₁ ↓ 0 | Y₁ ↓ 0 | Y′ ↓ 0 | Y(4) | Z(4)/Z₀ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 64³ | 2,078056 | 3,765481 | 3,532617 | 3,740463 | 3,950674 | +0,690316 | 4,316946 |
| 64³, pola koraka | 2,078056 | 3,765479 | 3,532614 | 3,740454 | 3,950671 | +0,690316 | 4,316951 |
| 96³ | 2,074685 | 3,754146 | 3,529744 | 3,738322 | 3,926524 | +0,694087 | 4,334113 |

Indeks 1 je $2\le |k|<4$. Na 96³ predaja energije počinje 0,20858 prije pada enstrofije tog pojasa. Pojasna enstrofija počinje padati 0,01582 prije drugog udvostručenja. Do usporavanja ukupnog rasta nakon drugog udvostručenja prođe 0,17238. Na kraju su doprinosi Y redom +0,035687, −0,187692, +0,757008, +0,089083 za [0,2), [2,4), [4,8) i [8,∞). Usporavanje pri t = 4 odgovara $P'=0,229239 < D'=0,242300$. Trenutačni tlačni član je pozitivan +0,012831. Na priloženim CPU kontrolama pri 5,2 ukupni Y još je pozitivan, uključujući +0,512744 na 128³.

### Jedan potpisani saldo

Definicije su $H=Y/(2Z^2)$, $J=\int Y^2/Z^3$ i $H(T)+J=H(0)+\int_0^T Y'/(2Z^2)$. Isti potpisani $Y'=P'-D'$ koristimo u jednoj dekompoziciji. Na 96³ pri T = 4 bilanca iznosi

| Član | Vrijednost |
|---|---:|
| Početni H | −0,00783085 |
| Rastezanje | +0,77194039 |
| Izotropni tlak | −0,07138062 |
| Anizotropni tlak | +0,07123310 |
| Viskoznost vrtložnosti | −0,03765724 |
| Viskoznost deformacije | −0,00007151 |
| −D′ | −0,06402085 |
| Centriranje | −0,00311900 |
| MAC ostatak | +0,00197565 |
| Zbroj s početnim rubom | +0,66106908 |
| Završni H | +0,07085844 |
| Neovisna kvadratura J | +0,59021002 |
| Razlika zbroja i H(T)+J | +0,00000062 |

Ponderirani tlak daje −0,00014752, a neponderirani integral +0,00630198. Prvi je manji po modulu od prostornog ostatka. Iz toga se ne izvodi robustan kontinuirani znak. Vrijednosti $\Phi\le1$ nema ni u jednoj od tri serije. Na 64³ zastavice su prisutne u 71 od 190 i 141 od 378 uzoraka. Na 96³ svih 298 je bez oznake. To ne zatvara pogrešku repa.

Zasebna provjera akcije u maski $1<|k|\le8$ koristi stvarna vremena 0, 2,0794841031 i 3,7642863558. Iz izravnog toplinskog minimuma dobiveno je $A_R-C-J_M=0,91631233-0,35030219-0,36006191=0,20594823$. Udio ljuske $|k|=\sqrt2$ je 0,868585. Omjer $J_M/A_R$ pri podizanju donje granice s 1 na 2 pada s 0,39295 na 0,05063. Ovaj J s indeksom M ne pribraja se prethodnom J. Na završnom presjeku visoki primatelj $|k|\ge16$ dobiva iz LL oko 0,009751, mješovito 0,001115 i iz HH 0,00000166. Uz $D_H=0,005482$ sam bi se gasio, a ukupno raste.

## Usporedba klasa i tlak iz punog polja

[Protokol](protocol.json) je zaključan prije novih putanja. Uporabljen je postojeći [puni solver](../../jni/flow.hpp) s kubičnim rezom $K=\lfloor(N-1)/3\rfloor$, $3K<N$, FP64, SSPRK3. Uzorci mreža 32³, 32³ uz pola koraka i 48³ sadrže četrnaest početnih konfiguracija po mreži, uključujući dva naknadno najavljena testa. Sve scene imaju $\nu=0,004$ osim NEMESIS± i dvaju navedenih podešavanja. Podaci su zadani u [series.cpp](series.cpp). Strogo 2D početak je $(-\sin y,\sin 2x,0)$, ABC je $(\sin z+\cos y,\sin x+\cos z,\sin y+\cos x)$, a Taylor–Green $(\sin x\cos y\cos z,-\cos x\sin y\cos z,0)$. Ostale formule su u dokazima i glavnoj tablici. Klasifikaciju po početnim uvjetima držimo odvojeno od opaženog redoslijeda.

Na svakom integratorskom koraku [serije](data/) bilježe E, Z, Y, Y′, P, D, P′, D′, prostorne ostatke i sedam pojaseva. Zh i Zv u CSV-u označavaju doprinos prve dvije komponente brzine i treće komponente brzine u Z. Za 2D3C to su redom vertikalna i horizontalna vrtložnost. Fiksni rezovi 2 i 4 za LL, LH+HL i HH odnose se na dva ulaza nelinearnosti. Uparivanje je sa svim Lu. U zapisu high16 u reference.json dodatno je ograničen primatelj. Ovi iznosi se međusobno ne pribrajaju.

Na vremenima iz zadnjeg stupca runs u protokolu, [pressure.py](pressure.py) ponovno računa sve kontrakcije. Analitički je na Galerkinovu polju $g=-(I-P_K)N(u)$, gdje je $P_K$ spektralni rez. Za puni materijalni izvod koristimo

$$
P'=\|M\omega\|_2^2-\langle\omega,\nabla^2p\,\omega\rangle+DP(u)[-\nu Lu]+DP(u)[g].
$$

Tlak se rekonstruira iz svih modova kvadratnog izvora. Svih šest nezavisnih elemenata Hessiana ulazi u potpisani rad, odvojeno su spremljeni izotropni dio i ostatak. Mreža dijagnostike ima više od $4K$ točaka po osi radi točnih sredina kvartičnih produkata u egzaktnoj aritmetici. Dodatno zgusnuće u 0, T/2 i T provjerava prostornu kvadraturu. Rad odrezanog dijela ostaje u izrazu. Usporedba s derivacijom pune Galerkinove tangente daje najveću apsolutnu razliku $Y'$ ispod $6,2\cdot10^{-14}$. Norma samog odrezanog člana doseže 0,2231. Zato ta algebraička provjera ne potvrđuje prostornu konvergenciju prema PDE-u.

Za sve konfiguracije koristimo istu unaprijed odabranu glatku masku $\chi=|\omega|^2/(|\omega|^2+8Z(0))$. Za $e=|u|^2/2$ računamo

$$
[\langle\chi e\rangle]_0^T=\int_0^T\left\langle
\chi_t e+(e+p)u\cdot\nabla\chi-\nu\nabla e\cdot\nabla\chi
-\nu\chi|\nabla u|^2+\chi u\cdot g\right\rangle dt.
$$

Kretanje maske računa se iz stvarnog $\omega_t$ na istom polju. Transport, puni tlak, difuzijski rub, disipacija i rad reza su zasebni potpisani članovi. Prostorna kvadratura racionalne maske ima mjerljiv ostatak i pri zgusnuću. Najveća apsolutna razlika lokalne integralne bilance je $8,76\cdot10^{-5}$, dok je najveći ostatak guste bilance H oko $2,10\cdot10^{-5}$. Odvojeno je pohranjena vremenska pogreška rjeđe uzorkovanih kanala. Ova maska ne izračunava materijalni adjungirani tlak. Lokalna bilanca služi provjeri zajedničke fizike i ne dodaje se globalnoj.

Sva vremena znakova, krajevi intervala, nule na početku, povratci, rasponi preklapanja, upozorenja, završne vrijednosti i pogreške nalaze se u [panel.json](panel.json) i [matrix.csv](matrix.csv). Prvi uzorak nad starim maksimumom vodi se odvojeno od promjene znaka Y i novog udvostručenja. Pretpostavljena nužnost prethodnog donora odnosi se na prijelaz iz plusa u minus u opaženom intervalu. Na početku promatranja nema zaključka o ranijoj povijesti. Prag repa je 1 % enstrofije za $\max_i|k_i|\ge0,8K$. Omjer dt_fraction iznad jedan označava fiksni korak veći od uobičajene preporuke solvera. Pojavljuje se kod ABC i na 48³ kod s24. Za ABC postoji egzaktna toplinska kontrola, a za s24 i Taylor–Green dodane su zasebne kontrole 48³ i 64³ s korakom 0,01 u [refinement.json](refinement.json).

## Ponovljivost

U ovom direktoriju na Linuxu uz g++, FFTW3, curl, unzip, Python 3.11+, NumPy 2, SciPy, pandas, matplotlib i SymPy pokreni jednu od sljedećih naredbi. Prva obnavlja sve izračune iz izvornika. Druga provjerava već izračunane izlaze iz repozitorija bez preuzimanja velikih datoteka.

~~~bash
bash audit.sh /tmp/drnas-return-audit
python3 verify.py
~~~

Skripta audit.sh koristi nekoliko paralelnih procesa i preuzima javne ZIP-ove po poznatom SHA-256. Radni direktorij mora imati dovoljno prostora za međupolja. Dodatna zastavica --check koristi već izračunana polja iz istog radnog direktorija. U repozitoriju ostaju tablice, recepti za ponavljanje, puni potpisani ostaci i sažeci. Nove binarne putanje nastaju lokalno pri reprodukciji.

## Dodatna kontrola istodobnih MAC polja do 128³

[matched.cpp](matched.cpp) koristi izvorni poludiskretni operator iz paketa. Na 64³, 96³ i 128³ maksimalni korak je 0,0125. Kontrola 96³ koristi 0,00625. Korak je skraćen na unaprijed određena vremena iz audita aec943aa. Brzina se nastavlja iz stvarno dobivenog stanja. Pri svakom uzorku zasebno je provjeren dotok na $\lvert k\rvert\ge16$ preko LL, LH+HL i HH. Na svim četirima pozitivnim vremenima, u sve četiri serije, vrijedi $P_{HH\to H}-D_H<0<P_{\mathrm{svi}\to H}-D_H$. Na početku je visokofrekvencijski signal na razini numeričke nule.

| Vrijeme | Rel. H² 64/96 | Rel. H² 96/128 | Rel. H² 96 s pola koraka | Vlastiti neto 128 | Ukupni neto 128 |
|---|---:|---:|---:|---:|---:|
| 2,08 | 0,002848 | 0,001004 | 0,00000038 | −1,14 × 10⁻⁷ | +6,03 × 10⁻⁷ |
| 3,765 | 0,070430 | 0,023573 | 0,00000753 | −0,002854 | +0,002956 |
| 3,9265 | 0,089536 | 0,029561 | 0,00001017 | −0,004402 | +0,004286 |
| 4 | 0,099224 | 0,032576 | 0,00001153 | −0,005317 | +0,005046 |

Relativne razlike računaju se nakon korekcije pozitivnih MAC lica faktorom $\exp[-i\pi(\sum k+k_j)/N]$ po komponenti j i nadopune nulama na finiju mrežu. Težina za kvadrat norme H² je $(1+|k|^2)^2$. Dvosmislene Nyquistove ravnine izostavljene su i odvojeno izmjerene. Njihove završne H² norme su 0,15541, 0,01062 i 0,000447 redom na 64³, 96³ i 128³. Udio kvadrata razlike 96/128 na $|k|\ge8$ je 95,72 %. **FAIL** za strogu završnu prostornu usporedbu na razini 1 %. Nema ocjene pogreške prema kontinuumu. [Cijeli rezultat](matched.json) uključuje i preostale radove i reziduale.
