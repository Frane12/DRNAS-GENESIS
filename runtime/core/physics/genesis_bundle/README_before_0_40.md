# DRNAS GENESIS 0.39.0 — Mass Spectrum Discovery

Nadogradnja izvornog GENESIS 0.38.0. Novi `mass` ulaz: automatsko stvaranje Yukawinih matrica po sektoru boje i neprekinutog naboja; egzaktni najveći mogući rang i broj neizbježno bezmasenih Weylovih komponenti; egzaktni karakteristični polinom za zadane realne cjelobrojne sprege; NEMESIS prepreka punom rangu; NHC i Memory Firewall. 19/37 registriranih ulaza imaju NHC adaptere. Potpuna YM/CORE integracija nije dovršena.

## Pokretanje

U `DRNAS_GENESIS_0_13` (Python 3; samo standardna biblioteka za novi modul):

```
python run_all.py mass example_mass_sm.json --seconds 10
python run_all.py mass example_mass_alternative.json --seconds 10 --memory proof.sqlite
python run_all.py mass example_mass_alternative_sample.json --seconds 10
python run_all.py mass example_mass_rank_cancellation.json --seconds 10
python run_all.py mass example_mass_full_requirement.json --seconds 10
python benchmark_mass_039.py --part direct
python benchmark_mass_039.py --part integration
python benchmark_spectrum_038.py --part direct
```

Manju nadogradnju raspakirati preko čiste 0.38.0 kopije. NHC `PASS` znači da je potvrđena samo označena tvrdnja. `FULL_MASS_OBSTRUCTED` je potvrđeni protuargument, ne prihvaćena fizikalna teorija. Raw engine nije ovlašten objavljivati dokazane tvrdnje.

## Model i ulaz

Polja iz `spectrum` 0.38.0: lijevi Weylovi fermioni u singletnim/dubletnim SU(2) i singletnim/fundamentalnim/dualnim SU(3) reprezentacijama. `spectrum_task` mora biti valjan `check` zadatak, `chiral=true` (bez golih masenih članova), zadovoljavati sve ispitane anomalijske uvjete i imati nenulti Higgsov naboj h. `m2` je negativan cijeli broj [-10000,-1], `lambda` pozitivan cijeli broj [1,10000]. Pretpostavljamo jednu bojno neutralnu Higgsovu dvojku, kanonske kinetičke članove i potencijal V=m2 H†H+lambda(H†H)^2. Ovo su zadane pretpostavke, ne predviđanje stvarnih koeficijenata. Minimum H†H=w=-m2/(2lambda)=v²/2. Uz H=(0,v/sqrt(2)) radialna masa skalara na stablu m_H²=-2m2; tri smjera Goldstoneova potencijala, rezidualna elektroslaba algebra dimenzije 1. Izostavljena masa baždarnih bozona i dinamika faznog prijelaza. Mase fermiona računaju se samo iz renormalizabilnih Yukawinih sprega u tom minimumu, bez radiativnih ili višedimenzionalnih operatora.

`mode=generic` vraća maksimalni mogući rang, ne tvrdi da se ostvaruje za sve koeficijente. `require_full_mass=true` traži je li puni rang uopće moguć. `mode=sample` zahtijeva `require_full_mass=false` i `couplings`: po jedan [i,j,sign,y] za svaki dopušteni kubni rub iz 0.38, bez izostavljanja, ponavljanja ili dodatnih rubova. y je cijeli broj od -9 do 9, uključujući nulu; interpretiran kao realni koeficijent nakon apsorpcije konvencionalnog predznaka Clebschova koeficijenta. Sve mase su u jedinicama zadanog potencijala, ne u GeV osim uz dodatnu specifikaciju jedinica. Brojevi su ilustrativni, ne fit mjerenja.

## Matematička konstrukcija

Za fermionski dublet s cjelobrojnim nabojem z, dvije komponente imaju rezidualni naboj Q=z±h u istoj normalizaciji. Za singlet Q=z. Oznaka c=+1 za 3, -1 za anti-3 i 0 za singlet. Nakon izbora neutralne donje komponente Higgsova dubleta, H spaja gornju komponentu fermionskog dubleta sa singletom, a H† donju. Sektori masene matrice indeksiraju se [c,Q] dubleta; odgovarajući singleti imaju [-c,-Q]. Za h != 0 svaki Yukawin rub daje jedan neovisan element matrice, zajednički svim bojama. Za zadanu sadržajnu domenu svi parovi unutar sektora su dopušteni. U kodu `rows` su [indeks multipleta, ±1], `columns` indeksi singleta; indeksi počinju nulom. Ne navodimo da su sve mase nenulte samo zato što je svaki multiplet uključen u neki rub.

Za sektor s a redaka i b stupaca, generički rang je min(a,b). Auditor ga neovisno provjerava egzaktnim bipartitnim uparivanjem. Ovaj rang je ostvariv odabirom jedinica na uparivanju i nula na ostalim rubovima, pa je generički (izvan nul-skupa polinomskih minora) i za nezavisne kompleksne koeficijente. Implementirani konkretni uzorci su realni cjelobrojni. Sektor s bojom ima faktor degeneracije 3, inače 1. Weylovih komponenti bez mase ima N-2*sum(d3*rank). Ovo broji pojedinačne lijeve Weylove komponente, uključujući boju, a ne broj različitih vrsta čestica. Ako je jedna strana veća, NEMESIS navodi [c,Q,side,count,neighbors] s count>neighbors: dokaz nemogućnosti punog ranga u tom sektoru za ovaj model. `side=1` su redci, -1 stupci. Sve druge mogućnosti izvan domene ostaju otvorene.

Za konkretni realni Y, M=sqrt(w) Y. Pozitivni korijeni det(xI-Y^T Y)=0 pomnoženi s w jesu kvadrati nenultih Diracovih masa; svaki ima kolor multiplicititet d3. Polinom je naveden od najvišeg do najnižeg stupnja; nulti korijeni Gramove matrice ne broje sami sve bezmasene Weylove komponente, jer redaka i stupaca može biti različit broj. Posebno izračunavamo `sample_massless`. `sample_massless=-1` kod generic znači nije računat uzorak. Generator koristi Faddeev-LeVerrier, auditor potpisane sume glavnih minora s Leibnizovom determinantom. Oba postupka egzaktna; auditor ne uvozi mass_engine. Dijele domenski parser, NHC infrastrukturu i matematičke pretpostavke. Treća kontrola gradi cijelu simetričnu Weylovu matricu s bojama i računa rang racionalnom eliminacijom. NHC strogo provjerava shemu i ponavlja račun pri ponovnom čitanju memorije.

## Nalazi

Ponovno su enumerirane i verificirane tri ranije domene. Za 4/5/6 multipleta (iste mreže kao 0.38) analizirana su 54/4/196 rješenja. Puni generički rang je moguć u 0/0/4 rješenja. Svaka od četiri SM slike ima 15 Weylovih komponenti, 14 dobiva masu i jedna neutralna ostaje bez mase (minimalna verzija bez desnog neutrina). Sve četiri punorangirane šesterostruke dodjele su dvije strukture i njihove konjugacije boje: (q,-1),(q,1),(cb,-4),(cb,-2),(cb,2),(cb,4) te (q,0),(q,0),(cb,-3),(cb,-3),(cb,3),(cb,3). Od 14 šestomultipletnih spektara s pokrivenošću svih multipleta Higgsovim rubovima, 10 ipak ima bezmasene komponente. Ukupno 192 od 196 šesterostrukih kandidata nužno imaju najmanje jednu komponentu s nenultim rezidualnim nabojem koja je bez mase na stablu u tom ograničenom modelu. Ne izvodimo iz toga empirijsko isključenje. Broj spektara ne označava broj fizikalno neekvivalentnih teorija.

U prvom punorangiranom primjeru 24 Weylove komponente, četiri različite 1x1 matrice s koeficijentima 1,2,3,4 uz w=1 daju mase 1,2,3,4, svaka u tri boje. U drugom primjeru dvije 2x2 matrice mogu imati sve elemente jednake 1, rang po sektoru 1 i 12 bezmasenih Weylovih komponenti, iako je najveći mogući rang 2 po sektoru. Polinom x²-4x u oba sektora. Uz drugi ilustrativni skup koeficijenata matrice [[3,5],[4,7]] i [[1,2],[2,3]] daju polinome x²-99x+1 i x²-18x+1, oba punog ranga. To nije predviđanje stvarnih masa novih čestica.

## Testovi

- 2567/2567 izravnih kontrola: 3 ponovno enumerirane domene; 254 generičke analize; 254 eksplicitna svjedoka maksimalnog ranga; 254 dodatna uzorka s trećim egzaktim postupkom; 254 provjere NEMESIS-a (250 potvrđenih prepreka, 4 bez prepreke); 1529 mutacija; 7 analitičkih kontrola; 10 nevaljanih ulaza; 2 budžetske kontrole.
- 12/12 integracijskih kontrola: dispatcher, generiranje, replay, promijenjeni zadatak, krivotvorenje memorije, popravak, odbijanje izmijenjene matrice i mali budžet.
- 1392/1392 ponovljenih izravnih provjera 0.38.0. Ukupno 3971/3971 dovršenih razvojnih provjera. Prvo spojeno pokretanje je prekoračilo izvršni limit nakon dovršene integracije; 0.38 regresija uspješno ponovljena zasebno. Nisu ponovljeni svi stariji testovi. Ovo nisu neovisni znanstveni eksperimenti. Nije dodana adaptivna politika. Ograničeni prostor reprezentacija, H i polinomskih sprežnih struktura, nema potpune kvantne konzistentnosti, viših redova, fenomenološke održivosti ili literature o novosti spektara. Sve odluke o fizikalnim ograničenjima su uvjetne.

`mass_039_results.json` sadrži detaljan ledger i primjere. Očuvani raniji arhivi.
