# Povratak je završio; ostaje procjena rasta na novim rekordima

Druga epizoda pozitivnog viška završila je oko t=0,5394 na mrežama 48³ i 72³ u pomoćnoj kutiji. Sljedeći promatrani interval trajao je sve do t=17,02. Na sačuvanim uzorcima nakon te epizode obje mjerne varijante daju R=0. Kasni matematički prag opravdava zašto praćenje ima kraj. Vremena dobivena interpolacijom koriste isti predznak s obje varijante odabira skale na drugoj epizodi.

| Pomoćna mreža | Povratak iznad praga, interpolacija | Vrh enstrofije oko kraja druge epizode / dotadašnji rekord | Prvi uzorak Z<Z* | Udio Q u repu, maksimum |
|---|---|---:|---:|---:|
| 32³ | 0,44944–0,53919 | 75,29 % | 16,62 | 44,41 % |
| 48³ | 0,44862–0,53939 | 75,18 % | 16,82 | 16,25 % |
| 72³ | 0,44863–0,53941 | 75,22 % | 16,82 | 2,44 % |

Fizička podrešetka ima osnovni valni broj 3. Pomoćne mreže odgovaraju efektivnoj fizičkoj razlučivosti 96³, 144³ i 216³ samo za ovu simetriju. U t=17,02 na najfinijoj mreži Z=0,20523, prema pragu Z*=0,23638. Na 72³ u 51 zajedničkom trenutku do t=0,50 najveća relativna razlika prema prethodnoj neovisnoj RK4 provjeri na pomoćnoj 96³ iznosila je približno 0,000007 za Z, 0,000027 za Q i 0,000062 za W. Relativno odstupanje integrirane energetske bilance na cijelom horizontu je 4,2·10⁻⁶, a enstrofijske 8,6·10⁻⁴ na 72³. Izvorna mreža od 96³ nije dio novog testa nakon t=0,50.

Na 72³ postupno uključivanje daje ukupni uzorkovani J≈101638,23. Druga epizoda daje približno 35,22, oko 0,0347 % ukupnog J. U vremenskim uzorcima te epizode nema rasta novog rekorda. Podaci potvrđuju da se punjenje može obnoviti dok enstrofija ostaje osjetno ispod prethodnog vrha.

**Matematički rezultat.** Za ovu periodičnu simetriju viskoznost trajno nadmašuje rastezanje nakon ulaza u Z<Z*. Bez korištenja numeričkih vrijednosti stanja može se pokazati da svaki od tih Galerkinovih sustava ulazi u taj režim najkasnije do t=35,188. Za opću putanju na ℝ³ dovoljno je kontrolirati geometrijski višak samo dok enstrofija prelazi dotadašnji maksimum. Konačnost tog ograničenog integrala još je otvorena za proizvoljan početni podatak. Glatki skalarni primjer zadržava konačnu energiju i beskonačno mnogo odvojenih novih pobuda te pokazuje gdje prestaju sadašnje skalarne procjene.

[Graf povratka i trajnog praga](Povratak_i_prag.svg) · [Izvod za rast rekorda](README.md) · [Periodični prag i skalarni primjer](../core_return_end01/README.md) · [Pokretanje periodične provjere](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48583033181)
