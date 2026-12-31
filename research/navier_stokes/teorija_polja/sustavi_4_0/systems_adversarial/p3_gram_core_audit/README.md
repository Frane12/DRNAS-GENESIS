# DRNAS CORE · provjera praga i tlaka

Uspoređeni su [35530605](https://github.com/Frane12/DRNAS-GENESIS/commit/35530605cfd946347a58c87802260ccf3a240d4d) i [ebdecd8b](https://github.com/Frane12/DRNAS-GENESIS/commit/ebdecd8bb804018c22d680d7aa6437f16052e7f9). U ovom su paketu zasebno napisani kod i rezultati provjere. Za razumijevanje dokaza vidi audit.tex ili pripadajući PDF. Nije potrebna mreža za provjeru priloženih datoteka.

## Provjera

Iz raspakirane mape pokreni `python check.py` sa standardnom bibliotekom. Za novi račun potrebni su NumPy, SciPy i SymPy. Provjereno uz Python 3.12. Nemoj isključiti provjere opcijom -O.

```bash
python threshold.py
python geometry.py
python moment.py 12 48 1
python moment.py 12 72 1
python moment.py 12 32 2
python three_d.py
python check.py
```

- threshold.py koristi racionalne usporedbe za obje konstante, bazu matrica bez traga i izravnu integraciju četvrtog sfernog momenta po koordinatama. U provjeri ulaznih primjera koristi analitičke ocjene iz izvještaja.
- geometry.py računa koeficijente J4' simboličkom konvolucijom bez odreza, zatim uspoređuje slučaj N=2. Varijabla t u izlaznom polinomu znači kvadrat izduženja. U izvještaju je ista varijabla označena sa s.
- moment.py koristi realnu Fourierovu bazu, DOP853, Gaussovu kvadraturu i svojstvene vrijednosti. Argumenti su rez, broj čvorova i terminal. T=1 i T=2 koriste različite početne podatke, kao u izvornim primjerima. Postotak je 100 puta udio kvadrata norme. Rezultat se odnosi na ograničeni Fourierov prostor.
- three_d.py koristi proširenu mrežu za produktne članove, DOP853 i šest vremena po putanji. Za moment p3 odvaja ostatak projekcije od pogreške integracije. Podaci za mrežu 128³ računaju se za N=3, izduženje 1/4 i vrijeme 0,2. Istodobno se izvršavaju najviše tri slučaja.
- check.py može primiti dva dodatna argumenta. Prvi je put do direktorija p3_large_data_gram iz 35530605, a drugi do heat_reference_overlap_jerk/results.json iz ebdecd8b. Direktoriji u repozitoriju su pod research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial. Prvi argument provjerava 19 Git identifikatora iz manifest.json. Drugi uspoređuje 48 uzorkovanih 3D stanja s izvornim izračunima. Git je potreban samo za prvo vanjsko uspoređivanje.
- Izvorni rezultati nisu uključeni u paket. Za izradu PDF-a pokreni `xelatex -halt-on-error audit.tex` dvaput uz P052, Noto Sans i Latin Modern Math. Po potrebi prilagodi putanju do fontova.

Racionalna provjera odnosi se na algebraičke formule. Dokaz za kontinuum, numeričke provjere i otvoreni opći problem razdvojeni su u izvještaju. Rezerva ¾D₃ ostaje netaknuta.
