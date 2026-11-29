# DRNAS GENESIS 0.17.0 — Relational Engine

Kumulativna nadogradnja lokalnog 0.16.1; nova ruta `relational` u run_all.py. Python 3, NumPy, SciPy, SymPy, mpmath. Ne mijenja native CORE ni GitHub.

```
cd DRNAS_GENESIS_0_13
python benchmark_relational.py
python benchmark_gravity_transport.py
python run_all.py relational example_relational.json --seconds 20
python run_all.py relational example_relational.json --audit certificate_relational.json --seconds 20
```

Transport: generira ravni koordinatni segment i permutacije osi između A i B (do 25 putova, opcionalno dodatni zadani put). Iz metrike sam računa Christoffelove simbole, integrira paralelni transport vektora i kontravarijantnih tenzora drugog reda. DOP853, provjera ponavljanjem u dualnom kovektorskom prikazu s RK45, zajednički izračun veze i biblioteke. Provjerava očuvanje metričkog produkta; uspoređuje matrice transporta. Komponentna veličina razlike nije koordinatno invarijantna, a binarna detekcija blizu praga nije robusna pri proizvoljnoj promjeni baze. Putovi su matematičke krivulje, ne nužno fizičke kauzalne putanje ili fotonske geodezije. Regularnost metrike se provjerava u uzorkovanim točkama, ne dokazuje na cijelom putu. Dispatcher nameće vanjski vremenski limit, `--budget` nije fino implementiran u novom modulu.

18 razvojnih testova transporta: 6 polarna ravnina, 6 Rindler, 6 sfera. 6/6 slučajeva ovisnosti o putu na sferi i 12/12 nul-kontrola; najveća pogreška prema analitičkom kutu 7.49e-16 rad, metrički ostatak 1.56e-15; kontrola reskaliranja koordinate 4.45e-16. Dodatnih šest Schwarzschildovih testova radijalnog t-r presjeka izvan horizonta, s analitičkom relativnom rapidnošću. Ukupno 24 numeričke transportne provjere, ne formalni certifikati.

Korelacija: samo slobodno bezmaseno skalarno polje u 3+1 dimenzija, jednako vrijeme, razmak d okomit na periodičnu prostornu dimenziju duljine L. Omjer prema nekompaktificiranom vakuumu = 1+2 sum_{n>=1} (d/L)^2/((d/L)^2+n^2). Egzaktni racionalni donji i gornji bound s repom <= 2(d/L)^2/N iz integralnog testa; usporedba s pi*d/L*coth(pi*d/L). Sedam provjera, sve prošle. To nije račun kvantnog vakuuma u Schwarzschildu. Audit racionalne granice ponavlja isti algoritam; zatvorena analitička formula je dodatna numerička kontrola.

Ukupno 31/31 razvojnih testova, 31/31 odbačenih namjerno izmijenjenih rezultata, kontrola degenerirane metrike odbijena. Nema slijepog benchmarka, dokaza nove fizike ni potpuno autonomnog generiranja teorija. Pravila, obitelji i referentne rezultate odredio je autor prototipa; automat generira putove, računa vezu i rezultate. Katalog nepoznatoga proširen jednom ručno definiranom stavkom.
