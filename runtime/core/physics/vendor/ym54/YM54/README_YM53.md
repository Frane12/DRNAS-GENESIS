# DRNAS YM53 / DISCOVERY

## Pokretanje
Python 3, numpy i sympy. `python maxwell53.py` ponavlja rekonstrukciju i kontrole Maxwellovih jednadžbi.
`python memory53.py --stats` prikazuje trajnu memoriju nakon ponovnog pokretanja.
`python memory53.py --experiment YM52-Schrodinger` i `python memory53.py --experiment YM53-Maxwell` dohvaćaju prethodno znanje.
`python memory53.py --find permittivity` traži dimenzijske kandidate (najviše 20 rezultata).
`python memory53.py --import-dir /put/do/arhiva` ponovno uvozi povijesne arhive YM50–52 i pripadajuću dokumentaciju bez dupliciranja zapisa. Ostale dostupne arhive do YM52 se indeksiraju. Izvorne arhive nisu potrebne za pretraživanje postojeće baze.

## Značenje memorije
Relacije imaju kanonske cjelobrojne eksponente, smjer je normaliziran, izvori YM50/51/52 su označeni bitovima 1/2/4. Status 'dimensionally_admissible' nije potvrđeni zakon. Tablica documents čuva izvorne zapise rezultata i odluka, bez odbacivanja negativnih rezultata. Archives ima SHA256 i naziv izvornog paketa. References_ čuva poveznice na ranije GitHub faze. Experiments sadrži dvije rekonstrukcije i pripadne granice.

Potpuna povijesna zbirka zasebno sadrži 15 dostupnih ZIP arhiva s izvornim podacima i kodom. Raniji udaljeni izvori koji nisu dostupni lokalno nisu arhivirani; njihove veze su navedene. SQLite memorija je prenosiva datoteka, ne trajna memorija ChatGPT računa niti automatski sinkronizirana baza na GitHubu. Ova inačica ne povezuje memoriju automatski s ATLAS/CORE ili ranijim numeričkim jezgrama; ne izvršava ih. U kasnijim fazama treba nastaviti koristiti istu bazu i ugraditi sučelje za upis novih dokaza i odluka.

Maxwell: fizičke pretpostavke, simetrije, statičke normalizacije, kontinuitet naboja i brzina vala zadani su; dimenzijska analiza sama ne određuje jednadžbe. Numerički test je superpozicija analitičkih valova s neovisnom FFT prostornom diferencijacijom, ne opća simulacija proizvoljnih izvora. Stari Schrödingerov izvor i katalog uključeni su radi nastavka.
