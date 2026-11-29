# DRNAS CORE — 0.3.0-physics.1

Otvori `IZVJESTAJ_KOMPONENTE.html` za pregled ažuriranja. Za pokretanje pročitaj `core/physics/README_HR.md`.

Devet izvršnih komponenti povezano je u postojeći CORE upravljač. Katalog sadrži 23 pronađene arhive; ostalih 14 je referentno. Izvorni C++ CORE ostaje temelj. Nema novog CDCL fallbacka.

Završno pokretanje ima 33 prihvaćene provjere zadataka. Prihvaćanje ne znači da su svi unutarnji problemi riješeni: sačuvani su UNKNOWN i granice numeričke točnosti.

Dokazi i svježi rezultati: `core/physics/update_release/`. Izvorne arhive: `core/physics/components/archives/`. Za ponovno izvođenje izvorni kod raspakirava se iz tih neizmijenjenih arhiva u novu radnu kopiju. Radi manjeg paketa radne kopije izvora nisu udvostručene; svaka deklarirana dokazna datoteka je uključena.

Naredbe se pokreću iz ove mape:

```bash
python3 -m pip install -r core/physics/requirements.txt
bash core/build.sh
python3 core/physics/lab.py --list-components
python3 core/physics/lab.py --suite full --seconds 1200 --per-task 240
```

Potrebni su g++ i Boost zaglavlja. Uključen binarni program je za Linux; ovo nije APK. Apsolutne putanje u povijesnim task.json zapisima identificiraju izvornu izvedbu; novu izvedbu pokreće se navedenim upravljačem, koji stvara nove lokalne putanje.

Izvještaji prethodne fuzije, energije i uzročnosti ostaju kao povijesni zapisi. Mjerodavan pregled ove nadogradnje je IZVJESTAJ_KOMPONENTE.html.
