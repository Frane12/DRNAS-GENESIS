# Paket za programera: razgovor s DRNAS-om

Cilj: korisnik piše običnim hrvatskim jezikom, jezični model sastavi strukturirani zadatak,
postojeći automat ga obradi, a aplikacija prikaže provjerene tvrdnje i razumljiv odgovor.

Ovdje je izvršiv lokalni adapter, shema, primjeri i dva prompta. Nisu uključeni jezični model,
chat frontend, HTTP server, korisnički računi ni produkcijska izolacija izvršavanja.
Adapter nije parser prirodnog jezika; primjer user_message nije automatski protumačen.
Za cjelovit plan razvoja pročitaj SPECIFIKACIJA.md ili priloženi PDF.

## Pokreni iz korijena instaliranog sustava 0.41.0

```sh
python3 developer_kit/bridge.py --capabilities
python3 developer_kit/bridge.py --request developer_kit/examples/negative_matrix.json --out chat_runs --memory proof.sqlite --seconds 30
python3 developer_kit/bridge.py --request developer_kit/examples/genesis_rg2.json --out chat_runs --memory proof.sqlite --seconds 30
python3 developer_kit/test_bridge.py
```

Kao bazu koristi DRNAS_INTEGRATED_0.32.0_DIO_1.zip i DIO_2.zip raspakirane u istu mapu,
pa kumulativni update 0.41.0. Update prihvaća čistu bazu 0.32.0 ili točnu raniju 0.35.0.
Ne raspakiravati upstream GENESIS zakrpe izravno preko ove integracije: time bi se izgubile
CORE proširene grane u NHC-u. Sve takve grane već su spojene u ovom izdanju.

## Granice adaptera

Ulaz je JSON prema proposal.schema.json. Runtime dodatno provjerava aktualnu listu enginea,
YM identifikatore, tipove, konačne brojeve i dubinu. Unutarnji task prolazi stvarni parser
odabrane domene. Shema nije potpuna formalna specifikacija svih 40 enginea.
--out, --memory i --seconds su konfiguracija aplikacije, nisu polja koja bira LLM.
Bridge je lokalni Python proces. Na internetu ga izložiti tek iza poslužitelja s autorizacijom,
redom poslova, kvotama, izolacijom procesa i kontroliranim pristupom artefaktima.
Nemoj pokretati neprovjeren kod niti sve postojeće simboličke parsere smatrati sandboxom.

Job state i verdict su odvojeni. COMPLETED ne znači dokazano. Exit code 0 ne znači PASS.
Nemoj JSON receipt iz klijenta proslijediti funkciji present(); ona služi samo svježem
lokalnom izlazu Controller.run(). Klijent i LLM nikad ne dostavljaju dokazni status.

Dokazna memorija nije razgovorna povijest. Spremaju se certifikati vezani uz hash zadatka,
a čitanje ih ponovno provjerava. Sažetak razgovora, user_message i assumptions ne daju dokaz.
