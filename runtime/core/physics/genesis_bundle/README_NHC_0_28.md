# DRNAS GENESIS 0.28.0 — Non-Hallucination Core 0.1.0 (pilot)

Stvarno proširenje korisnikova arhiva GENESIS 0.27.0. Stari moduli i povijesni rezultati su sačuvani. Novi glavni ulaz `DRNAS_GENESIS_0_13/run_all.py` ne vjeruje statusu generatora. Generiranje i odobrenje izvode se u odvojenim procesima. NHC dodjeljuje PASS isključivo precizno ograničenim tvrdnjama s provjerenim certifikatom. UNKNOWN znači da odobrenje nije dobiveno; ne znači da je teza netočna. Odbijen certifikat nije dokaz negacije tvrdnje.

## Pokretanje

```
cd DRNAS_GENESIS_0_13
pip install -r requirements.txt
python run_all.py transform example_transform.json --seconds 15
python run_all.py observer example_observer.json --seconds 15
python run_all.py transform example_transform.json --audit certificate_transform.json --seconds 15
python benchmark_nhc.py
```

`nhc.py`: strogo parsiranje JSON-a, obvezno vezivanje certifikata uz kanonski SHA-256 zadatka, vremenski limit, dopušteni tipovi certifikata, odvajanje provjerenih tvrdnji od proizvoljnog teksta.
`nhc_verify.py`: adapteri provjere, kontrolirani nazivi i dosezi tvrdnji, projekcija polja certifikata. Certifikat je dokazni podatak, ne slobodan tekst niti potvrda svih mogućih interpretacija. `candidate_sha256` identificira ulazni certifikat, `certificate_sha256` identificira objavljeni dokazni sadržaj. Hash nije digitalni potpis i ne dokazuje autentičnost programa.

Podržano: transform, transform_portfolio, discovery, reasoning, universal, observer. Prvih pet koristi postojeće egzaktne racionalne provjeravatelje; observer koristi dvije matematičke rute koje dijele SymPy. Ne tvrdi se potpuna neovisnost biblioteka ili neovisna recenzija.
Ostalih 18 ulaza prepoznaje dispatcher, ali vraća UNKNOWN/NO_REGISTERED_VERIFIER bez pokretanja generatora. Stari `run_all_research_raw.py` i izravni moduli ostaju za istraživanje: njihovi izlazi nisu NHC-odobreni. Time se namjerno ograničava funkcionalnost certificiranog sučelja dok se ne izrade adapteri. Pristup izvornim modulima nije sigurnosno izoliran; ovo nije zaštita od napadača koji mijenja kod/OS. Nema još integrirane trajne memorije, osiguranog lanca povjerenja, ni obveznog gatea u svakom internom modulu. Ne postoji tvrdnja o imunosti na sve halucinacije.

## Testovi
`nhc_test_results.json` i `nhc_test.log`: 158/158 kontrola, 0 neuspjeha. Šest stvarnih pokretanja glavnog CLI-ja; šest ponovnih provjera certifikata u adapteru; 36 izmjena certifikata/ulaza; šest pokušaja dodavanja proizvoljne tvrdnje; 40 sintetičkih egzaktnih pozitivnih i 40 lažnih certifikata za nestabilne sustave; 18 nepodržanih ruta; šest dodatnih provjera (CLI blokada, lažni status, iscrpljen rok, tri nevaljana JSON-a). Većina mutacija izvedena u procesu adaptera radi brzine, ne svih 158 kao odvojena CLI pokretanja. Seed 2801. Prvi sporiji pokušaj cijelog testa u podprocesima prekoračio je izvršni limit; taj pokušaj nije uračunat. Dodatni CLI audit spremljen u `nhc_cli_audit.json`.

Ovo je razvojni test, ne neovisni blind holdout. Nisu ponovljeni svi povijesni benchmarkovi i nisu verificirani fizikalni zaključci u PDF-ovima. Sljedeći koraci: adapteri za kauzalnost, perturbacije, numeričke certifikate s tolerancijom i kontrolama, SAT certifikate; potom memorija s ponovnom provjerom i NEMESIS kao zasebni adversarijalni portfelj. NHC sada daje PASS u značenju provjerenog certifikata, a ne eksperimentalno potvrđene teorije prirode.
