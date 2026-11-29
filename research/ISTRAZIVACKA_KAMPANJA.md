# Istraživačka kampanja DRNAS CORE 0.41.3

`research_campaign` je izvršni ulaz za potragu za provjerljivim tvrdnjama. Definiraj formalni cilj putem `target_claim`, početne zadatke ili racionalni raspon te kontrolne zadatke s očekivanim certifikatima.

1. CORE izvodi početne zadatke i generira egzaktne racionalne uzorke. Uzorke bira prema razmacima i promjeni ishoda provjere. Svaki uzorak veže uz svoj formalni ulaz.
2. Autonomni odabir traži ciljanu tvrdnju kroz primjenjive rute. Za stabilnost EDO-a dostupni su MATH 0.5, AR06, promjene koordinata MATH 0.6 i racionalne sume kvadrata MATH 0.7.
3. CORE svježe ponavlja najzanimljiviji pogođeni slučaj, uz isključenu dokaznu memoriju, i izvršava unaprijed zadane kontrole. `campaign.json` povezuje rezultate, opsege, SHA-256 i idući izvršni pokus. Cijeli rad dijeli vremenski budžet.

Svaka tvrdnja iz kampanje vrijedi za provjereni ulaz i opseg. Prijedlog idućeg uzorka daje novi formalni pokus. Novost ostaje otvorena pod `literature_review: PENDING` do usporedbe s literaturom. `CONTROLLED_REPRODUCTION` znači svježe izvršenje istog ulaza u istom sustavu uz uspjele zadane kontrole. Neovisna znanstvena replikacija ima vlastiti protokol.

```sh
python3 drnas.py --file runtime/developer_kit/examples/research_campaign.json --seconds 45
```

U demonstraciji za `x'=a*x, y'=-y` cilj je stroga globalna asimptotska stabilnost ishodišta. Biraju se točni racionalni uzorci od −1 do 1. U pet uzoraka kandidat je −1/4, a idući prijedlog −1/8. Kontrola s pozitivnim koeficijentom daje verificiranu nestabilnost.

## Sučelje za lokalnog asistenta

```sh
python3 runtime/developer_kit/assistant.py --program moj_asistent.py --brief "Istraži zadanu EDO" --rounds 2 --seconds 90
```

Operator zadaje lokalni Python program. Svaki krug šalje mu jedan JSON na standardni ulaz s `brief`, `capabilities`, brojem kruga i `previous_campaign`. Program na standardni izlaz vraća jedan JSON prijedlog tipa `execute` s `task.kind=research_campaign`. Korisnički program povezuje odabrani jezični model. Zajednički ulaz zatim provjerava strukturu prijedloga i izvodi registrirane metode. U radnoj mapi ostaju prijedlozi, izlazi i dosjei svih krugova.

## Opseg novih modula

MATH 0.6 u dvije varijable provjerava oba inverzna sastava polinomskih preslikavanja i lančano pravilo. MATH 0.7 provjerava točne identitete ponderiranih kvadrata i margine kojim se dobiva stabilnost ili omeđenost. Ulazi su racionalna polinomska polja i ravnoteža u ishodištu. Podrijetlo datoteka i arhiva je u [popisu izvora](autonomous_sources.json).

NS65 i NS66 imaju zasebne egzaktne auditore u istraživačkim paketima. Njihovi primjeri pokrivaju određene početne podatke. Za uključivanje tih metoda kao dokaznih ulaza ostaje povezivanje punog reziduala i vremenskog rasporeda s registriranim NHC auditorom.
