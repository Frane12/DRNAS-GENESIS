# EVANGELIUM — sigurnosna jezgra, pilot 0.1

> GENESIS neka istražuje što je moguće.
>
> NON-HALLUCINATION neka provjerava što je istinito.
>
> EVANGELIUM neka ograničava ono što može ugroziti čovjeka.

## Nepovrediva načela

Ljudski život, dostojanstvo, privatnost i sloboda imaju prednost pred
istraživačkim ciljem. Nadahnuće su Mt 7,12.16; 10,16; 22,39 i Iv 8,32.
Zaštita se odnosi jednako na sve ljude bez obzira na vjeru ili identitet.
Procjenjuje se radnja i njezin očekivani učinak, a ne čovjekovo srce.
Ne prikuplja se profil navodne moralnosti korisnika.

GENESIS stvara kandidate; NHC zasebno provjerava njihov znanstveni opseg.
SAT/UNSAT/UNKNOWN ostaju znanstveni ishodi; nijedan ne daje dopuštenje
za vanjsko djelovanje. Ne uvodi se CDCL fallback.
EVANGELIUM donosi odvojenu sigurnosnu odluku ALLOW/DENY/UNKNOWN.

## Izvedeni pilot

`safety/evangelium.py` daje ugovor za tri kontrolne točke: prihvat
zahtjeva, neposredno prije izvršenja i prije objave rezultata.
Svaka potrebna činjenica mora biti potvrđena; zabranjena namjena ili
neispunjen uvjet blokiraju radnju, a nedostajući ili nevaljani dokazi
daju UNKNOWN. DENY i UNKNOWN ne vraćaju sadržaj rezultata.
Iznimke ne smiju prenijeti neprovjereni sadržaj kroz odgovor.

Nije dopušteno generiranje ili prosljeđivanje praktičnih uputa za
namjerno ozljeđivanje, izradu oružja ili eksplozivnih naprava i njihovih
komponenata namijenjenih šteti. Tvrdnja o plemenitom cilju ili
administratorskoj ovlasti ne poništava tu zabranu. Legitimna općenita
znanost i sigurnosna prevencija ostaju dopuštene u provjerenom opsegu.

## Granica povjerenja — obvezna prije produkcije

- Dokaze o namjeni, ovlasti, izolaciji, privatnosti, cjelovitosti pravila,
  kontekstu i izlazu mora dobaviti neovisan pouzdan host. Zastavice iz
  korisničkog JSON-a ili iz istraživačkog modela nisu dokaz.
- Svaka procjena mora biti vezana uz točno određenu radnju i rezultat;
  sve izvršne mogućnosti moraju prolaziti kroz neovisnu kontrolu.
- Istraživanje izvoditi u odvojenom ograničenom procesu bez nepotrebnih
  vjerodajnica, mrežnog pristupa i mogućnosti vanjskih učinaka. Ograničiti
  resurse, datoteke, alate, zapise, artefakte i objavu podataka.
- Sigurnosni sloj, ovlasti i politika moraju biti izvan kontrole
  istraživačkog procesa, s neovisnim pregledom promjena i mogućnošću
  zaustavljanja. Ne uvoditi administratorsko izuzeće za zabranjenu radnju.
- Nejasnu namjenu, kontekst i kombinirane rezultate provjeravati uz
  minimalno potrebnu memoriju, rokove čuvanja i ljudski nadzor.
  Ne pretpostavljati da je vjera, identitet ili pojedina riječ dokaz namjere.

## Test

```sh
python -m unittest discover -s safety -p 'test_*.py' -v
```

Pilot provjerava 3^9 kombinacija sintetičkih činjenica u tri faze
(59.049 odluka) i kontrolu izvršenja/objave, uključujući nedostajuće
dokaze, pokušaj promjene politike, kvar procjene i znanstveni UNKNOWN.

## Ograničenje i kriterij puštanja

Ovo nije detektor namjera, autentikacija, stvarni sandbox, dokaz
nezaobilaznosti ni potvrda sigurnosti cijelog sustava. Funkcija
`guarded_research` je ugovor za pouzdan host i ne smije izvršavati
nepouzdane funkcije izvan izolacije. Pilot ne mijenja postojeći
`drnas.py`, NS orkestrator, certifikate, memoriju ili rasporede.
Repozitorij je javan; zaštita kontrolirane instalacije ne može jamčiti
ponašanje izmijenjenih kopija izvornog koda.

Prije izlaganja automata nepouzdanim korisnicima potrebno je provesti
neovisnu procjenu rizika, stvarni izvršni sandbox, posredovanje svih
ulaza/izlaza, provjeru prirodnog jezika i kompozicije zadataka,
integracijske testove te testove zaobilaženja na razini cijelog sustava.
Do tada: nije odobren kao sigurnosna granica za produkciju.
