# FT31-N integracijski dosje

Ovaj dosje čuva korisničke ulazne pakete, audit zapise i skripte uz nalaz `findings/FT31-N-ENERGY-POTENTIAL-AND-DYNAMICS.md`. `FT31N_source_bundle.zip` sadrži izvorne datoteke iz `source/`; `manifest.json` sadrži veličinu i SHA-256 svake datoteke. Tlačno-geometrijski paket priložen je zasebno kao `DRNAS_tlak_geometrija.zip`. Povezani nalazi `FIELD-PAIR-DEFORMATION`, `FIELD-PAIR-RENEWAL` i `FIELD-PRESSURE-STRETCH-EVOLUTION` već su u glavnoj istraživačkoj mapi; njihovi veliki originalni sirovi ZIP/NPZ paketi ostaju izvan repozitorija, a sažeci i dostupni identiteti datoteka navedeni su u glavnim nalazima.

## Što je pregledano

- FT31-N nehomogena energija: provjereni su lokalni bilancni izvodi i sažeti rezultati postojećih FT31-J polja. ZIP je prošao CRC provjeru; skripte nisu pokretane.
- FT31-O energetsko polje paketa: pregledan je Gauss/Hermite izvod i dostavljeni audit JSON. ZIP je prošao CRC provjeru; skripte nisu pokretane.
- FT31N geometrijska evolucija: Python i JSON su sačuvani. Pregledani su ključni presjeci, integrirani self/mixed/viscous doprinosi i egzaktni racionalni toplinski kontraprimjer; skripta nije pokretana.
- Materijalni odziv i T8 front: pregledani su README, generatori, audit skripte i dostavljeni rezultati. ZIP-ovi su prošli CRC provjeru; numeričke simulacije i auditi nisu pokretani.
- `FIELD-MATERIAL-ENERGY-LAW.md` i `FIELD-PRESSURE-CURVATURE-PATH.md` već postoje u baznoj glavnoj grani. Ovaj dosje povezuje njihove egzaktne izvode s lokalnim i materijalnim paketima; izvorni nalazi nisu prepisani.
- `FIELD-PAIR-DEFORMATION.md` i `FIELD-PAIR-RENEWAL.md` daju točne kinematičke/logaritamske identitete uz konačne periodičke pokuse. Korekcija `2q−2σ²` može biti negativna; uzorak parova nije gornja ograda `||∇u||∞`.
- `FIELD-PRESSURE-STRETCH-EVOLUTION.md` daje evoluciju istezanja vrtložnosti i egzaktne primjere oba predznaka tlačnog člana, uz argument lokalizacije na R³. Taj argument nije DNS, a neovisna recenzija nije obavljena.
- [Sinteza 2.9 — EXIT04](../../DRNAS_Sinteza_2_9_EXIT04.pdf) objedinjuje dopune u 15 početnih stranica, a zatim čuva punu sintezu 2.8 bez izmjena.
- `FIELD-SCALE-FEEDING-CAPACITY.md` razlikuje kapacitet izravnog izvora od ukupnog prijenosa J+H, bilježi fazne rekonstrukcije i traži evolucijsku ogradu modalnih smjerova. Reprodukcijski arhiv `DRNAS_kapacitet_napajanja.zip` ostaje izvan repo-a; SHA-256 `0aa95f94640cf5d65e9e21220daca5bc8372b2e7bb7e16725ac51a22e501906b`.
- `FIELD-NORMALIZED-RATE-TURN.md` izvede skalno nepromjenjiv kriterij `∫[χ_turn−1]₊dτ` i prikazuje dva periodička obrata uz rezolucijsku/vremensku kontrolu; za Core se koristi oznaka χ_turn da se razlikuje od kritične norme χˢ. ZIP ostaje izvan repo-a, SHA-256 `e717e0c55ba6029879e358006250e977d753990864dfd2f786494dc38626e363`.

## Ključna klasifikacija

Egzaktne analitičke identitete (filtrirana bilanca, Hermiteova dekompozicija, materijalna energetska bilanca i shear kontrola) odvajamo od plivajućih točkastih uzoraka. Periodički Fourier–Galerkinovi rezultati nisu R³ simulacije ni intervalne ograde. Uzorkovane promjene predznaka ne daju certificirane korijene; post hoc Eulerove kocke nisu materijalne putanje. Nema zatvorenog paketskog toka, dokaza konačne brzine fronta ili dokaza opće regularnosti.

## Ulazi i integritet

- `FT31N_source_bundle.zip` — raniji ulazi i audit paketi. Sadržaj je naveden u `manifest.json`, s SHA-256 i veličinom svakog izvornog fajla.
- `DRNAS_tlak_geometrija.zip` — tlak/Hessian line-integral kod, audit i četiri periodička traga; SHA-256 naveden u manifestu.
- Izvorni arhivi, zaprimljeni uz zasebne nalaze ali izvan ovog repozitorija: `DRNAS_pair_deformation_test.zip` — SHA-256 `e462fd30070f0b6a5d5175bc84471948c618ddcd80015986dc71ab47f0c5d96d`; `DRNAS_pair_renewal_T4.zip` — `bb3c7215c8689d516a013ac7b6b4043bba7c5ba7bb5c604be6803d1e47623d0e`; `DRNAS_FIELD_PRESSURE_STRETCH_2026-12-11.zip` — `a18cf2514b4dafbd2333f6b807dfd14115de1e20017c5eb6bd0fd7f0b63d0171`. Ti se SHA-256 čuvaju kao podrijetlo ulaza; arhivi nisu spremljeni u Git jer ova integracija nema njihove bajtove za prijenos.
- `DRNAS_kapacitet_napajanja.zip` — SHA-256 `0aa95f94640cf5d65e9e21220daca5bc8372b2e7bb7e16725ac51a22e501906b`; originalni arhiv nije dio repo-a, nalaz i sažeti rezultati jesu.
- `DRNAS_FIELD_RATE_TURN_2026-12-11.zip` — SHA-256 `e717e0c55ba6029879e358006250e977d753990864dfd2f786494dc38626e363`; originalni arhiv nije dio repo-a, nalaz i sažeti rezultati jesu.

Četiri nova korisnička ZIP paketa prošla su `unzip -t` prije stavljanja u bundle. Dodatni `DRNAS_tlak_geometrija.zip` također je prošao `unzip -t`, a SHA-256 se slaže s nalazom glavne grane. Izvorne skripte za ovaj integracijski dosje nisu ponovno pokrenute; izvorni zapisi uz pair-renewal i pressure-stretch nisu kopirani u repozitorij. PDF je izgrađen iz očitanih rezultata i dvije nove sintezne stranice vizualno su pregledane. Nije proizveden novi DNS/Core rezultat.
