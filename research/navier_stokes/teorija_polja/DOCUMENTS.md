# Dokumenti i arhivi

## FIELD-TRANSFER01 · Istraživački dodaci od 13.12.2026.

[Objedinjeni nalaz](findings/FIELD-TRANSFER01.md) · [Programi](transfer/README.md) · [SHA-256, veličine i Git objekti](evidence/FIELD-TRANSFER01/manifest.json). U arhivima su izvorni tekstovi, kôd i rezultati. Glavni PDF 3.0 ostaje sačuvan.

| Pokus | Rad | Reprodukcija |
|---|---|---|
| Faza i prijenos energije | [PDF, 10 str.](evidence/FIELD-TRANSFER01/DRNAS_Faza_i_prijenos_energije.pdf) | [ZIP](evidence/FIELD-TRANSFER01/DRNAS_Faza_kod_i_podaci.zip) |
| Gustoća prijenosa | [PDF, 3 str.](evidence/FIELD-TRANSFER01/DRNAS_Gustoca_prijenosa.pdf) | [ZIP](evidence/FIELD-TRANSFER01/DRNAS_Gustoca_provjera.zip) |
| Obrat neto snage | [PDF, 7 str.](evidence/FIELD-TRANSFER01/DRNAS_Obrat_neto_snage.pdf) | [ZIP](evidence/FIELD-TRANSFER01/DRNAS_Obrat_provjera.zip) |
| Faza i simetrija | [PDF, 4 str.](evidence/FIELD-TRANSFER01/DRNAS_Faza_i_simetrija.pdf) | [ZIP](evidence/FIELD-TRANSFER01/DRNAS_Faza_i_simetrija_provjera.zip) |
| Smjer smicanja | [PDF, 4 str.](evidence/FIELD-TRANSFER01/DRNAS_Smjer_smicanja.pdf) | [ZIP](evidence/FIELD-TRANSFER01/DRNAS_Smjer_smicanja_provjera.zip) |

- **[Teorija polja fluida 3.0](DRNAS_Teorija_polja_fluida_3_0.pdf)** je glavno javno izdanje od 12.12.2026. Ima 120 stranica. Prvih 18 donosi nove izvode i numeričke provjere, a stranice 19–120 sadrže izdanje 2.9. [Nalazi](findings/FIELD-3-0.md) i [manifest](evidence/FIELD-3-0/manifest.json) navode izvore, provjere i otvorene tvrdnje. SHA-256 `453d16958bd21bcb5a561d598d3acd528accf1f6ede0fe65727d6cf27d503f78`. Ova dopuna ne uključuje sirova polja.
- **Prethodno izdanje** · [DRNAS sinteza 2.9 — EXIT04](DRNAS_Sinteza_2_9_EXIT04.pdf), 102 stranice: 15 stranica nove dopune i cijeli referentni tekst 2.8 od 87 stranica. SHA-256: a1d86a30bd5ebf6dce6a57222ec42e81e9b251b17cf7b8b36ce6bcb5993ed792; dopuna zadržava R³ UNKNOWN.
- [Sinteza 2.6 u mainu](DRNAS_Objedinjena_sinteza_teorije_fluida_2_6.pdf), blob 9170680d8f360f8bf564c264f14c1c2c22b584d2.

- Prethodna objedinjena sinteza 2.7, 77 str.: Library /DRNAS – teorija polja fluida/DRNAS_Objedinjena_sinteza_teorije_fluida_2_7.pdf; Library file_id file_00000000ca2881f4a5689c1532c4b18b. SHA256 lokalne datoteke: 0f040f028354790ac86b6dc0d59817463d11ca1ce482d566b1353d0cd13657d4. PDF nije binarno kopiran u GitHub ovim PR-om; referenca nije javni link za preuzimanje.
- Sinteza 2.6, 71 str., sačuvana u Library (file_00000000d65c8243b5839cee4a757b5a).
- Izvorni referentni dokument 2.0, 17 str., PDF file_00000000842c8210ab8001a302cb164d; [LaTeX](v2/DRNAS_Teorija_polja_fluida_2_0.tex). Izvorni commit c0bb67bafe9037df071107e42b66cb2c81922b2d; kopija protokola/ledger-a/audita iz d6a83848291b4cf0daf64ed014b0323857ff6696.
- [Sinteza PR #349](https://github.com/Frane12/DRNAS-GENESIS/pull/349), pregledati aktualni head prije uporabe.
- [MATERIAL-LIFECYCLE01](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48597455715): artefakti 16433520990 (96³) /16451494401 (128³), nu=.04; uzorkovane putanje, ne puna polja.
- [256³ referentni arhiv](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/47890474837/artifacts/16103629912): 477107743 bytes prema GitHub metapodacima, sadržaj treba pregledati prije tvrdnje o dostupnosti potrebnih polja.
- Lokalni ZIP-ovi FINE15–INTERFACE24 i njihove hash vrijednosti navedeni su u [zapisima](findings/INDEX.md). Nisu uploadani na GitHub; dostupnost kroz razgovor/Library treba provjeriti prije reprodukcije. Ne tretirati ime ili hash kao dokaz posjedovanja bajtova.

Svaka buduća verzija dobiva vlastiti manifest, SHA256, izvor, datum i zaseban status stvarne dostupnosti. Stare verzije ostaju.

- [Prateći registar dopune 2.7](DOPUNA_2_7_REGISTAR.md), sačuvan u aktualnoj mapi; zasebni FT27 i ACTIVE nalazi.

## Provjera arhiva 15–24
Na 11.12.2026. lokalne datoteke FINE15–INTERFACE24 (deset ZIP-ova) ponovno su hashirane. SHA256 svih deset odgovaraju izvornim #291 zapisima. To potvrđuje identitet arhiva u ovom razgovoru, ne numeričku ispravnost svih sadržaja. ZIP-ovi i sinteza 2.7 nisu preneseni u GitHub ovom integracijom; za ponovnu analizu treba dohvatiti njihove stvarne bajtove iz razgovora ili Library ako su ondje pohranjeni.

- **2.8-A1, FT28-AUDIT01 (11.12.2026.)**: [znanstveni izvor i audit](findings/FT28-AUDIT01.md). Lokalno izrađen PDF DRNAS_Sinteza_2_8_A1_FT28_obrat_2026-12-11.pdf, 3 str., SHA256 32bb7bda18a6e93a8c1f1073652b370248c60e65bb24111315217ecada37e449. Reprodukcijski ZIP SHA256 912d4d5471ebece44d24ef1bd587fedc45bdbd33743353cdbd89a39119a29d33. Dostupni kao datoteke u razgovoru; prvi Library upload odbijen, binarni GitHub prijenos nije izvršen. Središnji puni PDF ostaje 2.8. Izvorni CI artefakti i SHA u zapisu.

- **2.8-A2, FT28-A02 (11.12.2026.)**: [znanstveni izvor](findings/FT28-A02.md), [racionalni checker](evidence/FT28-A02/exact_tg.py). Lokalni PDF DRNAS_Sinteza_2_8_A2_certifikat_obrata.pdf, 2 str., SHA256 f091a7493042d45a6132efd962463c0bac84c77fe96e7a5374402f8683043abe; ZIP DRNAS_FT28_A02_reprodukcija.zip SHA256 51251b7bc892cdf59f0b1e3116e5b896fa27e13f97d65fce8105d77a8db4a520, CRC PASS. Oba Library uploada odbijena AccessDeny; binarno nisu preneseni u GitHub. Izvorni 2.8 i 2.8-A1 očuvani; A2 je dopuna, ne potpuna zamjena glavnog PDF-a. Neovisni CI/revizija pending u trenutku izrade zapisa.

Finalna 2.8-A2 dopuna nakon CI 6/6: PDF SHA256 82bd8fdcc81276fd205ad21276d75338363d1b9982afc7fb38a8c9946df8fa97; ZIP SHA256 d576e6fff7289b671bff6a7386247f24433e2a48b6ef61f8956b16b08b18b78d. Ista imena kao prethodna lokalna pre-CI verzija, ažurirani sadržaj uključuje CI rezultate; konačni upload u Library odbijen AccessDeny, nisu binarno preneseni u GitHub. [Izvor i CI tablica](findings/FT28-A02.md).

### Dopuna 2.8-A3 — 11.12.2026.
[FT29-A01](findings/FT29-A01.md): lokalni PDF `DRNAS_Sinteza_2_8_A3_materijalni_obrat.pdf` (3 str., render pregledan), SHA256 `0111214772fdc60e0a7cafecd5e12e3846298e3094008914a6f87c8fd929695b`; reprodukcijski ZIP `DRNAS_FT29_A01_reprodukcija.zip` (13 stavki, CRC PASS) SHA256 `cb3bb9a88c5042e0ad7869dc71b8a573fdcc3847e1ce31d6ae9ead80ca294b9f`. Lokalna isporuka, ne tvrdi se binarni upis u GitHub. Puni PDF 2.8 i izvorni 2.6 ostaju očuvani; A3 je zasebna dopuna.

- **2.8-GND09 (11.12.2026.)**: [znanstveni izvor](findings/FT30-GND09-full-residual-response.md), [racionalni checker](evidence/FT30-GND09/point.py). PDF dopuna DRNAS_Sinteza_2_8_GND09_puni_rezidual.pdf, 3 str., SHA256 978776b0a0cb100302f5ed8a4f64180dcad45f2835eae67a615a127f9b659a74; ZIP DRNAS_FT30_GND09_full_residual.zip, SHA256 b4accfef491807271cbed34dab89d42fc95215207fa8121dc7cd6df9207d46bf, CRC PASS. Lokalna isporuka, binarni GitHub prijenos nije izvršen. Središnji puni PDF ostaje 2.8, sačuvana 2.6. Nova CI provjera zasebno.


## FT30 — provjerena dostupnost reprodukcijskih arhiva
U ovom ciklusu ponovno su izračunati SHA256 i CRC svih sedam ranijih lokalnih FT30 ZIP-ova; hashovi su identični manifestima u pojedinačnim nalazima. GND02 alignment pilot, GND03 split, GND04 stress budget, GND05 lag audit, GND06 response audit, GND07 M bound i GND08 local response dostupni su kao lokalne datoteke razgovora, ne tvrdi se binarni GitHub prijenos. Njihovi izvori i hashovi u [kronologiji](findings/INDEX.md).
- [GND09 — adaptivni Galerkin](findings/FT30-GND09-adaptive-response.md): DRNAS_FT30_GND09_adaptive_response.zip, 322816 bytes, 27 stavki, CRC PASS, SHA256 567caf99b0f177e620902e60675689c9921a65b6fa4c5429dad3047845e4ab57; dva Python programa, osam parova JSON/NPZ i audit. Lokalna isporuka, ne binarni GitHub upis.
- Paralelni [GND09 — puni rezidual](findings/FT30-GND09-full-residual-response.md) ostaje zaseban nalaz i manifest iznad; nije isto što i adaptivni Galerkin. Njegov egzaktni racionalni rezultat nije ponovno izvršen u ovom ciklusu.
Središnji puni PDF 2.8 i izvorni 2.6 nisu mijenjani. FT29-A01 CI SUCCESS i normalan merge #357 potvrđeni naknadno.

- [GND10](findings/FT30-GND10-full-adaptive-response.md): lokalni DRNAS_FT30_GND10_full_adaptive.zip, 192009 bytes, 27 stavki, CRC PASS, SHA256 2040389048c2799e77d6f9cef3e744ad28a0bb7298d2835a4a53dcfdab164bd1. Osam JSON/NPZ parova, kod, audit i logovi; binarni prijenos u GitHub nije izvršen. Puni PDF 2.8 očuvan.

- [GND11](findings/FT30-GND11-viscous-residual.md): lokalni DRNAS_FT30_GND11_viscous_residual.zip, 135582 bytes, CRC PASS, SHA256 9a7ca28677f734985c7ef3b671455c733088942966d4db4f1a943066018c498f; kod i šest JSON/NPZ parova, koristi izvorne GND10 NPZ. Binarni GitHub prijenos nije izvršen.

- [GND12](findings/FT30-GND12-cubic-path.md): lokalni DRNAS_FT30_GND12_cubic_path.zip, 107454 bytes, CRC PASS, SHA256 372e3e266eafe756609ce5be048b3eab3abdc7a75b0a0f15b86f61f362cccc27; četiri JSON/NPZ para, kod, audit, logovi; koristi GND10 ZIP. Binarni GitHub prijenos nije izvršen.

- [GND13](findings/FT30-GND13-rational-moving-response.md): lokalni DRNAS_FT30_GND13_rational_moving_response.zip, 13792 bytes, CRC PASS, SHA256 d836f98d2fce55a058d05b2b03080e49ab126ad24dfe4734c53b73f8b86c88f0; racionalni checker, dva certifikata, DNS kod i tragovi, audit i logovi. Nije binarno prenesen u repo. Ispravljen prepis SHA256 GND12 ZIP-a prema stvarnim lokalnim bajtovima.

- [GND14](findings/FT30-GND14-amplitude-viscosity.md): lokalni DRNAS_FT30_GND14_amplitude_viscosity.zip, 63711 bytes, CRC PASS, SHA256 c739098b1454ef53ba6a82f049bff630b98649e87c408a0969a641aa4d3fd246; racionalni provjerivač, 11 certifikata, DNS kod i tri DNS JSON-a, audit i logovi. Binarni GitHub prijenos nije izvršen.

- [GND15](findings/FT30-GND15-mixed-geometry-scale.md): lokalni DRNAS_FT30_GND15_mix.zip, 118415 bytes, CRC PASS, SHA256 f66c0ad67cff7fd6b0a0197a2ca24437a7f5568ead462cc9b16bb1db786aef5d; 17 racionalnih certifikata, 5 DNS JSON-ova (15 pokretanja), 5 lokaliziranih pokusa, kod, matrica i audit. Binarni GitHub prijenos nije izvršen.


## Paralelna paketna kampanja A3–A22 (11.12.2026.)
[Objedinjeni registar](findings/A3-A22-R3-CONTRACTION-LEDGER.md), [A22](findings/A22-R3-UNIFORM-GRADIENT.md). Lokalni ZIP DRNAS_A3_A22_reprodukcija.zip, 478502 bytes, 88 stavki, CRC PASS, SHA256 fb40b2bc922a41580fa103fe97a19aa18889c2149c362eaa866406147efc5e1e. Isporučen u razgovoru, ne binarno prenesen u GitHub. Priloženi PDF DRNAS_Sinteza_R3_amplitudni_prag.pdf SHA256 140639ec029e7917c36f1277ae027b5e9bb06574dde172870802fa538d1f8a22 i DRNAS_Sinteza_2_8_GND11_CRITICAL(1).pdf SHA256 39c9c29466ab86ce06006a6d9f96eb0504112cafa38b552c87d19a7c0383afd2, dostupni u razgovoru, nisu ovim zapisom uploadani. GND11-CRITICAL #360 zaseban otvoren PR pri očitanju. Glavni puni PDF 2.8 ostaje netaknut.

- [GND16](findings/FT30-GND16-R3-heat-reference.md): lokalni DRNAS_FT30_GND16_R3_heat_reference.zip, 117798 bytes, CRC PASS, SHA256 6efa9dd3cf28f9d5716efcdb7427da736edf482b172db60a8a1501186be8d63f; racionalni checker, četiri rezultata, tri periodička DNS traga, audit i kod. Binarni GitHub prijenos nije izvršen.

- [GND17](findings/FT30-GND17-first-picard-residual.md): lokalni DRNAS_FT30_GND17_picard.zip, 11858 bytes, CRC PASS, SHA256 217d390857457df3f924b47dfd3ca302b49909b7f5c3fbbfce05a6976cfc9fda; kod, četiri rezultata i tri izvorna arhivska DNS traga. Binarni GitHub prijenos nije izvršen.

- [GND18](findings/FT30-GND18-sharp-gaussian-residual.md): lokalni DRNAS_FT30_GND18_sharp_gaussian_residual.zip, 17834 bytes, 14 stavki, CRC PASS, SHA256 dbafa4f60588a2323c968d3c35f7689bdd587d5491c3a012cc149b119698c3d6. Racionalni checker i 8 evaluacija, 4 DNS traga, audit i kod. Binarni GitHub prijenos nije izvršen.

- [GND19](findings/FT30-GND19-pressure-cancellation.md): lokalni DRNAS_FT30_GND19_pressure_cancellation.zip, 46130 bytes, CRC PASS, SHA256 103b182feed549430eeaa0a99d0b8b62c2832201550e558b75a53b834f307c56. Racionalni checker i rezultati, četiri nove dijagnostike, četiri arhivska traga i audit. Binarni GitHub prijenos nije izvršen.

- [GND20](findings/FT30-GND20-R3-nonlinear-interval.md): lokalni DRNAS_FT30_GND20_R3_nonlinear_interval.zip, 81513 bytes, CRC PASS, SHA256 fd9c134ceee2f5d5da6bcd4315d743ae831e76d1c65794c81355ba4a522a920c. Sedam racionalnih certifikata, četiri nova DNS traga, pet arhivskih, kod i audit. Binarni GitHub prijenos nije izvršen.


- [FT31](findings/FT31-CRITICAL-RENEWAL-BUDGET.md): dopuna uz 2.8, glavni PDF nije mijenjan. Izvorni DRNAS_FT31_kriticni_rep_pilot.zip (6746 bytes, 5 stavki, CRC PASS, SHA256 7b211746ac1bddc672e34e8dd560ef1d11381698ae9964d22b40f88b2bddaf80) pohranjen u [reverzibilnom Base64 obliku](evidence/FT31/DRNAS_FT31_kriticni_rep_pilot.zip.b64), Git blob c90d4385be1c4216251bff055aad2bed1b4e40bc potvrđen identičan lokalnom kodiranju. [audit.py](evidence/FT31/audit.py) Git blob 21aa7f40e7ceae91358af68a7efbac993790b21d, izvršen lokalno PASS. Iz mape evidence/FT31: python audit.py provjerava dekodirani arhiv, hash i spremljene rezultate; base64 -d DRNAS_FT31_kriticni_rep_pilot.zip.b64 > DRNAS_FT31_kriticni_rep_pilot.zip vraća izvorne bajtove. Nije zaseban binarni ZIP/PDF upload. 9 pokretanja/45 uzoraka; novi DNS NOT_RUN, R³ UNKNOWN.

## CORE-FLUID01 — Core 0.41.23
[Nalaz](findings/CORE-FLUID01.md), [kod i reprodukcija](evidence/CORE-FLUID01/README.md), [preostale obveze](evidence/CORE-FLUID01/roadmap.json). Tekstualna razvojna dopuna sintezi 2.8, ne novi globalni dokaz.
- [GND21](findings/FT30-GND21-second-picard-filtered-error.md): lokalni DRNAS_FT30_GND21_second_picard.zip, 32791 bytes, 23 stavke, CRC PASS, SHA256 a416784d8039eaa5e6edeb85e6bd43590d0f5f2099368e6f2b66bd2daf4680f0; racionalne ograde, četiri arhivske i dvije nove DNS kontrole, kod i audit. Binarni GitHub prijenos nije izvršen.

- [GND22](findings/FT30-GND22-R3-second-reference.md): lokalni DRNAS_FT30_GND22_R3_second_reference.zip, 161368 bytes, CRC PASS, SHA256 221920fa06928cb165919a1f47bcc3abe014325ff4405e9dfc004fb1e12a726b; racionalni H i norme, egzaktna konvolucijska reprezentacija, 4 certifikacijska izlaza, 6 arhivskih i 1 novi DNS trag, kod i audit. Binarni GitHub prijenos nije izvršen.


## FT31-B–G — lokalne reprodukcijske arhive i izvorni kod (11.12.2026.)
Svi ZIP-ovi ponovno provjereni CRC PASS, lokalni audit programi izlaz 0. Broj stavki i SHA256:
|arhiv|bytes|stavke|SHA256|
|---|---:|---:|---|
|DRNAS_FT31B_ponderirani_budzet.zip|20887|5|d41872abec6a782f01955e12e9a2d53a57d520fbe2d9d6375dcfa91b179cb659|
|DRNAS_FT31C_potpisani_budzet.zip|45321|7|282f0351cade33fe33e59a0324d5fb73071a72238d66d2aba606bb6f47f906a9|
|DRNAS_FT31D_fiksna_energija.zip|22102|7|f4e9020b43820fbb2e8dcb493ea6576e11a3a05e8ec0ad54fb2bd3d108ba36cc|
|DRNAS_FT31E_obnova_spektralni_budzet.zip|159767|5|1003d271bae999ff9545dc08f9e61d44e0e8130a2cb7ac4da8421faf4a2d02a5|
|DRNAS_FT31F_helicitet_dvije_obnove.zip|1366059|12|a186158f04c317d3b1ac89eef935fd4b217a3dfec0adae300898c7ed5d6995d1|
|DRNAS_FT31G_tri_obnove.zip|532275|16|8e5ecd9672bbfb0b89115e9a0b75e44961c6b1dce7ddb621e8357b8c85f4321d|
[Registar B–F](findings/FT31-B-F-RENEWAL-LEDGER.md), [FT31-G](findings/FT31-G-MULTISCALE-RENEWAL.md), [racionalni checker](evidence/FT31G/certify.py), [DNS](evidence/FT31G/dns.py), [audit](evidence/FT31G/audit.py), [ulaz](evidence/FT31G/candidate.json). G cert.json ponovno izračunat bajt-za-bajt identično, SHA256 946cfafa135dc007e65cc7a400d8d10cac9b8746957199322e117c30f2c317ad. Originalni ZIP-ovi i sirovi tragovi ostaju lokalno isporučeni u razgovoru; nisu binarno preneseni u repo. Glavni PDF 2.8 nije mijenjan. R³ UNKNOWN.


## Sinteza 2.9 i integrirana evidencija — 11.12.2026.

- [DRNAS_Sinteza_2_9_EXIT04.pdf](DRNAS_Sinteza_2_9_EXIT04.pdf): dopunski izvještaj s Coreovim uvjetnim Lyapunovovim budžetom, FT31-N/O, materijalnom bilancom i tlakom, geometrijom parova te evolucijom istezanja vrtložnosti. Iza dopune slijedi neizmijenjeni cijeli PDF 2.8.
- [FT31-N integracijski dosje](evidence/FT31N/README.md), [izvorni bundle](evidence/FT31N/FT31N_source_bundle.zip), [manifest](evidence/FT31N/manifest.json) i [tlačno-geometrijski paket](evidence/FT31N/DRNAS_tlak_geometrija.zip).
- [FIELD-PAIR-DEFORMATION](findings/FIELD-PAIR-DEFORMATION.md), [FIELD-PAIR-RENEWAL](findings/FIELD-PAIR-RENEWAL.md), [FIELD-PRESSURE-STRETCH-EVOLUTION](findings/FIELD-PRESSURE-STRETCH-EVOLUTION.md) i [FIELD-SCALE-FEEDING-CAPACITY](findings/FIELD-SCALE-FEEDING-CAPACITY.md) te [FIELD-NORMALIZED-RATE-TURN](findings/FIELD-NORMALIZED-RATE-TURN.md) nalaze se u istraživačkom nizu maina. Njihovi veliki sirovi NPZ/ZIP arhivi ostaju odvojeni od repozitorija; SHA-256 i dostupnost navedeni su u nalazima/evidenciji.
- Nije pokrenut novi 3DNS ni native Core posao u ovom integracijskom ciklusu. Coreov novi scalarni izlaz uvjetan je na već prihvaćene pune normativne panele; PDE provenijencija i opća regularnost nisu verificirane.
- Izvorni arhiv spektralnog kapaciteta `DRNAS_kapacitet_napajanja.zip` nije uključen u repo; SHA-256 `0aa95f94640cf5d65e9e21220daca5bc8372b2e7bb7e16725ac51a22e501906b`. Main sadrži nalaz; izvorni ZIP ostaje razgovorni/lokalni dokazni ulaz.
- Reprodukcijski arhiv normaliziranog obrata `DRNAS_FIELD_RATE_TURN_2026-12-11.zip` nije uključen u repo; SHA-256 `e717e0c55ba6029879e358006250e977d753990864dfd2f786494dc38626e363`. U mainu je nalaz; izvorni ZIP ostaje razgovorni/lokalni dokazni ulaz.


## Tekstualna dopuna PACKET-MIN11–13 — 12.12.2026.
[Integrirani audit](findings/PACKET-MIN11-13-INTEGRATED-AUDIT.md) i [manifest CI artefakata](evidence/PACKET-MIN11-13/audit.json): exact-head izvori i GitHub digest metadata, ZIP bajtovi nisu preuzeti ni lokalno verificirani. Ova dopuna nije novi PDF; referentni 2.9 EXIT04 ostaje neizmijenjen i njegova postojeća hash vrijednost ostaje važeća.

## 13.12.2026. · CORE-RENEWAL-4-8-16

[Ponovno napajanje repa na skalama 4, 8 i 16](findings/CORE-RENEWAL-4-8-16.md) dopunjuje izdanje 3.0. [Arhiva s kodom i certifikatima](evidence/CORE-RENEWAL-4-8-16/DRNAS_CORE_ponovno_napajanje.zip) · [Tablica](evidence/CORE-RENEWAL-4-8-16/result.csv) · [podaci i provjera](evidence/CORE-RENEWAL-4-8-16/manifest.json). Glavni PDF ostaje neizmijenjen.


## 13.12.2026. · CORE-AUDIT-BRIDGE11 — zasebna ciljana PDF dopuna

[DRNAS_AUDIT_BRIDGE11_2026-12-13.pdf](https://chatgpt.com/library?file_id=libfile_fde3_f-640b2275383c8191bb92376d2d9829d7_cc6747a844848191a337e062a64f81c5&account_id=personal) — šest stranica, presjek kampanja 22:23 Europe/Zagreb; sign-count ispravak, rezultati BRIDGE07/LOCAL-DONOR/UNIFIED i provjereni analitički zaključci. [Znanstveni zapis](findings/CORE-AUDIT-BRIDGE11.md) i [manifest izvora](evidence/CORE-AUDIT-BRIDGE11/manifest.json).

Lokalni izvor PDF-a: 68119 bajtova, SHA256 078bc8e2e5f1bd57eb861be880618cd99a44ade6aeb2e36c2306f7753ee4cd57. Binarni PDF nije prenesen u GitHub. Priloženi RAW_DYNAMIC36 (453 stranice) ostaje povijesna verzija završena na DYNAMIC36; detaljno su u ovom auditu pregledane završne četiri stranice, ne sve povijesne tvrdnje. Ova dopuna ne produžuje četiri posebna certifikata i nije potpuna zamjena velikog PDF-a.


Konačna spremljena PDF reprezentacija: 93090 bajtova, SHA256 686e166f439b240573b28185237b80da13d2cff6ce2c3bfd613bc4ef96b8ba12; svih šest tekstova i rasteriziranih stranica identično lokalnom izvoru. Binarna razlika je u PDF reprezentaciji, ne u sadržaju stranica.


### CORE-AUDIT-BRIDGE11 — aktualna revizija 1, dopuna 22:33

Isti audit PDF sada ima **7 stranica**: prethodnih šest stranica ostalo je tekstualno i pikselno identično, a sedma dodaje nove LOCAL-DONOR02 rezultate (4/6 završeno) i izoliranu vremensku usporedbu na128³. Verzija0 opisana iznad ostaje povijesni presjek; aktualna verzija1 koristi isti stabilni identitet dokumenta.

Lokalni izvor revizije1:114189 bajtova, SHA256 0a15533b2bcc3c1d56abac704a81cf06fafd19d82caab7a81b23ac1ab296b58f. Potvrda spremanja ima veličinu139156 bajtova za spremljenu PDF reprezentaciju; nema tvrdnje o binarnoj identičnosti te reprezentacije s lokalnim izvorom. Manifest čuva obje veličine. Binarni GitHub upload nije izvršen.


## RAW-ANGULAR-MID12 — lokalni PDF i kontrolna točka
13.12.2026. [Znanstveni izvor](findings/RAW-ANGULAR-MID12.md), [audit](findings/CORE-ACTIONS-CUMULATIVE-AUDIT12.md), [CI](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49175873682). Lokalni datotečni nasljednik prethodnog MID-BAND11 PDF-a: 481+2=483 str.; svi prethodni tekstovi identični; tri prethodna rastera identična, obje nove stranice vizualno pregledane. Ne predstavlja objedinjavanje svake paralelne grane. Binarni prijenos nije izvršen; javni PDF 3.0 i original 2.6 nisu mijenjani.

| Lokalna datoteka | Bajtovi | SHA256 |
|---|---:|---|
| DRNAS_RAW_ANGULAR_MID12_dodatak.pdf |51276|003ac61ec48d45a11d21cc5375473b33a249fc84b9e453a4fe6a16aa44ea64ff|
| DRNAS_Lokalna_sinteza_RAW_ANGULAR_MID12.pdf |10404351|529dffcec8a69201749b2af91fdfeaac48337b77304e81ba7ff199a138b0b551|
| DRNAS_RAW_ANGULAR_MID12_reprodukcija.zip |3471826|2d8fe88394858f90bb89b71346ef6f6673b2c864365cb1fd529af663a2847eb1|
ZIP 34 stavke, CRC PASS, s originalnim izvučenim LOW-CLOCK10 poljima i manifestima, kodom i rezultatima. Lokalno ponovno izvršeni check.py, replay.py, review.py. FT31-H/I i posebni R³ certifikati nisu revalidirani; globalna regularnost OPEN.

## RAW-COMPOSITE-PROJECTION19 — lokalni djelomični nasljednik 14.12.2026.
[Znanstveni izvor](findings/RAW-COMPOSITE-PROJECTION19.md), [sažetak i provenance](evidence/RAW-COMPOSITE-PROJECTION19/summary.json). Prethodni OCCUPATION16 491 str. + 2 = 493, svih 491 prethodnih tekstova i tri kontrolna rastera identična, dvije nove stranice vizualno pregledane. Nije sinkronizacija svih paralelnih PDF-ova; original 2.6 i javni PDF nisu zamijenjeni. Binarni upload nije izvršen.

|Datoteka|Bajtovi|SHA256|
|---|---:|---|
|DRNAS_RAW_COMPOSITE_PROJECTION19_dodatak.pdf|49604|16f400feb05e28bfbce5bca1187dae60f195d2a339b850052f6d456b9e574360|
|DRNAS_Lokalna_sinteza_RAW_COMPOSITE_PROJECTION19.pdf|10610023|20f836106858cdb574388410b5eb11aaa38ea0dc168206e2db0e1f4880c42da9|
|DRNAS_RAW_COMPOSITE_PROJECTION19_reprodukcija.zip|12904424|d3b179fd2531db80ef222d450d359b541843dbf8d4d9b9dedbb8861744e8d7fa|
ZIP 51 stavka, CRC i svi novi manifest hashovi provjereni. Neovisni adjoint replay na arhivi, egzaktna konačnodimenzionalna algebra; ne novi DNS niti globalni R³ certifikat.

## RAW-ACTION-TUBE21 — lokalni djelomični nasljednik 14.12.2026.
[Znanstveni izvor](findings/RAW-ACTION-TUBE21.md), [sažetak](evidence/RAW-ACTION-TUBE21/summary.json). Prethodni PROJECTION19 493 + 3 = 496 stranica. Svih 493 prethodnih tekstova i tri kontrolna rastera identični, tri nove stranice vizualno pregledane. Nije sinkronizacija svih paralelnih PDF grana. Original 2.6 i javni PDF neizmijenjeni. Binarni upload nije izvršen.

| Lokalna datoteka | Bajtovi | SHA256 |
|---|---:|---|
| DRNAS_RAW_ACTION_TUBE21_dodatak.pdf |55058|28080330704a3d63bec4cd11af8fd56cd7f37675676dbe52203d34a76a008d0d|
| DRNAS_Lokalna_sinteza_RAW_ACTION_TUBE21.pdf |10663980|11efde37b727f3ba87f04cdb2a2e270090ef6a68ec182280a5b2a8b77666079e|
| DRNAS_RAW_ACTION_TUBE21_reprodukcija.zip |30752|da747a241a1628617b9e3799988e0700920476cf8ac284a0b1d44fd29c36183d|
ZIP 15 stavki uključujući manifest, CRC i svi manifest hashovi provjereni. Sadrži kod, logove i audit sažetke; veliki originalni ulazi nisu duplirani, ID/hash izvora u sažetku. R³ OPEN.

## RAW-SPECTRAL-TUBE22 — lokalni djelomični nasljednik 14.12.2026.
[Znanstveni izvor](findings/RAW-SPECTRAL-TUBE22.md), [sažetak](evidence/RAW-SPECTRAL-TUBE22/summary.json). ACTION-TUBE21 496 + 3 = 499 stranica. Svih 496 prethodnih tekstova i tri kontrolna rastera identični, tri nove stranice vizualno pregledane. Ne uključuje potpunu sinkronizaciju paralelnih PDF grana. Original 2.6 i javni PDF neizmijenjeni. Binarni upload nije izvršen.

| Lokalna datoteka | Bajtovi | SHA256 |
|---|---:|---|
| DRNAS_RAW_SPECTRAL_TUBE22_dodatak.pdf |54696|7592dee30039b4f30512c62d131a2c34c10b223cfe52e2e5a8afdfabe288e75f|
| DRNAS_Lokalna_sinteza_RAW_SPECTRAL_TUBE22.pdf |10717531|c02352f890875c926f5a3680c48e48f4785dbb50d917b3ae85c3c65509db1937|
| DRNAS_RAW_SPECTRAL_TUBE22_reprodukcija.zip |38589|d7c787d69d45c5d46adf85003d2bca50b014ffcef943182389d30e66422549bd|
ZIP 11 stavki, manifest 10 datoteka i CRC provjereni. Izvorni PROJECTION19 arhiv nije dupliciran. R³ OPEN.

## RAW-HEAT-WINDOW23 — lokalni djelomični nasljednik 14.12.2026.
[Znanstveni izvor](findings/RAW-HEAT-WINDOW23.md) · [sažetak](evidence/RAW-HEAT-WINDOW23/summary.json). TUBE22 499 + 3 = 502 stranice. Svih 499 prethodnih tekstova i tri kontrolna rastera identični, tri nove stranice vizualno pregledane. Ne uključuje sinkronizaciju svih paralelnih PDF grana. Original 2.6 i javni PDF neizmijenjeni. Binarni upload nije izvršen.

| Lokalna datoteka | Bajtovi | SHA256 |
|---|---:|---|
| DRNAS_RAW_HEAT_WINDOW23_dodatak.pdf |54324|bdb4e73606724728ee67b1ad944a23b82df8b6af947cfb9014d5b9b233b9b45e|
| DRNAS_Lokalna_sinteza_RAW_HEAT_WINDOW23.pdf |10770740|ef167d86b489560f72282a178e3742b02c617ca3f500ad07653ac0e3542921cd|
| DRNAS_RAW_HEAT_WINDOW23_reprodukcija.zip |1843578|ed92a66826d156c4ace7273f0e791a6188c8101ce05ee1666d0ee2ab88823f7e|
ZIP 12 stavki, manifest 11 datoteka i CRC provjereni. R³ OPEN.

## RAW-PICARD-WINDOW24 — lokalni djelomični nasljednik 14.12.2026.
[Znanstveni izvor](findings/RAW-PICARD-WINDOW24.md) · [sažetak](evidence/RAW-PICARD-WINDOW24/summary.json). WINDOW23 502 + 3 = 505 stranica; prethodni tekstovi identični, tri kontrolna rastera identična, tri nove stranice vizualno pregledane. Nije potpuna sinkronizacija paralelnih grana; original 2.6 neizmijenjen. Binarni upload nije izvršen.

| Lokalna datoteka | Bajtovi | SHA256 |
|---|---:|---|
| DRNAS_RAW_PICARD_WINDOW24_dodatak.pdf |55245|30afd4bec7592ff380e591ed70199896d8630a8459294a1985cc51ce5e22eaf9|
| DRNAS_Lokalna_sinteza_RAW_PICARD_WINDOW24.pdf |10824675|693c4922d01f4cf0ce2f13fdc05e85c840b24f5888a69c7a9d7712153c5e8975|
| DRNAS_RAW_PICARD_WINDOW24_reprodukcija.zip |1119903|f815d7c215263b7ecbddd1b73afbef8fe401d0a76e595ffe247bb584fcca0bcb|
ZIP 16 stavki, manifest 15 datoteka i CRC provjereni. R³ OPEN.

## RAW-NONRESONANT-WINDOW25 — lokalni djelomični nasljednik 14.12.2026.
[Znanstveni izvor](findings/RAW-NONRESONANT-WINDOW25.md), [sažetak](evidence/RAW-NONRESONANT-WINDOW25/summary.json). PICARD24 505 + 3 = 508 stranica. Tekst svih 505 prethodnih stranica i tri kontrolna rastera identični, tri nove stranice vizualno provjerene. Ne uključuje potpunu sinkronizaciju paralelnih PDF grana. Original 2.6 i javni PDF neizmijenjeni. Binarni upload nije izvršen.

| Lokalna datoteka | Bajtovi | SHA256 |
|---|---:|---|
| DRNAS_RAW_NONRESONANT_WINDOW25_dodatak.pdf |55889|d4f83eb7919a4248531b87bfef83bb9b8b34ad97ee7dea624e62165aa010f6e0|
| DRNAS_Lokalna_sinteza_RAW_NONRESONANT_WINDOW25.pdf |10879463|67b23b4f98169c1456b4a723333d1708e1c95306ae602ca571e59b07b3d6f61f|
| DRNAS_RAW_NONRESONANT_WINDOW25_reprodukcija.zip |2710746|7f1e6d0dd42a24ba5303cf31015f8d105ae860e3c2d33661f79956b89347bf5f|
ZIP 14 stavki; CRC i 13 manifest hashova provjereni. R³ OPEN.

## RAW-SIGNED-SEGMENT26 — lokalni djelomični nasljednik 14.12.2026.
[Znanstveni izvor](findings/RAW-SIGNED-SEGMENT26.md), [sažetak](evidence/RAW-SIGNED-SEGMENT26/summary.json). WINDOW25 508 + 2 = 510 stranica. Svih 508 prethodnih tekstova i tri kontrolna rastera identični, obje nove stranice vizualno pregledane. Ne uključuje potpunu sinkronizaciju paralelnih PDF grana. Original 2.6 i javni PDF neizmijenjeni. Binarni upload nije izvršen.

| Lokalna datoteka | Bajtovi | SHA256 |
|---|---:|---|
| DRNAS_RAW_SIGNED_SEGMENT26_dodatak.pdf |52052|3d78ae80d7d8c3d9620a7027cd06628305b1cccf5615651d3a331a6d9a4beee9|
| DRNAS_Lokalna_sinteza_RAW_SIGNED_SEGMENT26.pdf |10930450|fda59a05fe92ef6166fb52591d5a0b6849370bb249a58961fd558eac894f2a2e|
| DRNAS_RAW_SIGNED_SEGMENT26_reprodukcija.zip |2413268|ab0acf8c5430fa1d0c02da3bcd073b482fc272bda6cd40f062dce3895c724294|
ZIP 16 stavki, manifest 15 datoteka i CRC provjereni. Stara velika polja nisu duplicirana. R³ OPEN.

### RAW-ERROR-HEAT32 — 2026-12-14
Local successor DRNAS_Lokalna_sinteza_RAW_ERROR_HEAT32.pdf (513 pages, SHA256 51a156cd11c4b13b8d9e2ce4d7f90c4ac571c740bfb5a767f2d8a84de776cc34); addendum SHA256 4469e19a5c16d89d2482d575fbd1f58f48407bd0451a7766eb85b8088b74cf75; reproduction ZIP SHA256 ba2984c2084443a188a3bab94f738e3419f62ae9eb583015c840a5b8e6faae4e. Local only, not remote binaries; preserves prior 510 pages; not complete parallel PDF synchronization.

### RAW-HOLDOUT35-AUDIT36 — 2026-12-14
[Scientific source](findings/RAW-HOLDOUT35-AUDIT36.md). Local concise 6.0 successor DRNAS_6_0_A_HOLDOUT35_AUDIT36.pdf (30+4=34 pages, 297771 bytes, SHA256 ced42c12865737f58be448d844fcb83e1f22960a17cc7a24171475e16587f879); 30 old page texts and three old sample rasters unchanged, all four new pages visually inspected. Addendum DRNAS_6_0_A_HOLDOUT35_AUDIT36_dodatak.pdf 56280 bytes SHA256 4d63d9592cfeec6100844b4f1a495bda7067b79f69a303f615539d776dfefce8. Local reproduction DRNAS_HOLDOUT35_AUDIT36_reprodukcija.zip 485446 bytes SHA256 7d29c55c1b691bb3c82a751c29e767af057defd1e50444faf70e01dbe6b4bfc2, 14 entries, CRC + 13 manifest hashes checked. Local only; no remote binary upload, not a replacement for 513-page cumulative branch (bytes unavailable). Original 2.6 preserved. R³ OPEN.


### DRNAS 6.1 — cjelovito revidirano izdanje, 14.12.2026.
[Objedinjena znanstvena sinteza](FULL_REVISION_2026-12-14.md) · [zamrznuti registar izvora](FULL_REVISION_2026-12-14_sources.json) · [konačni PDF manifest](FULL_REVISION_2026-12-14_PDF_MANIFEST.json).

Lokalni PDF **DRNAS_Cjelovita_revidirana_teorija_6_1_2026-12-14.pdf**, 1232 stranice, 26891325 bytes, SHA256 `bb91e20f2a5160c99946d24480661c081f7b0498c8be209a6cccb656b884b970`. Uključuje 19 stranica revidirane jezgre, 34 stranice 6.0-A, svih 513 prethodnih kumulativnih stranica, 61 jedinstvenu stranicu repozitorijskih PDF-ova, 602 stranice 336 izvornih znanstvenih tekstova, registar i dvije stranice naknadnog FOCUS47 zapisa. Potvrđeno svih 547 roditeljskih tekstova stranica, 10 kontrolnih rastera i svih 71 stranica izvorne sinteze 2.6 po tekstu i rasteru; 57 stranica samostalne 2.6 po tekstu. 412 navigacijskih oznaka. Ugrađeni izvorni ZIP ponovno verificiran. Sažeta jezgra 21 stranica s FOCUS47, SHA256 `f6d02491e9d2904fc42d581c82627e0612e9fd8005acd57cd437db2440f73610`.

[Zamrznuti GitHub Actions izvorni paket](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49249130172/artifacts/16732761757), CI SUCCESS, 590 repozitorijskih datoteka + dva urednička izvora, 592/592 manifest SHA256. Unutarnji ZIP SHA256 `8ca8b66aa064f97d9b93236fdf69c65f9f0b41439c1901a72e72cc83ba6281f6`. PDF binarni sadržaj ostaje lokalni; ne tvrdi se da je PDF uploadan na main. FOCUS47 naknadno dodan iz stvarnog main zapisa, hash provjeren. Povijesne oznake privatnosti sačuvane. Nije nova potpuna neovisna revizija svake matematičke tvrdnje, novi DNS, native CORE ni admission. R³ OPEN.


### 14.12.2026. — GLOBAL SYNTHESIS48 / 6.3
[Derivation and audit](findings/CORE-GLOBAL-SYNTHESIS48.md) · [Dependency map](GLOBAL_SYNTHESIS.json) · [Audit summary](evidence/GLOBAL-SYNTHESIS48/summary.json) · [PDF manifest](GLOBAL_SYNTHESIS48_PDF_MANIFEST.json). Physical R³ strain projection C_R=1/(3√(30π)); conditional full-residual H¹ adapter. FOCUS47 7578 independent scalar checks on archived premises, zero violations; 54.9375/128 H¹, 54.1875/128 negative Z'. Full Fourier residual not independently recalculated. Original holdout 2/12, targeted full 6/12. Local PDF 1240 pages, 1235 preserved; binaries not uploaded. GLOBAL SYNTHESIS inventory added to existing orchestrator before/after worker; execution not yet verified. H12 and global R³ OPEN.

### GLOBAL SYNTHESIS49 — DRNAS 6.4, 14.12.2026.
[Izvod](findings/CORE-GLOBAL-SYNTHESIS49.md) · [PDF manifest](GLOBAL_SYNTHESIS49_PDF_MANIFEST.json). Lokalni PDF 1245 stranica (1240 + 5), 420 oznaka, SHA256 a8911e1a17bd7c734dea72c199e7d42afe57f3d28a1b99f51ace5383634f24b0, bytes 27597564; svih 1240 tekstova stranica i tri uzorkovana rastera jednaka prethodniku. Reprodukcijski paket SHA256 353d89f18e47143e3e7f2a22012f754eed6e9c0d0906b0973c1154b61f66cd1f, 11/11 manifest zapisa. Binarne datoteke nisu uploadane na main. R³ OPEN.


### 14.12.2026. · FOURIER-MOMENT54 / 6.5
[Izvod](findings/FOURIER-MOMENT54.md) · [reprodukcija](evidence/FOURIER-MOMENT54/check54.py) · [HELICAL52 audit](evidence/FOURIER-MOMENT54/replay52.py) · [sažetak](evidence/FOURIER-MOMENT54/summary.json) · [PDF manifest](FOURIER_MOMENT54_PDF_MANIFEST.json). Egzaktna R³ momentna ograda G≥(5/7)H^(-2/5)U^(7/5) iz Fourierove kape, za isti posebni trogaussovski podatak analitički T≤17.343912, sigurni t≥18 (prije 23). 1680 koraka, 3360 racionalnih korijenskih provjera. 8 HELICAL52 arhiva SHA/CRC, 158 stanja, 1422 skalarna audita, H12 prostorno prolazi, wideA/B ne; jedna 96³ dt/2 kontrola registrirana. Nema završene nove DNS pri pisanju, nema globalnog dokaza. H12, FT31-I, rani EXIT, uniformni visoki rep OPEN. Lokalni PDF 6.5: 1250 str. (1245 + 2 CLOCK53 + 3 MOMENT54), svi prethodni tekstovi očuvani, binarni upload nije izvršen.


### DRNAS 6.6 / SCALE-PRODUCT55 (14.12.2026.)
[Izvod](findings/SCALE-PRODUCT55.md) · [Manifest](SCALE_PRODUCT55_PDF_MANIFEST.json). Lokalni kumulativni PDF 1253 str., 429 oznaka, roditeljskih 1250 tekstova identično, 3 roditeljska i 3 nova rastera identična. SHA256 cfb08b7203b385228c5b8b70be943f774904656bf89557ca14bc65cef796ac91. Binarni PDF/ZIP nije uploadan. Global R³ OPEN.


### 14.12.2026. · QUARTER-POOL56 / 6.7 CI potvrđen
[Run 49313497482](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49313497482) / job 151737081572 SUCCESS on 510b73c8034e4fab27f10efbdf6f88d5376c3f81. Log reproducira 48000 intervala, 3159 skalarnih kontrola, bez kršenja, 256-part local H12 through 66/128, sign 16621/256; artefakt 16766450414, prijavljeni digest, nije neovisno preuzet u ovom koraku. GLOBAL_SYNTHESIS prije/poslije izvršen u uspješnom poslu. Tri Python blob SHA jednaka lokalno izvršenim skriptama. [PDF manifest 6.7](QUARTER_POOL56_PDF_MANIFEST.json), 1256 stranica, 433 oznake, svih 1253 roditeljskih tekstova očuvano, tri nove stranice vizualno provjerene. Reprodukcijski ZIP 11/11 hash. Binarni upload nije izvršen. R³ opća regularnost, puni H12 rezidual i donori OPEN; novi DNS/native CORE NOT_RUN. Dalje: ciljana puna rezidualna potpora, validacija faznog guarda prije povećanja broja modova.


- 6.15R (15.12.2026.): [TAIL-RATE02 manifest](TAIL_RATE02_PDF_MANIFEST.json), 1284 stranice, lokalno verified; binarni PDF pending. Izvodi i reproducibilni worker [TAIL-RATE02](findings/TAIL-RATE02.md).


### 15.12.2026. · 6.27R RECHARGE-CLOSURE10
[Kanonski izvod](findings/HARMONIC-COST07.md) · [reprodukcijska kontrola](evidence/HARMONIC-COST07/closure10_check_square.py) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json) · [PDF manifest](RECHARGE_CLOSURE10_PDF_MANIFEST.json).
Lokalni kumulativni PDF 1315 str., 500 oznaka, 8 priloga, SHA256 44c4311f86fa0de7a3b67965f84de62bf17bc35f89201fe22b62c711ed7dca7e. Očuvano svih 1312 roditeljskih tekstova stranica, 5 uzorkovanih rastera, 497 oznaka i 7 priloga; tri nove stranice vizualno i pikselno potvrđene. ZIP CRC i ugrađeni bajtovi provjereni. Binarni PDF/ZIP lokalno, NE udaljeno uploadani. Izvorni 2.6 nije mijenjan. Nova egzaktna odrezana bilanca i uvjetna rekordna ograda; CI 49514082158 SUCCESS, ne nova DNS ni globalni dokaz.


### 15.12.2026. · 6.28R RECHARGE-CLOSURE10 — kontinuirana apsorpcijska margina
[Kanonski izvod](findings/HARMONIC-COST07.md) · [reprodukcijska kontrola](evidence/HARMONIC-COST07/check_margin.py) · [checkpoint](evidence/HARMONIC-COST07/closure10_checkpoint.json) · [manifest](RECHARGE_CLOSURE10_MARGIN_PDF_MANIFEST.json). Lokalni kumulativni PDF 1317 str., 502 oznake, 9 priloga, SHA256 dfecf60dd087aa862a21344def681429da8c19c6b8dd7b07ca694dd3f4f36bf4. Svih 1315 roditeljskih tekstova, pet rastera, 500 oznaka i osam priloga očuvano; dvije nove stranice vizualno i pikselno provjerene. ZIP CRC provjeren; binarne datoteke lokalne, ne uploadane. CI 49524426473 SUCCESS, bez nove evolucije. Univerzalna regularnost OPEN.


### 15.12.2026. · 6.31R RECHARGE-CLOSURE10 — harmonijska tlačna obnova
[Kanonski izvod](findings/HARMONIC-COST07.md) · [reprodukcija kubične bilance](evidence/HARMONIC-COST07/check_cubic_pressure_budget.py) · [puni B′ audit](evidence/HARMONIC-COST07/check_bprime_full.py) · [sažetak](evidence/HARMONIC-COST07/cubic_bprime_summary.json) · [manifest](RECHARGE_CLOSURE10_HARMONIC_PRESSURE_PDF_MANIFEST.json). Lokalni kumulativni PDF 1327 str., 507 oznaka, 12 priloga; očuvano svih 1323 roditeljskih tekstova stranica, 5 rastera, 506 oznaka i 11 priloga. Četiri nove stranice raster i vizualno provjerene. SHA256 52cd65ad1aef7bd2a6c98d41f0ca49dfe0bbabdbf9a2d24c03868b306df86292. ZIP CRC i 6 SHA provjereni. Binarne datoteke lokalne, ne uploadane. Global R³ OPEN.


## 15.12.2026. · 6.32R RECHARGE-CLOSURE10
[Kanonski izvod](findings/HARMONIC-COST07.md) · [reprodukcija](evidence/HARMONIC-COST07/check_speed_normal_ledger.py) · [sažetak](evidence/HARMONIC-COST07/speed_normal_summary.json) · [PDF manifest](RECHARGE_CLOSURE10_SPEED_NORMAL_PDF_MANIFEST.json). Egzaktni centrirani normalni rad i stvarna lokalna R³ kontrola nastanka praznog repa, relativna stopa nije uniformna. 204 arhivske kontrole, 108 praznih, 0 pozitivnih Cauchy/variance defekata; niži prag V/A≈0,5805%, ne lokalni Π_*. RAW15 5/5 SUCCESS, 174/240 padova kandidatnog poda. P0 centrirani lokalni signed rad otvoren. 6.32R lokalni PDF 1331 str., 508 oznaka, 13 priloga; očuvano svih 1327 prethodnih tekstova, 5 rastera, 507 oznaka, 12 priloga; 4 nove stranice provjerene. PDF SHA256 1c82570691d323f4c1f6a17c899ab07f3ac1747661dc551f270036e9a2a9d618. Binarni upload nije izvršen. PR #433 otvoren. Global R³ OPEN.


### 15.12.2026. · 6.35R RECHARGE-CLOSURE10 — jedna posmična jezgra
[Kanonski izvod i kontrolna točka](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json). Egzaktna redukcija potpisanog tlačnog rada na visoke Fourierove modove Lerayjeva posmičnog operatora amplitudno odrezanog tenzora; uklonjivi modovi imaju konačan dualni budžet. Univerzalna vremenska ograda OPEN. Lokalni kumulativni PDF 1342 str., 511 oznaka, 16 priloga; očuvano svih 1339 prethodnih tekstova, 5 rastera, 510 oznaka, 15 priloga. 3 nove stranice vizualno pregledane. PDF `DRNAS_Cjelovita_teorija_6_35R_2026-12-15.pdf` SHA256 ec7f56f253ce7ae31969cf15bd852363f1372ca6d375e4ea9b59bb10c5b257d0; dopuna SHA256 95c0a8f77904405e56f1430a94405beb77b80eb1bf4450a1c34b059c53140d07; ZIP `DRNAS_RECHARGE_CLOSURE10_6_35R_reprodukcija.zip` SHA256 9286cd94faedfbb7402e549d898f2a71a2345c8612cc8e32e30ca378bad33b46, CRC + 6 SHA. Roditelj 6.34R SHA256 7d3bdf7f712f53c7ae3eb64f39879c3a1136df203ee2813f811a3098c7a47852. Binarni PDF/ZIP lokalni, nisu učitani. 20.000 racionalnih provjera; jedna stara snimka na 96³/144³, 2/4 aktivna panela; nije nova DNS niti certifikat. Izvorni 2.6 nije mijenjan. DYADIC-BRIDGE16 4/4 SUCCESS, dovoljan kriterij kontrakcije ne prolazi; BAND-CLOCK17 aktivan, ne duplicirati.


### 15.12.2026. · 6.36R RECHARGE-CLOSURE10 — terminalni energetski sat
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Egzaktno pojačanje amplitudnog i spektralnog reza preko integrabilne težine preostalog energetskog sata; uklonjivi dualni trošak terminalnog repa teži nuli. Nekauzalna dokazna redukcija, ne unaprijed operativna ograda. Ponderirana kontrola preklapanja BAND pojaseva, ne uniformna kritična ograda. BAND-CLOCK17 4/4 SUCCESS, 2166 čvorova, 20 prozora (10 punih viskoznih, 20 bez kontinuumske certifikacije), max saldo 1.23218e−10. Šest CI ZIP-ova stvarno preuzeto, SHA/CRC potvrđeni, 20.000 racionalnih provjera i sedam skalarnih kvadratura. PR #433 otvoren; max defekt zbroja B′ 4.16334e−17. Global R³ OPEN. Lokalni kumulativni PDF `DRNAS_Cjelovita_teorija_6_36R_2026-12-15.pdf`, 1345 str., 512 oznaka, 17 priloga, SHA256 0f01fc1a11a3ddebc7c1890e42a1db894b9ff3a7a2e0c18bef04666e7f8967b7; roditelj 6.35R SHA256 ec7f56f253ce7ae31969cf15bd852363f1372ca6d375e4ea9b59bb10c5b257d0; očuvano svih 1342 prethodnih tekstova stranica, pet usporednih rastera i svih 16 starih priloga. Nova dopuna `DRNAS_Dopuna_6_36R_RECHARGE_CLOSURE10.pdf` SHA256 ebdf2713aa865d0210e2b8025ca9b27667687dae4cc8d171fbdebd6516407584, tri stranice vizualno pregledane. Lokalni `DRNAS_RECHARGE_CLOSURE10_6_36R_reprodukcija.zip` SHA256 51a9b5763558166e408643d27dd28d5a847f32a76d1a09bf7867008d484134dd, 10 SHA i CRC. Binarni upload nije izvršen. Izvorni 2.6 nije mijenjan. LOCAL-POWER18 aktivan pri provjeri, bez duplikata.


### 15.12.2026. · 6.37R RECHARGE-CLOSURE10 — participacijski volumen i rekordna cijena
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Egzaktni amplitudni rez četvrtog momenta, uvjetna donja cijena rekordnog bloka iz V=E²/Q i potpisana logaritamska bilanca. Nova alternativna dovoljna obveza: pozitivna relativna gustoća rekordnih razina s (1+r)V²Y/E⁴≥A. Global R³ OPEN; ne tvrdi se bibliografska novost. 40.000 racionalnih kontrola, 4 autentificirana LOCAL18 i 2 VOLUME19 ZIP-a, 12 lokalnih bilanci i 194 volumenska čvora; bez nove DNS, bez novog kontinuumskog RAW08 certifikata. Lokalni kumulativni PDF `DRNAS_Cjelovita_teorija_6_37R_2026-12-15.pdf`: 1348 str., 513 oznaka, 18 priloga, SHA256 93c4990fa22535907b5cfcaccb83764182af9e2d5615e7d3e688a7cb56b1af1c; roditelj 6.36R SHA256 0f01fc1a11a3ddebc7c1890e42a1db894b9ff3a7a2e0c18bef04666e7f8967b7. Očuvano svih 1345 prethodnih tekstova stranica, 5 rastera, 512 oznaka i 17 priloga. Nova trostranična dopuna `DRNAS_Dopuna_6_37R_RECHARGE_CLOSURE10.pdf` SHA256 27ec59f308b184213ceaa08a9ffbb32bdebc0a4a29491e7fda5ff686b816b7f0; tri stranice vizualno pregledane. Lokalni `DRNAS_RECHARGE_CLOSURE10_6_37R_reprodukcija.zip` SHA256 fd1796007105403c7a7c9b1d84c2c239db79a505431ed4e40b5b246fa8b76838, CRC + 11 SHA. Binarni upload nije izvršen. Izvorni 2.6 nije mijenjan. LOCAL18 4/4 SUCCESS, VOLUME19 2/4 SUCCESS, PRESSURE20 četiri aktivna pri provjeri. Ne duplicirati. Izvorni commit 6ab5650542ef7d412ab27e5efdc7e7d1a6561cac.


### 15.12.2026. · 6.38R RECHARGE-CLOSURE10 — potpisani rekordni pritisak i negativna kontrola
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Egzaktna Jensen/Fubini kompozicija 6.37R, uvjetna blokovska ograda, egzaktna neplanarna periodička negativna kontrola monotonog V. Globalni R³ OPEN. Šest novih SHA/CRC verificiranih CI arhiva, 774 čvora, 4 dosegnuta interpolirana bloka, 14 nedosegnutih, 0 kontinuumskih certifikata. Nema nove DNS ili RAW08 prozora. Lokalni PDF `DRNAS_Cjelovita_teorija_6_38R_2026-12-15.pdf`, 1351 str., 514 oznaka, 19 priloga, SHA256 9fd90ac81a5521c003c43fa9a188c731f676eda3bfc8253486076e36d3db228e; roditelj SHA256 93c4990fa22535907b5cfcaccb83764182af9e2d5615e7d3e688a7cb56b1af1c; očuvano svih 1348 prethodnih tekstova stranica, 5 usporednih rastera, 513 oznaka i 18 priloga. Nova dopuna `DRNAS_Dopuna_6_38R_RECHARGE_CLOSURE10.pdf` SHA256 a762b6eb5ba2999c0d8fbcf903334affdfdd511d9a6aacc3e716e6638b8b34f4, tri stranice vizualno pregledane. Lokalni `DRNAS_RECHARGE_CLOSURE10_6_38R_reprodukcija.zip` SHA256 bc3736bf3b13e5dfd48ffd1436bb571a9bd88b2b4820f29a71891ff1f74862c2, CRC + 11 SHA. Binarni upload nije izvršen. Izvorni 2.6 nije mijenjan. Izvorni commit 2dc1ec93f796b9de0c6da7f276b0750e6150a109.


### 15.12.2026. · 6.39R RECHARGE-CLOSURE10 — egzaktna negativna kontrola na fizičkom R³
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Gaussova lokalizacija vektorskog potencijala, konvergencija R³ gradijenta tlaka uključujući nulti periodički mod. Univerzalna monotonost V i nerast Q odbačeni i za Schwartz solenoidalne podatke, bez tvrdnje o singularnosti. 7 trenutnih FFT kvadratura, 18 završenih CI logova / 21 predznačni sažetak; bez novih kontinuumskih certifikata ili RAW08 prozora. Lokalni PDF `DRNAS_Cjelovita_teorija_6_39R_2026-12-15.pdf`, 1354 str., 515 oznaka, 20 priloga, SHA256 4a84548945f05e290f8c0a2d8a21bc3751145106913f51ba05abd5b18c225156; roditelj SHA256 9fd90ac81a5521c003c43fa9a188c731f676eda3bfc8253486076e36d3db228e. Očuvano svih 1351 prethodnih tekstova stranica, 5 usporednih rastera i svih 19 starih priloga. Nova dopuna `DRNAS_Dopuna_6_39R_RECHARGE_CLOSURE10.pdf` SHA256 0155945217cf7362d83ef9ad70634a55b3d2c4201e31418e44cab80bdaceeff1, tri stranice vizualno pregledane. Lokalni `DRNAS_RECHARGE_CLOSURE10_6_39R_reprodukcija.zip` SHA256 76139aff278d28a717dce6b8f2c10c20242f09be75c3f10d5c0700e44a225c53, CRC + 6 SHA. Binarni upload nije izvršen. Izvorni 2.6 nije mijenjan. Izvorni commit 203306f452cbc8c03c21002e20f2b381b1b6902f. Global R³ OPEN; prioritet povijesna blokovska ograda, ne monotona ekspanzija.


### 15.12.2026. · 6.40R RECHARGE-CLOSURE10 — potpisani visokofrekvencijski log-Q rad
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Egzaktna jednostrana redukcija volumenskog kriterija na visoki amplitudno odrezani posmični rad uz preostalu viskoznost. 12 trenutnih T³ kvadratura, 3 autentificirana CI ZIP-a, 1156 čvorova, 8 dosegnutih interpoliranih blokova i 4 nedosegnuta, bez kontinuumskih certifikata. Lokalni PDF `DRNAS_Cjelovita_teorija_6_40R_2026-12-15.pdf`, 1357 str., 516 oznaka, 21 prilog, SHA256 3d968bb7e98c429b735eb444beb633fd15a5251f4fcede4bb5ce03ce79386e6c; roditelj SHA256 4a84548945f05e290f8c0a2d8a21bc3751145106913f51ba05abd5b18c225156. Očuvano svih 1354 prethodnih tekstova stranica, 5 usporednih rastera i svih 20 starih priloga. Nova dopuna `DRNAS_Dopuna_6_40R_RECHARGE_CLOSURE10.pdf` SHA256 89b68ba4be7d6205e66c3f2ac297d1ae2b19b7fd0c67130d9464872ef5cf1956, tri stranice vizualno pregledane. Lokalni `DRNAS_RECHARGE_CLOSURE10_6_40R_reprodukcija.zip` SHA256 adae04c39c9f3319dfe1d430ed686ed78b2480427a72298c6758b961eea4cdc0, CRC i 9 SHA. Binarni upload nije izvršen. Izvorni 2.6 nije mijenjan. Izvorni commit 66fb501a594af13579c228165de94cc2c67b917c. Global R³ OPEN; prioritet potpisana povijesna blokovska ograda, ne trenutni predznak.


### 16.12.2026. · 6.41R RECHARGE-CLOSURE10 — potpisani kvadrat visokog tlačnog rada
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Visoki longitudinalni i Lerayjev rad ekvivalentni su za blokovski kriterij do konačne aditivne razlike niskih modova. Ponderirani normalni tlak i egzaktni kvadrat zadržavaju potpisane gubitke; nema dokaza univerzalne vremenske ograde. 12 trenutnih T³ kvadratura, 40.000 racionalnih provjera; EPSILON27 autentificirani ZIP, 90 grana i 22266 čvorova, 16 privremenih porasta Q, 0 završnih, bez kontinuumskih certifikata. Lokalni PDF `DRNAS_Cjelovita_teorija_6_41R_2026-12-16.pdf`, 1360 str., 517 oznaka, 22 priloga, SHA256 4d1395ae033e174a5e54334f213b12e88bb5488574c0f406f895ae51c03c1d08; roditelj SHA256 3d968bb7e98c429b735eb444beb633fd15a5251f4fcede4bb5ce03ce79386e6c. Očuvano svih 1357 prethodnih tekstova stranica, pet usporednih rastera, sve stare oznake i 21 prilog. Nova dopuna `DRNAS_Dopuna_6_41R_RECHARGE_CLOSURE10.pdf` SHA256 dcc898989eac0746d7c2a2e47c68fb5b65dc4e2361ebeaa15a30cbeadad26994, tri stranice vizualno pregledane. Lokalni `DRNAS_RECHARGE_CLOSURE10_6_41R_reprodukcija.zip` SHA256 f65d44726315ab06185b51cc6f25204c04dbe6046c84a5878e3a17311f456b80, CRC i 8 SHA. Binarni upload nije izvršen. Izvorni 2.6 nije mijenjan. Izvorni commit d1389b01e8a6ca7eca5d331d2e2a59411a5d5ead. Global R³ OPEN; isti P0, ne nova kampanja.


### 16.12.2026. · 6.42R RECHARGE-CLOSURE10 — paketno centriranje visokog rada
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Egzaktni ugniježđeni fit po energiji i povezanoj komponenti: jednako smanjenje bruto kapaciteta i kvadratnog gubitka, neto rad isti. 30.000 egzaktnih algebarskih provjera, 4 trenutne T³ kvadrature; EVENT26 dva autentificirana ZIP-a, 578 čvorova, 4 dosegnuta/2 nedosegnuta bloka, bez kontinuumskih certifikata. Lokalni PDF `DRNAS_Cjelovita_teorija_6_42R_2026-12-16.pdf`, 1363 str., 518 oznaka, 23 priloga, SHA256 36c6dd237962738356636a35db3cc6bc94bd647f42f2cdcd477f582812272c9e; roditelj SHA256 4d1395ae033e174a5e54334f213b12e88bb5488574c0f406f895ae51c03c1d08. Očuvano svih 1360 prethodnih tekstova stranica, pet usporednih rastera, sve stare oznake i 22 priloga. Lokalna dopuna `DRNAS_Dopuna_6_42R_RECHARGE_CLOSURE10.pdf` SHA256 c2dd472f2b1e10b8217f4ac4d8b4cf41ff503f07d10efcb261d1299e29ad585c, tri stranice vizualno pregledane. Lokalni `DRNAS_RECHARGE_CLOSURE10_6_42R_reprodukcija.zip` SHA256 83e0f6e35bc533e38c85ea45caa64404d42feb7308189205c9652d848e9068fe, CRC i 13 SHA. Binarni upload nije izvršen; lokalni paket s kodom, izvornim ZIP-ovima, JSON rezultatima i manifestom. Izvorni 2.6 nije mijenjan. Polazište 6c1dadb0810de26dbb0d77233d8b9c1cc6c68df5. Global R³ OPEN, isti P0.


### 16.12.2026. · 6.43R RECHARGE-CLOSURE10 — dvostruki rez i potpisani energetski saldo
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). R_a=Q_a+Q0+2aE≥Q+Q0, uniformni spori budžet za sve fiksne a uz eksplicitan logaritamski trošak. Dovoljni vremenski kriterij ostaje otvoren. 24000 egzaktnih grupa provjera, 65 trenutnih T³ panela uz znatan indikatorni kvadraturni defekt; tri autentificirana GEOMETRIC23 ZIP-a, 1156 čvorova, 4 prva udvostručenja, 4 druga nedosegnuta, bez kontinuumskih certifikata. Lokalni PDF `DRNAS_Cjelovita_teorija_6_43R_2026-12-16.pdf` 1366 str., 519 oznaka, 24 priloga SHA256 796f9eb34e2cb3d741bf716486681a2807d2f48756f20d06de3f85d610c4553e, roditelj 36c6dd237962738356636a35db3cc6bc94bd647f42f2cdcd477f582812272c9e; 1363 prethodna teksta, 5 rastera, 518 prethodnih oznaka i 23 priloga potvrđeni. Dopuna `DRNAS_Dopuna_6_43R_RECHARGE_CLOSURE10.pdf` SHA 62515ad3e9eeec4fd308c02b36360f1b4ec1770a14d199f4a12cf82709defc9c, tri vizualno pregledane stranice; ZIP `DRNAS_RECHARGE_CLOSURE10_6_43R_reprodukcija.zip` SHA de454e207b7d661db1c359dc190f3a14211468ef807fe94b9ee456c4a53bef6b, CRC i 13 SHA. Binarni upload nije izvršen; izvorni 2.6 nije mijenjan. Polazište caef79d3b6e30e1036340f7515726f23dddbd515. Global R³ OPEN.


### 16.12.2026. · 6.44R RECHARGE-CLOSURE10 — implicitni testni prag
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Q_a=aE daje Q/3≤Q_a≤Q i aktivni volumen≤3V_eff. Egzaktna eliminacija a′, ali slabija ponderirana viskoznost; dovoljan blokovski kriterij otvoren. 30.000 racionalnih provjera; 12 trenutnih T³ panela, indikatorski rezidual 7.21% na 96³. EVENT26 TG128 autentificirani replay, 289 novih čvorova, 0 kontinuumskih certifikata. Lokalni PDF `DRNAS_Cjelovita_teorija_6_44R_2026-12-16.pdf` 1369 str., 520 oznaka, 25 priloga, SHA256 3342904e6400d1527cb497544256e93321b6d9308c84a5609dbd98f554357bd8; roditelj SHA 796f9eb34e2cb3d741bf716486681a2807d2f48756f20d06de3f85d610c4553e; svih 1366 tekstova, 5 rastera, sve stare oznake i 24 priloga provjereno; dopuna `DRNAS_Dopuna_6_44R_RECHARGE_CLOSURE10.pdf` SHA e1a2b2d306e74a96df09b7e17a2df7d0ed5dfa1bcf38e6c5a2f787aa246401b4; ZIP `DRNAS_RECHARGE_CLOSURE10_6_44R_reprodukcija.zip` SHA f939b9753f82f2af45de1135390f94b79bf8a380463f27bba19281eb2b8f3a1f, CRC i 14 SHA. Binarni upload nije izvršen; 2.6 očuvan. Polazište 4c969f828e0705bbe9305d323ec9e285376fba62. Global R³ OPEN.


### 16.12.2026. · 6.45R RECHARGE-CLOSURE10 — spori rad bez fiksne apsorpcije
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Egzaktna dvostrana procjena sporih radova, terminalno o(sqrt(Dg)) ako Dg divergirа; nije O(1) općenito. 20.000 racionalnih provjera i 867 ponovno korištenih EVENT26 čvorova, 6 dosegnutih/3 nedosegnuta bloka. 0 kontinuumskih certifikata. Lokalni PDF `DRNAS_Cjelovita_teorija_6_45R_2026-12-16.pdf` 1372 str., 521 oznaka, 26 priloga SHA256 80ac695dadbc5c8e177a67e88c5f5586ccd83d9a581058f4ad60573a41eb1afc, roditelj 3342904e6400d1527cb497544256e93321b6d9308c84a5609dbd98f554357bd8; 1369 prethodnih tekstova, 5 rastera, sve stare oznake i 25 priloga potvrđeni; dopuna `DRNAS_Dopuna_6_45R_RECHARGE_CLOSURE10.pdf` SHA 0763baad099ffb96d0b1c06644abc90a2c317e632a3ee18da49b8a3d01940362; ZIP `DRNAS_RECHARGE_CLOSURE10_6_45R_reprodukcija.zip` SHA d13c3ed848b47c9a1575b80adee3afc23dae24d03e17eac762e77e7a74b0ea90, CRC i 10 SHA. Binarni upload nije izvršen. Izvorni 2.6 očuvan. Global R³ OPEN.


### 16.12.2026. · 6.46R RECHARGE-CLOSURE10 — maskirani kontakt i Galerkinova bilanca
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Egzaktno: maskirani kontakt je negativni komplementarni rad, ne nestaje nužno paddingom; dvije ekvivalentne Galerkinove bilance uz odvojene projekcijske korekcije. Racionalni protuprimjer +8/−8, FFT 16³; 578 novih SLOW-HIGH32 skalarnih čvorova, 1734 bridge provjere, max 2.493e−14; 0 kontinuumskih certifikata. Lokalni PDF DRNAS_Cjelovita_teorija_6_46R_2026-12-16.pdf, 1375 str., 522 oznake, 27 priloga, SHA256 2e0a1ba0ad63c40a1119f34fa30fd0018e24b19458761d18e85d862846846cde, roditelj 80ac695dadbc5c8e177a67e88c5f5586ccd83d9a581058f4ad60573a41eb1afc; 1372 prethodna teksta, 5 rastera i 26 starih priloga očuvano. Dopuna DRNAS_Dopuna_6_46R_RECHARGE_CLOSURE10.pdf SHA256 82b26dd04172dea52b082119cd2a825e129c558ccb31a07badb2c9a417b514fa, 3 stranice vizualno pregledane; ZIP DRNAS_RECHARGE_CLOSURE10_6_46R_reprodukcija.zip SHA256 831022f9edf21ad58d888d9ce48dee8d6616814e4e42af34bafc255875db2936, CRC i 7 SHA provjereni. Binarni prijenos nije izvršen. Izvorni 2.6 nije mijenjan. Global R³ OPEN.


### 16.12.2026. · 6.47R RECHARGE-CLOSURE10 — odrezano naprezanje i projekcijska korekcija
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Lokalni DRNAS_Cjelovita_teorija_6_47R_2026-12-16.pdf, 1378 str., 523 oznake, 28 priloga, SHA256 331bd254a8600b95136fc8e9d2d447597945b7e4e6623ee314c46ae98c3065a4, roditelj 2e0a1ba0ad63c40a1119f34fa30fd0018e24b19458761d18e85d862846846cde; 1375 prethodnih tekstova, 5 rastera i 27 starih priloga očuvano. Dopuna DRNAS_Dopuna_6_47R_RECHARGE_CLOSURE10.pdf SHA256 4d4df8003def558cfd6f47ce0b0a07f3f8af7ebde6aa3d0dd7e577df0a228909; 3 stranice vizualno pregledane; ZIP DRNAS_RECHARGE_CLOSURE10_6_47R_reprodukcija.zip SHA256 0f0b70b2f82d3356d2f377426caa4906fe8637c721cd2dfa9b2404a53438d84a, CRC i 7 SHA provjereni. Binarni prijenos nije izvršen. Izvorni 2.6 nije mijenjan. Global R³ OPEN.


### 16.12.2026. · 6.48R RECHARGE-CLOSURE10 — Fourierova ograda kvadrature
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Lokalni DRNAS_Cjelovita_teorija_6_48R_2026-12-16.pdf, 1381 str., 524 oznake, 29 priloga, SHA256 e0d8fac32971cc91d8aecf470e0bc117a2bb1657be505f4819ef48764de7ce72, roditelj 331bd254a8600b95136fc8e9d2d447597945b7e4e6623ee314c46ae98c3065a4; 1378 prethodnih tekstova, 3 rastera, sve stare oznake i 28 priloga očuvano. Dopuna DRNAS_Dopuna_6_48R_RECHARGE_CLOSURE10.pdf SHA256 7e81ebe829a27e20a4676319a95c652d9b0ef78541299fb9dbdd746ac282d98e, 3 stranice vizualno pregledane; ZIP DRNAS_RECHARGE_CLOSURE10_6_48R_reprodukcija.zip SHA256 85df535bec22255f0d082a7faedc625034f4c1c487ddb7d52fa64d967b1ad3a5, CRC i 11 SHA provjereni. Binarni prijenos nije izvršen. Izvorni 2.6 nije mijenjan. Globalni neforsirani R³ OPEN.


## 6.49R — 16.12.2026.
Lokalna kumulativna teorija DRNAS_Cjelovita_teorija_6_49R_2026-12-16.pdf, 1383 str., 525 oznaka, 30 priloga, SHA256 f56048a70bb2609ea58a90780ece3bc9497cc97cea1a2091dc6f7a1311998c44. Roditelj 6.48R SHA256 e0d8fac32971cc91d8aecf470e0bc117a2bb1657be505f4819ef48764de7ce72; očuvane oznake, imena priloga i 6 uzorkovanih tekstova prethodnih stranica. Dopuna DRNAS_Dopuna_6_49R_RECHARGE_CLOSURE10.pdf, 2 str. vizualno pregledane, SHA256 2759f47c50ee2fa1414be58f0d5acc4ead58f68aaa04934220e0562d1cc99cdb. ZIP DRNAS_RECHARGE_CLOSURE10_6_49R_reprodukcija.zip SHA256 71446e0e8def0b0065eea899305da5b753314d6db29b915c4d82a898cde4d948, CRC provjeren; skripte i JSON, izvorni veliki arhiv nije dupliciran. Binarni prijenos nije izvršen. Izvorni 2.6 nije mijenjan. R³ OPEN.

## 6.50R — 16.12.2026. · lokalizacija trajanja po gustoći
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json). Egzaktno: udaljeni tlak na kritičnom rasponu gustoće može se apsorbirati pri fiksnom višekratniku skale, a bliski potpisani izvor ostaje otvoren. 10001 racionalnih provjera, 12 statičkih R³ kvadratura (max razlika 2.29947e−11), 30 prethodnih T³ panela ponovo provjereno, poduzorkovanje ISTE hold72 putanje, bez kontinuumskih certifikata. Lokalni PDF DRNAS_Cjelovita_teorija_6_50R_2026-12-16.pdf, 1386 str., 526 oznaka, 31 priloga, SHA256 93443493b1e17db1936b5ef5526c73f474ccadb8aaa3da06382b7e636464d892, roditelj f56048a70bb2609ea58a90780ece3bc9497cc97cea1a2091dc6f7a1311998c44; 6 uzorkovanih prethodnih tekstova, očuvanje imena prethodnih priloga i broja oznaka, 3 nove stranice vizualno pregledane. Dopuna DRNAS_Dopuna_6_50R_RECHARGE_CLOSURE10.pdf SHA256 425e97e8d60f9681be48bd02213564e41741b1f69a05a92bcf8b575c16e28336; ZIP DRNAS_RECHARGE_CLOSURE10_6_50R_reprodukcija.zip SHA256 dda9152c537bbb264234a511f3cd4e0dd4d3bda586b8156ee7549710345d6629, CRC provjeren. Binarni prijenos nije izvršen. Izvorni 2.6 nije mijenjan. R³ OPEN.


## 6.51R — 16.12.2026. · kritična potpisana doza bez fiksno sporih trijada
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json#shell_flux_651R). Usklađeno s paralelnim 8103435 (jači mean-shift liminf kriterij), novi e16dd83 eliminira sve interakcije s barem jednim fiksno sporim faktorom iz normaliziranog L¹ vremenskog potpisanog budžeta. Preostaje univerzalni high-only potpisani liminf, R³ OPEN. Neovisni replay dva puna N16 smoke stanja, 32/48 padded, 64 split provjere, max 1.61072e−17; stvarni endpoint ΔE=.002742324066 (T³ sredine), dvotočkasti globalni rezidual 6.11070e−7. PR433 izlazni ZIP 60/72 ponovno verificiran, max sum defekt 4.16334e−17; PR otvoren, ne spajati konflikt. Nema nove DNS ili kontinuumskih certifikata. Lokalni nasljednik DRNAS_Cjelovita_teorija_6_51R_2026-12-16.pdf, 1391 str., 527 oznaka, 32 priloga, SHA256 a3b3ccea2a0a8aa68f028eb24c0ca808b6b8b3eb983b6dc9f913f83d6d2fa945, roditelj 6.50R 93443493b1e17db1936b5ef5526c73f474ccadb8aaa3da06382b7e636464d892. Svih 1386 roditeljskih tekstova i 31 embedded digest provjereno, sve stare oznake očuvane; 5 novih stranica renderirano i pregledano. Dopuna DRNAS_Dopuna_6_51R_RECHARGE_CLOSURE10.pdf SHA256 f0cb45bb6258773c861c93ec35afe4c844e5a46e2188696019985b4ea069851c. ZIP DRNAS_RECHARGE_CLOSURE10_6_51R_reprodukcija.zip SHA256 14b0c09947f693790e7a43e5119b5cd290a7c40d83aae41912b184dd20312499, CRC provjeren; sadrži skripte, JSON i tri originalna mala ZIP-a. Binarni prijenos nije izvršen, original 2.6 nije mijenjan. Globalna regularnost R³ OPEN.


## 6.52R — 16.12.2026. · srednja svojstvena vrijednost i rekordni budžet
[Kanonski izvod](findings/HARMONIC-COST07.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [kontrolna točka](evidence/HARMONIC-COST07/closure10_checkpoint.json#strain_record_652R). Poznati Betchov identitet, energijski integrabilni odrez β i kritična apsorpcija; dovoljni uvjet R̄_r≤Cr na neograničenom nizu rekordnih blokova ostaje otvoren. 8 stvarnih spremljenih stanja TG64/96, 24 clipping panela, Betchov max 1.4552e−11, max Y′ 1.4552e−11, 2 endpoint RAW08 prijelaza iste putanje, 30 unutarnjih intervala necertificirano, temporalni rezidual .66113 na 96³. Nema nove DNS. Lokalni nasljednik DRNAS_Cjelovita_teorija_6_52R_2026-12-16.pdf, 1396 str., 528 oznaka, 34 priloga, SHA256 b896ad9497be5d312c803fa311b33282feb2d7e5521303a3259164e59287eeaf, roditelj 6.51R a3b3ccea2a0a8aa68f028eb24c0ca808b6b8b3eb983b6dc9f913f83d6d2fa945; 1391 roditeljski tekst, 32 embedded digest i stare oznake očuvani, 5 novih stranica vizualno pregledano. Dopuna DRNAS_Dopuna_6_52R_RECHARGE_CLOSURE10.pdf, SHA256 fae1f27973038842cf8e17debbdb18bd8377d41c4cf807243e6eee8127f4d5d4. ZIP DRNAS_RECHARGE_CLOSURE10_6_52R_reprodukcija.zip, SHA256 545b89e8d756e0f2a16d64d2d385a7aade7fafabe3125b9044bb106766853842, CRC i 10 SHA provjereni; kod, JSON, izvod, input ZIP-ovi. Binarni prijenos nije izvršen. Izvorni 2.6 nije mijenjan. Paralelni koridor 092d28b sačuvan u mainu, u PDF-u sažet ne cijeli tekst. R³ OPEN.


## 3.33 — 17.12.2026. · terminalni potpisani dotok (lokalna kumulativna grana)
[Kanonski izvod 41, §7](findings/DRNAS-YOYO-RAW08-CRITICAL-DISSIPATION41.md) · [globalna mapa](GLOBAL_SYNTHESIS.json#) · [izvod commit 7811e40](https://github.com/Frane12/DRNAS-GENESIS/commit/7811e40f48fcbd4cc8ed30be871a3ef2052c8bb4). Terminalni potpisani dotok + početna zaliha = završna zaliha + stvarna ponderirana disipacija. Uvjetni R3 nastavak pri limsup doze <2 delta*/gamma na frekvencijskom nizu ograničenog omjera gamma; univerzalna mala doza nije dokazana. Ponovna integracija 4 arhivske T3 putanje, 8 uzorkovanih prijelaza i 9823 diskretna RAW08 para čvorova K=4; max F rezidual 4.2743e-6, max globalni 2.6249e-6, max repni 2.0319e-5, max normalizirani memorijski 4.0211e-5; 1 arhivska T_ij matrica, antisimetrija 5.638e-18. Bez nove DNS i bez R3 intervalnog certifikata. Starih 18 prozora nije ovdje provjereno; nema broja univerzalnih kršenja.
Lokalni nasljednik DRNAS_Kumulativna_obnova_rev3_33.pdf, 72 str., SHA256 9e1ede06344d56bde432436a8189ec32fb743928368c77c48704c311acbbf8a2; roditelj rev3.32 SHA256 e3848fc3ab61e0e2ccc9b4a7a7d4bd811fbb87c9ecdd9c2f89626ad5b08724db. Svih 69 prethodnih tekstova identično; 3 nove stranice renderirane i vizualno pregledane. Lokalni ZIP DRNAS_rev3_33_reprodukcija.zip SHA256 11d5e32da64cea48190ae32bf0a37e40d1442be4bd41d153cfc880229ff34f30; CRC i 9 SHA provjereni, sadrži 2 izvorišna ZIP-a bez izmjena, Python, JSON, LaTeX i dopunu. Binarni prijenos nije izvršen. Ovo je nasljednik lokalne grane 3.32, ne zamjena za nedostupni puni 6.52R; original 2.6 nije mijenjan. R3 OPEN.

## 3.34 — 17.12.2026. · mješovita helična rezerva i radijalni raspon
[Kanonski izvod](findings/DRNAS-YOYO-MIXED-HELICITY-RADIAL-SPAN-ARCHIVE.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [commit cc612f8](https://github.com/Frane12/DRNAS-GENESIS/commit/cc612f8d05754312af564a495d51bd7f579cf522). Egzaktna mješovita ograda, uvjetna zajednička apsorpcija jednom rezervom i egzaktno teleskopiranje potpisanog rada po rasponima. 4 korelirana arhivska N40 T3 stanja, 24 filter panela, 172 unutarnja pojasa, 8 panela raspona; max rezidual 8.674e-19. Međuljuskovni neto udio 97.6589–99.8726%; nema novih DNS ni integralne R3 certifikacije. Starih 18 prozora neprovjereno. Lokalni nasljednik DRNAS_Kumulativna_obnova_rev3_34.pdf, 75 str., SHA256 fd71d3b50b34ffbf29ffda6374ce8973eda8e1b33a2b87476fe430e3e0546a96; svih 72 prethodnih tekstova identično, 3 nove stranice renderirane i vizualno pregledane. ZIP DRNAS_rev3_34_reprodukcija.zip SHA256 c970cce09089954f83521981850d383d3343417db4293aa7df8301b726495dab, CRC i 13 SHA provjereni. Binarni prijenos nije izvršen. Lokalna grana, ne potpuna zamjena za nedostupni 6.52R; original 2.6 nije mijenjan. R3 OPEN.

## 3.35 — 17.12.2026. · donorski potpisani rad i adverzarijalna obnova
[Kanonski izvod, §§5–7](findings/DRNAS-YOYO-MIXED-HELICITY-RADIAL-SPAN-ARCHIVE.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [commit 503c3e3](https://github.com/Frane12/DRNAS-GENESIS/commit/503c3e3ac4b480998bb93e01ef23aa28ccd9015c). Egzaktni potpisani donorski identitet za fiksni rez, kumulativni raspon i jedna fizička disjunktna bilanca. Ciljano ponovno izvođenje tri postojeće TG konfiguracije (N32 dt=.025/.0125, N40 dt=.025), 24/47/24 uzorka, te neovisna advektivno-donorska dijagnostika 47 uzoraka. Odsječeni nizak donorski rad 64.66–65.39% punog Gaussova toka, rasponi 2–4 92.30–93.94% samo srednjeg. Najfiniji q=.060742→.264335, ukupni gubitak .03506493, rampni J=.08275957, njegova disipacija .01511582. Tri povezana uzorkovana RAW08 maksimuma prelaze uvjetni prag, ne R3 protuprimjeri. Max identitetski rezidual 5.56e-17, max integrirani rezidual 2.14e-5; prostorna razlika raspona2–4 ~5.89%, starih 18 prozora neprovjereno. Nema globalnog dokaza ni native dispatcha. Paralelni 5a4f97c očuvan. Lokalni nasljednik DRNAS_Kumulativna_obnova_rev3_35.pdf, 78 str., SHA256 6f8d3e39e2fb7d4e4933ca61e0fe04e3bba9bde22f9170a4eec314241be0fae3; roditelj 3.34 fd71d3b50b34ffbf29ffda6374ce8973eda8e1b33a2b87476fe430e3e0546a96, svih 75 tekstova i .5x rendera identično, 3 nove stranice vizualno pregledane. ZIP DRNAS_rev3_35_reprodukcija.zip SHA256 3cc4eb26685bf62fdc2698c560c3973405d098b2cdd46071dcef66687d4a96f3, CRC i 15 SHA stavki provjereno; izvorni rev3.31 ZIP, 3 skripta audita, graf, LaTeX i JSON. Binarni prijenos nije potvrđen. Oba izvorna 2.6 locirana i str.1–3 pregledane, nisu mijenjana; lokalna grana nije potpuni nasljednik 6.52R. R3 OPEN.

## 3.36 — 17.12.2026. · donor i advektivni posrednik
[Kanonski izvod, §8](findings/DRNAS-YOYO-MIXED-HELICITY-RADIAL-SPAN-ARCHIVE.md) · [globalna mapa](GLOBAL_SYNTHESIS.json#) · [commit 622bc99](https://github.com/Frane12/DRNAS-GENESIS/commit/622bc99f73aceb7442d0c563a10417331702cceb). Egzaktni nulti nefiltrirani rad čiste niske advekcije na visokom polju, potpisani Gaussov inkrementni identitet i ograda min(5AF_c,2.5AY_c/K²,2.5AQ_c/Q²); uvjetna viskozna apsorpcija, bez dvostrukog trošenja. Egzaktni 2D3C T3 protuprimjer donorskome kriteriju i lokalizacija na R3 opovrgavaju ogradu |Pi_cross|≤C|D| uniformnu po podacima čak uz fiksnu početnu energiju, ne opovrgavaju fiksno-podatkovnu asimptotiku. 54 statička kontrolna panela, max formula/inkrementni reziduali 5.243e-15/5.261e-15; 24 panela 4 stara N40 stanja, max split 3.470e-18. Nova DNS nije izvedena; paralelna 3.35 vremenska reprodukcija ponovno integrirana, ne dvostruko računata. Integral samog M na teškom RAW08 prijelazu još nije izmjeren. Starih 18 prozora neprovjereno. Lokalni nasljednik DRNAS_Kumulativna_obnova_rev3_36.pdf, 81 str., SHA256 79b05f3fe97fd019854e79f932aad567808d020e8c99ba20270f3281b39a00d6; roditelj 3.35 6f8d3e39e2fb7d4e4933ca61e0fe04e3bba9bde22f9170a4eec314241be0fae3, svih 78 tekstova i .5x rendera identični, 3 nove stranice renderirane i vizualno pregledane; dopuna DRNAS_YOYO_donor_i_posrednik_dopuna.pdf SHA256 5376d2cbd4c53c13f387957667615613a8092a930f76530a054de0baf6407179. ZIP DRNAS_YOYO_donor_i_posrednik_reprodukcija.zip SHA256 340a0cf8d2fb966aacf90e3dad6ee5ffe7bed8f6e5c6babbcf565f104db1b4e8, CRC i 11 SHA stavki verificirani, kod/JSON/TeX/PDF/4 NPZ. Binarni prijenos nije potvrđen. Original 2.6 nije mijenjan; lokalna grana nije potpuni nasljednik 6.52R. R3 OPEN.

## 3.37 — 17.12.2026. · sumabilni sat udaljene deformacije
[Kanonski izvod, §9](findings/DRNAS-YOYO-MIXED-HELICITY-RADIAL-SPAN-ARCHIVE.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [commit f513699](https://github.com/Frane12/DRNAS-GENESIS/commit/f513699ac6bd8083a64d959658e141046e3e0475). Egzaktno R3: Q_n^3=K0 K_n², sum int A_Qn²/(nu K_n²)≤K0 E0/(15 pi² nu²), sumabilni normalizirani sat i pozitivni višak iznad dovoljnog praga deformacije. Uvjetni ponderirani potpisani ostatak R_K; ne tvrdi se univerzalno mala doza. 16 koreliranih statičkih panela na 4 arhivska N40 T3 stanja; max nefiltrirani rad 1.5543e-18, stvarni |M|/(nu D_c) .02445–.05013, dovoljan normni prag 0/16, stvarna uzorkovana apsorpcija pri eta=.5 16/16. 80 aritmetičkih nizova i 64-točkasta kutna kvadratura. Nema nove DNS ni native dispatcha; 18 starih prozora neprovjereno. Lokalni nasljednik DRNAS_Kumulativna_obnova_rev3_37.pdf, 84 str., SHA256 355b73fdac63f4482ea45c6dacaaa9f3268075e0aa6837150cbcfa4fab749a11; svih 84 tekstova i .5x rendera podudaraju se s roditeljem (81) i dopunom (3); stare oznake i 1 privitak sačuvani. Dopuna clock37.pdf SHA256 67983a10c6276b4322791619568212a72f060bfbf83cd527e335185c1bc8e057, 3 stranice vizualno pregledane. ZIP DRNAS_YOYO_sat_deformacije_rev3_37_reprodukcija.zip SHA256 0a62ceacf680b1e7e6abccee00f04bfd7d827034e08592226f26480ad6921156, CRC i 10 SHA provjereni. **Provenance napomena:** dostupni lokalni 3.36 roditelj ima SHA256 1c3c46b949f6ca3d101d4755206550a184f1e936173eb71a2debd723bd18f80e, različit od ranije registriranog 79b05f3fe97fd019854e79f932aad567808d020e8c99ba20270f3281b39a00d6. Uzrok binarne razlike nije utvrđen. Svih 81 stranica roditelja provjereno je tekstom i renderom prema 78 stranica 3.35 (potvrđeni hash 6f8d3e39e2fb7d4e4933ca61e0fe04e3bba9bde22f9170a4eec314241be0fae3) i 3 stranice dopune (potvrđeni hash 5376d2cbd4c53c13f387957667615613a8092a930f76530a054de0baf6407179). Raniji zapis nije prepisan. Binarni prijenos nije potvrđen. Original 2.6 nije mijenjan; lokalna grana nije potpuni nasljednik 6.52R. R3 OPEN.

## 3.38 — 17.12.2026. · optimalno geometrijsko sprezanje susjednih ljuski
[Kanonski izvod, §10](findings/DRNAS-YOYO-MIXED-HELICITY-RADIAL-SPAN-ARCHIVE.md) · [globalna mapa](GLOBAL_SYNTHESIS.json) · [commit 2d80bf4](https://github.com/Frane12/DRNAS-GENESIS/commit/2d80bf49ed6f4edef68320ca5acc707bc5f33c17). Egzaktni dual M=F sqrt(Y_j) G cos(phi), oštra norma funkcionala uz fiksni visoki dio, jednaki radijusi poništavaju Gaussovu razliku; uvjetni sumabilni sat svih nižih ljuski ako C_T<∞. Uniformna točkasta pretpostavka iz E0,nu,K0 opovrgnuta dilatacijom glatkih podataka fiksne energije; dinamika jedne putanje otvorena. Ciljana lokalna reprodukcija tri povezana TG RAW08 slučaja N32/.0125, N32/.025, N40/.025 jer vremenska puna polja nisu arhivirana; 47/24/24 uzorka, K4/8, 12 statičkih panela na četiri ranija N40 stanja, ukupno 202 panela/499 ljuski. Najbliži doprinos 49.99–61.87% posrednika, posrednik samo 6.85–11.84% ukupnog potpisanog rada visokog pojasa. Prostorna razlika 9.55–40.47%; max identitetski rezidual 6.94e-18, integralni 3.24e-5; T3 bez R3 certifikacije. Nema native dispatcha; 18 starih prozora neprovjereno. Lokalni nasljednik DRNAS_Kumulativna_obnova_rev3_38.pdf, 88 str., SHA256 ef7e62479440dfee22bdeb48b45bdba8abe80ed6b067711b052ebd6f0700c161; roditelj 3.37 SHA256 355b73fdac63f4482ea45c6dacaaa9f3268075e0aa6837150cbcfa4fab749a11 potvrđen, svih 88 stranica tekstom i .5x renderom podudara se s roditeljem i dopunom, tri stare oznake i 1 privitak sačuvani. Dopuna appendix38.pdf SHA256 ea0e4218a45b588d7ba81a5b7009ef5f10d8b62efe6b76ba9be96c42377e1721, 4 nove stranice vizualno pregledane. ZIP DRNAS_rev3_38_geometrijsko_sprezanje_reprodukcija.zip SHA256 b30b3d9f116d2c6d4fe5dae119a58527f5dc12a96f9350329cf6bcb819fb5175, CRC i 18 SHA stavki verificirani. Binarni prijenos nije potvrđen. Original 2.6 nije mijenjan; lokalna grana nije potpuni nasljednik 6.52R. R3 OPEN.
