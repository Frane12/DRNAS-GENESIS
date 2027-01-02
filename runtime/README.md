# DRNAS INTEGRATED 0.46.0

**CORE 0.46.0 · DRNAS NS 2.4** · [Potpisana regeneracija i povrat zone B](../research/navier_stokes/teorija_polja/ns_research/REGENERATION.md) · [Kumulativna ograda Fy](../research/navier_stokes/teorija_polja/ns_research/REGENERATION_PROOF.md) · [Arhiva i grafovi](../research/navier_stokes/teorija_polja/ns_research/replays/0.46.0/). Provjera iz korijena repozitorija pokreće se s `python3 drnas.py --ns-research regeneration-audit --seconds 360 --out provjera`. Prostorna konvergencija REFINE. Globalna regularnost OPEN.

**CORE 0.45.0 · DRNAS NS 2.3** · [Kritična troosna koncentracija](../research/navier_stokes/teorija_polja/ns_research/CONCENTRATION.md) · [Izvodi na ℝ³](../research/navier_stokes/teorija_polja/ns_research/CONCENTRATION_PROOF.md). Provjera arhive pokreće se s `python3 drnas.py --ns-research concentration-audit --seconds 360 --out pokusi`. [Kontrolni zapisi](../research/navier_stokes/teorija_polja/ns_research/replays/0.45.0/) obuhvaćaju mjerenja na torusu. Globalna regularnost OPEN.

**CORE 0.44.0 · DRNAS NS 2.2** · [JOJO i Miller na istim materijalnim čvorovima](../research/navier_stokes/teorija_polja/ns_research/JOJO_MILLER.md). Pokrenite `python3 drnas.py --ns-research jojo-miller --seconds 3600 --out pokusi`. [Rezultati i audit](../research/navier_stokes/teorija_polja/ns_research/replays/0.44.0/) obuhvaćaju 293 čvora. Vrijeme spektralnog rekorda ostaje REFINE.

**CORE 0.43.0 · DRNAS NS 2.1** · [Preuzimanje rasta u istom fluidu](../research/navier_stokes/teorija_polja/ns_research/HANDOVER.md). Profil `python3 drnas.py --ns-research handover --seconds 3600 --out pokusi` prati materijalne zone, tlačni povrat i sve smjerove na istoj evoluciji. [Sirovi podaci i provjere](../research/navier_stokes/teorija_polja/ns_research/replays/0.43.0/README.md).

[Simultaneous Physics Engine](../research/navier_stokes/teorija_polja/ns_research/SIMULTANEOUS.md) u DRNAS NS 2.0 prati puni potpisani saldo iste putanje i JOJO događaje. Za pokretanje iz korijena upotrijebite `python3 drnas.py --ns-research simultaneous --seconds 1800 --out pokusi`.

[Physics-First Discovery 2](../research/navier_stokes/teorija_polja/ns_research/PHYSICS_FIRST_DISCOVERY_2.md) u DRNAS NS 1.3 koristi module u `core/integration/fluid3d`. Uči korekciju uz egzaktni Lerayev odziv i provjerava prijenos na novim obiteljima polja.

[Praćenje 3D polja](../research/navier_stokes/teorija_polja/ns_research/SIMULTANO_3D.md) dio je javnih profila `--ns-research`. Izvorni modul nalazi se u `core/integration/fluid3d`. Upotrebljava se istraživački postupak bez objave dokaznih tvrdnji.

# DRNAS INTEGRATED 0.41.1 — STRUCTURE

Nadogradnja dodaje registrirani GENESIS engine `structure` (PCMAX-inspired affine structure). Detalji u `core/physics/genesis_bundle/DRNAS_GENESIS_0_13/README_0_41_1_STRUCTURE.md`. Prethodne upute 0.41.0 slijede kao povijesni zapis; za 0.41.1 koristite aktualni update paket.

# DRNAS INTEGRATED 0.41.0

Ovo izdanje kumulativno uključuje GENESIS 0.36–0.41 preko prethodne integracije 0.35.0,
uz očuvani CORE, YM1–YM139 registar, NEMESIS i NHC. Ne zamjenjuje CORE solver.

Za korisnikovog programera dodan je `developer_kit`: stvarni JSON adapter, primjeri,
shema, početni prompti i specifikacija razgovorne aplikacije. LLM, chat frontend,
HTTP server i produkcijska izolacija nisu uključeni.

## Instalacija

Raspakirajte oba osnovna ZIP dijela 0.32.0 u istu mapu. Novi kumulativni update 0.41.0
prihvaća čistu 0.32.0 ili raniju integriranu 0.35.0. U mapi updatea pokrenite:

```sh
python3 apply_update.py ../DRNAS_INTEGRATED_0.32.0 --check-only
python3 apply_update.py ../DRNAS_INTEGRATED_0.32.0
```

Naziv mape smije ostati isti. `INTEGRATION_VERSION` nakon nadogradnje pokazuje 0.41.0.
Ne raspakiravati upstream GENESIS update izravno preko integrirane grane: ovaj paket
već spaja sve promjene i čuva specifičnu CORE integraciju u NHC-u.

Iz instalirane mape, nakon pripreme ovisnosti iz requirements.txt:

```sh
python3 verify_installation.py
python3 developer_kit/bridge.py --capabilities
python3 developer_kit/bridge.py --request developer_kit/examples/negative_matrix.json --out chat_runs --seconds 30
python3 developer_kit/test_bridge.py
python3 core/integration/tests_041.py
```

## Stanje i provjere

40 GENESIS ruta, 22 registrirana NHC ulaza uključujući core_native, 196 izvršnih YM
planova. Nove rute: product_gauge, anomaly, spectrum, mass, rg, rg2. PASS vrijedi za
konkretan claim i scope; može potvrditi protuprimjer. UNKNOWN ne znači netočno.
Istraživački izlazi se ne promiču u dokaznu memoriju.

Nove izravne i integracijske provjere svih šest enginea prošle su. Ponovljene su
stara integracija 75/75, prethodna 0.35 kontrola 48/48, nova 0.41 kontrola 48/48,
NHC Deep 436/436, memorija 316/316 i razgovorni JSON bridge 53/53. Dva stvarna dokaza
spremljena verzijom 0.35 ponovno su auditirana na 0.41. Detalji u
`release_evidence/update_041/summary.json` i priloženim zapisima.

Svih 196 YM planova nije ponovno izvođeno: njihov kod i registar nisu mijenjani;
rezultat 196/196 je povijesna provjera izdanja 0.32.0. Nove kontrole nisu neovisni
fizikalni eksperimenti, a testovi bridgea nisu test razumijevanja jezika.

Mnogi izvorni benchmark programi pišu rezultate u mapu izvora. Za njih koristite
radnu kopiju i sačuvajte čistu instalacijsku bazu. `verify_installation.py` uspoređuje
isporučene datoteke, pa nakon ponovnog benchmarka promijenjeni rezultat može javiti
razliku iako kod nije promijenjen. Obični bridge poslovi koriste zasebni --out.

Početna točka za programera: `developer_kit/README.md` i `developer_kit/SPECIFIKACIJA.md`.
Prethodni detaljni inventar ostaje u povijesnim release_evidence izvještajima.
