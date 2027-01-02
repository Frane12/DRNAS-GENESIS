# DRNAS NS 2.4 iz zajedničkog pokretača

**CORE 0.46.0 · DRNAS NS 2.4** · [Potpisana regeneracija i povrat zone B](REGENERATION.md) · [Kumulativna ograda Fy](REGENERATION_PROOF.md) · [Arhiva i grafovi](replays/0.46.0/). Provjera iz korijena repozitorija pokreće se s `python3 drnas.py --ns-research regeneration-audit --seconds 360 --out provjera`. Prostorna konvergencija REFINE. Globalna regularnost OPEN.

**CORE 0.45.0 · DRNAS NS 2.3** · [Kritična troosna koncentracija](CONCENTRATION.md) · [Izvodi na ℝ³](CONCENTRATION_PROOF.md). Provjera arhive pokreće se s `python3 drnas.py --ns-research concentration-audit --seconds 360 --out pokusi`. [Kontrolni zapisi](replays/0.45.0/) obuhvaćaju mjerenja na torusu. Globalna regularnost OPEN.

**CORE 0.44.0 · DRNAS NS 2.2** · [JOJO i Miller na istim materijalnim čvorovima](JOJO_MILLER.md). Pokrenite `python3 drnas.py --ns-research jojo-miller --seconds 3600 --out pokusi`. [Rezultati i audit](replays/0.44.0/) obuhvaćaju 293 čvora. Vrijeme spektralnog rekorda ostaje REFINE.

**CORE 0.43.0 · DRNAS NS 2.1** · [Preuzimanje rasta u istom fluidu](HANDOVER.md). Profil `python3 drnas.py --ns-research handover --seconds 3600 --out pokusi` prati materijalne zone, tlačni povrat i sve smjerove na istoj evoluciji. [Sirovi podaci i provjere](replays/0.43.0/README.md).

**CORE 0.42.0 · DRNAS NS 2.0** · [Simultaneous Physics Engine](SIMULTANEOUS.md). Naredba `python3 drnas.py --ns-research simultaneous --seconds 1800 --out pokusi` povezuje hipotezu, traženje protivnika, puni troosni saldo, JOJO događaje, prognozu i registar. Za sljedeći otvoreni mehanizam dodajte `--ns-next`. [Analitički izvod na ℝ³](SIMULTANEOUS_THEOREM.md) navodi uvjete i granice zaključka.

[Physics-First Discovery 2](PHYSICS_FIRST_DISCOVERY_2.md) pokreće se s `python3 drnas.py --ns-research discovery --seconds 1800 --out pokusi`. Radi na T³ s fizičkim gradijentima, čuva zaseban skup cijelih obitelji i ispituje prognoze prvih udvostručenja. Za ovaj profil dovoljan je Python s navedenim paketima. Ostali profili uključuju prevođenje nativne jezgre i zasebne SAT provjere.

[Izvorni postupak 0.41.26](OTKRIVANJE_3D.md) uspoređuje jednostavne i kombinirane izraze, odabire novo polje i ispituje prijenos. U `summary.discovery` vidi se zašto je odabrano određeno polje i kako su prošle provjere. Uz postojeće kontrole rezolucije, `quick` dopušta još jednu putanju za prijenos, a `full` i novi `autonomous` do četiri. Svi dijele isti ukupni rok.

[Simultano 3D praćenje](SIMULTANO_3D.md) uključeno je u profile quick, autonomous i full. Za reprodukciju treba i modul `runtime/core/integration/fluid3d` iz istog izdanja. [Usporedba različitih početnih polja](SIMULTANO_3D.md#prijenos-između-dvaju-početnih-polja) dostupna je kao zaseban pokus s nepromijenjenim koeficijentima.

Ovaj istraživački modul povezuje DRNAS CORE, DRNAS SAT, GENESIS, NEMESIS i CAPTURE na periodičkom torusu T³ bez vanjske sile. Domena je [0, 2π)³, integrali su prostorni srednjaci. Opći rezultat ostaje OPEN. Za ℝ³ ostaje UNKNOWN. Nema prijenosa u dokaznu memoriju.

## Pokretanje iz korijena

Na Linuxu s Pythonom 3.12, g++ s C++20, Bashom i razvojnim datotekama za OpenSSL koristi NumPy, SciPy i SymPy iz runtime/requirements.txt. Naredbe su samostalne. Pri prvom pozivu CORE se kompilira u zasebnoj mapi. Stroj ne mijenja runtime.

```sh
python3 drnas.py --ns-research autonomous
python3 drnas.py --ns-research quick --seconds 600 --out pokusi
python3 drnas.py --ns-research full --seconds 900 --out pokusi
```

- **autonomous** izvodi punu kampanju. Satni zadaci s istom izlaznom mapom i istim otiscima programa i konfiguracije koriste postojeću putanju i ponovno provjeravaju certifikate. Ishod REPLAY ne broji se kao nova simulacija. Oštećeni zapis zaustavlja ponovno korištenje. Za novu neovisnu kampanju upotrijebi full.
- **quick** provodi skraćeni pokus za provjeru rada. Njegov zapis je zaseban. **full** stvara novu putanju i osvježava pokazivač tek nakon provjera. Prethodni direktoriji ostaju sačuvani.
- Rok obuhvaća izgradnju, simulaciju i provjeru. Zadano je 900 s za ovu rutu, najviše 3600 s. Za ostale rute ostaje 60 s. Drugi istovremeni poziv u istom checkoutu dobiva poruku da je stroj zauzet.
- `--ns-prior auto_out/memory.json` može vezati ORCH25 uz pokus. Čita samo podrijetlo zapisa, shemu, otisak operatora i broj koraka. Ne preuzima zaključke ni rezultate nagrađivanja iz ORCH25. Za prijenos nove istraživačke povijesti koristi full s novim ulazom. Opcija `--memory` nije dopuštena na ovoj ruti.

## Istraživačka memorija i CAPTURE

[Početni zapis](baseline.json) opisuje lokalni pokus ove integracije i služi za usporedbu. U GitHub Actionsu otvori **DRNAS NS research**, provjeri head.txt i rezultat posla, a zatim arhivu drnas-ns-research-SHA. Za lokalnu usporedbu koristi **runs/ns-research/memory-physics-first.json** ili istu relativnu putanju ispod zadanog izlaza. Povezuj run ID, head SHA, otisak motora i konfiguracije te rezultate iz izvornog artefakta. Ne spajaj uzorke iz različitih putanja.

Unutar direktorija izvođenja nalaze se result.json i worker.log. Za putanju koju navodi polje campaign pregledaj izvjestaj.html, manifest.json, results.json, theory.json, logic/ i datoteke arc*.json. Za CAPTURE su ključni fine/events.jsonl, fine/scale_stream.jsonl i fine/scale_audit.json. Izvorni rezultati ostaju u putanji iz prvog prolaza. Zapis memorije i SHA-256 otisci povezuju lokalne artefakte, bez digitalnog potpisa.

GENESIS izvodi relaciju za H. NEMESIS traži protuprimjere i izračunava usporednu FFT putanju. CORE provjerava CNF uz zasebni provjeritelj, a SAT provjerava kodiranje BDD i Hornove klauzule. Rezultat odabire polje za CAPTURE06, 08 i 10. Upozorenja usmjeravaju dodatnu provjeru rezolucije. Potom se provjerava konačan upit nad zabilježenim uzorcima. NHC pokriva racionalne polinomske tvrdnje. Zaseban check_arc.py provjerava koeficijente i rezidual izričitih polinoma. Pogledaj [matematičke izvode](MATEMATIKA.md) i [podrijetlo](IZVORI.md).

## Provjera i nastavak istraživanja

```sh
python3 migration/check_ns_research.py -v
python3 research/navier_stokes/teorija_polja/ns_research/engine/stroj.py test
python3 research/navier_stokes/teorija_polja/ns_research/engine/stroj.py search --steps 6
```

Testovi i search koriste vlastiti CLI izdvojene jezgre. Primjeri s putanjama example/ u matematičkim bilješkama odnose se na sadržaj mape campaign. Adaptivna pretraga iz prethodne naredbe reproducira dopunske pokušaje. Mape s izvršnim datotekama i svim putanjama ne prate se u Gitu. Ugrađene su samo potrebne istraživačke jezgre, uz CNF_ONLY=1. Izvorni CORE i manifesti središnje instalacije ostaju nepromijenjeni.

Sljedeća otvorena obveza je gornja ograda potpisanog kumulativnog doprinosa G na prvim udvostručenjima jedne putanje. Upozorenje o repu spektra ima prednost nad tumačenjem slabo razlučenog pokusa.

## Kako CORE određuje sljedeću kontrolu

Za korekcije rezolucije profil quick dopušta do dvije dodatne putanje. Full i autonomous koriste research.json i dopuštaju do tri. Prije odluke uspoređuje H, Z i GENESIS-ov izraz G − 4H² iz CAPTURE-a s H, Z i dH/dτ iz neovisnog izračuna NEMESIS-a na istom polju. Odstupanje iznad tolerancije 10⁻⁸ zaustavlja kampanju. U zapisu memory-physics-first.json (za quick vrijedi quick-physics-first.json) polja summary.genesis, initial_jet, nhc_polynomials i genesis_scale_error povezuju relaciju, početni uvjet, racionalne provjere i numeričke pogreške.

Za nedovršene kontrole u svakoj iteraciji CORE provjerava konačan upit refine_i. U čistim uzorcima traži promjenu H iz negativnog u pozitivan ili aktivan pojas s netZ > 0 uz H < 0, s marginom 10⁻⁷. Događaj mora biti prisutan u istim trenucima u svim dosadašnjim kontrolama pokusa. Nakon upozorenja o razlučivosti prioritet ima dovršavanje takvog para kontrola. Ako je upit UNSAT, stroj i dalje rješava numerička upozorenja. Bez kandidata i razloga za dodatnu provjeru staje prije iscrpljenja budžeta. UNSAT ne isključuje događaj između uzoraka.

U results.json pogledaj adaptive_history, zatim screening.cases za vrijeme i pojas te screening.query za indekse i otiske certifikata u logic/. Kad je scheduled lažan, next_task je samo prijedlog ili je prazan. NEMESIS zasebno provjerava identitet polja i slaganje amplituda na tri putanje. NHC potvrđuje samo racionalne polinomske tvrdnje. Numerička opažanja ne ulaze u dokaznu memoriju.

## Kako se provjerava učinak korekcije

Ludwig von Bertalanffy u knjizi *General System Theory: Foundations, Development, Applications* (1968.) opisuje povratnu vezu na str. 42–43 (sl. 2.1), međudjelovanje veličina na str. 56 (jedn. 3.1) i bilancu prijenosa i proizvodnje na str. 126 (jedn. 5.1). Na str. 161–163 razlikuje upravljanje informacijom od fizičke dinamike. Ovdje povratna veza upravlja izborom simulacije. Jednadžbe neforsiranog fluida na T³ ostaju iste. Numerički pragovi i pravila odabira odluke su ovog projekta.

### Bilanca po pojasevima

CAPTURE zapisuje kumulativne repove za |k| ≥ K. Razlikom susjednih repova dobivamo sedam disjunktnih pojaseva, od |k| < 2 preko [2,4), [4,6), [6,8), [8,10), [10,12) do |k| ≥ 12. Svaki zadržani mod ulazi točno jednom. Za cijelo polje nelinearni doprinos energiji je nula, a doprinos enstrofiji iznosi P zbog istezanja vrtloga. Ukupni viskozni gubici iznose 2νZ i D. NEMESIS iz istog polja neovisno rekonstruira veličine u repovima, uključujući nelinearni doprinos i disipaciju zasebno.

Za svaki pojas i svako uzorkovano vrijeme t računamo

    r_Q(t) = |Q(t) − Q(0) − ∫₀ᵗ (nelinearni doprinos − disipacija) ds| / Q_ukupno(0)

za Q iz skupa {E, Z}. Integral računamo trapeznim pravilom u fizičkom vremenu. Normalizacija ostaje definirana i u praznom pojasu. U results.json polje reports.<putanja>.shell_balance.shells sadrži promjenu, integrale i najveći ostatak po pojasu. Polje worst i sažetak summary.shell_errors bilježe vrijeme, pojas i veličinu najvećeg odstupanja. To je dijagnostika diskretizacije na zadanoj putanji.

### Odluke i granice

- Advekcijski CFL iznad 0,5 ili viskozni CFL iznad 2 usmjeravaju na kraći korak. Povećanje mreže uz isti korak može povisiti oba broja. Stroj preskače prostornu kontrolu za koju unaprijed zna da bi prešla viskozni prag.
- Ostatak bilance iznad 0,001 traži vremensku provjeru. Rep enstrofije iznad 5 % traži prostornu provjeru. Postojeći oprez iznad 1 % ostaje na snazi. Slijede provjere SAT kandidata.
- U summary.iterations svaki izbor ima reason i decision. U attempts se bilježe početna vrijednost, nova vrijednost, prag i prekoračenja. Pad veći od 20 % daje IMPROVED. Ako je mjera još iznad praga, stanje ostaje UNRESOLVED. Novo prekoračenje druge mjere označeno je s NEW_VIOLATION.
- Nakon neovisnih kontrola stroj smije nastaviti uspješnu korekciju na istoj osi ako prag i dalje nije dosegnut i nema novog prekoračenja. Zadržava iste početne podatke, viskoznost i vremenski horizont. Uzastopne korekcije ne zamjenjuju neovisne kontrole NEMESIS-a. STOP_BUDGET uz scheduled=false ostavlja samo prijedlog. Granice su N ≤ 96 i najviše 10 000 koraka po stresnom pokusu.

Novi otisak motora odvaja stare kampanje. Ponovljeni autonomous na istoj verziji provjerava pohranjene dokaze i odluke, bez stvaranja novih uzoraka.

Za provjeru arhive s ranijim zapisom physics_first.json upotrijebi izvornu reviziju motora čiji se otisci podudaraju s manifestom. Stari zapis ne sadrži razdvojene doprinose po pojasevima ni podatke o CFL-u potrebne novoj provjeri. Izvorne putanje ostaju sačuvane.
