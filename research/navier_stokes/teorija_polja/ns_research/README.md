# DRNAS NS 1.0 iz zajedničkog pokretača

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

[Početni zapis](baseline.json) opisuje lokalni pokus ove integracije i služi za usporedbu. U GitHub Actionsu otvori **DRNAS NS research**, provjeri head.txt i rezultat posla, a zatim arhivu drnas-ns-research-SHA. Za lokalnu usporedbu koristi **runs/ns-research/memory.json** ili istu relativnu putanju ispod zadanog izlaza. Povezuj run ID, head SHA, otisak motora i konfiguracije te rezultate iz izvornog artefakta. Ne spajaj uzorke iz različitih putanja.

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

U profilima quick i research stroj može dodati dvije putanje. Prije odluke uspoređuje H, Z i GENESIS-ov izraz G − 4H² iz CAPTURE-a s H, Z i dH/dτ iz neovisnog izračuna NEMESIS-a na istom polju. Odstupanje iznad tolerancije 10⁻⁸ zaustavlja kampanju. U zapisu memory-physics-first.json (za quick vrijedi quick-physics-first.json) polja summary.genesis, initial_jet, nhc_polynomials i genesis_scale_error povezuju relaciju, početni uvjet, racionalne provjere i numeričke pogreške.

Za nedovršene kontrole u svakoj iteraciji CORE provjerava konačan upit refine_i. U čistim uzorcima traži promjenu H iz negativnog u pozitivan ili aktivan pojas s netZ > 0 uz H < 0, s marginom 10⁻⁷. Događaj mora biti prisutan u istim trenucima u svim dosadašnjim kontrolama pokusa. Nakon upozorenja o razlučivosti prioritet ima dovršavanje takvog para kontrola. Ako je upit UNSAT, preostale pokuse i dalje bira prema upozorenjima, rastu i cijeni. UNSAT ne isključuje događaj između uzoraka.

U results.json pogledaj adaptive_history, zatim screening.cases za vrijeme i pojas te screening.query za indekse i otiske certifikata u logic/. Kad je scheduled lažan, next_task je samo prijedlog ili je prazan. NEMESIS zasebno provjerava identitet polja i slaganje amplituda na tri putanje. NHC potvrđuje samo racionalne polinomske tvrdnje. Numerička opažanja ne ulaze u dokaznu memoriju.
