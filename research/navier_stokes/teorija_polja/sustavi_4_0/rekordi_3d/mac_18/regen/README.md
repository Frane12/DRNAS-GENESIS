# DRNAS Fluid 1.9.0 · Povratci i klase

**Periodički MAC, numerički rezultati. GLOBAL REGULARITY — OPEN.** Alat prati je li se nakon pada salda ista putanja oporavila, vodi li rast Z do udvostručenja C i mijenja li se predznak Γ kad se ukloni zajednički pomak. Račun čita postojeća polja. Nema povratnog zahvata u integrator, dodatne sile ni trošenja ¾D₃.

## Upotreba na telefonu

Ovo je istraživačka izvedba [DRNAS Fluida 1.8.0](https://github.com/Frane12/DRNAS-GENESIS/releases/tag/drnas-fluid-v1.8.0). Izvorni potpisni ključ i cjeloviti projekt Androida nisu bili dostupni. Novi paket `hr.drnas.fluid.diagnostics` ima svoj potpis i svoju pohranu. Instalira se uz 1.8 na Androidu 10 ili novijem, ARM64 ili x86-64. Stare serije ostaju u staroj aplikaciji.

1. Otvori **Regularity Lab → Γ · Povratci i klase**. Za brzi test dodirni **64³ · Δt**, zatim **Veži za usporedbu** i **64³ · Δt/2**. Aplikacija provjerava SHA-256 početne brzine, N, ν i krajnje vrijeme. Drugi početni uvjet možeš usporediti kao zaseban slučaj.
2. Usporedi **Asimetrično u** i **Isto polje −u**. U kartici **Smjer promjene na snimkama** gledaj prvi par Γ. Jednaki početni U, Z i C dopuštaju različit odziv. **Faza +** i **Faza −** su još jedan par s različitim konačnim saldom.
3. Za svoj pokus u Regularity Labu uključi puna polja i sedam pojaseva, pokreni 3D pokus, pauziraj ili dovrši pa odaberi **Moje serije**. Za stari zapis iz 1.8 izvezi puni ZIP i odaberi **Otvori puni ZIP**. Obrada se odvija na uređaju. Rezultat možeš izvesti preko **Spremi CSV**.
4. Najprije pogledaj upozorenja, zatim redoslijed i razmak događaja, zatim ponovi s manjim korakom i gušćom mrežom. Za pokuse s različitim mrežama početna diskretna polja imaju različite otiske. Alat ih ne spaja.

Potrebni su MAC18, puna Z, dosljedna vremenska mreža od nule, početno polje, povijest, feedback, tablica polja i sedam pojaseva. ZIP ima granicu 1 GiB, čitač 50 000 redaka povijesti i 512 zapisa polja. N je paran između 16 i 160. Sažeti ZIP bez polja i stariji nepotpuni formati mogu biti odbijeni. Pokušaj ponovo nakon dovršetka zapisivanja. Raspoloživa memorija određuje može li se dodatno računati C iz polja do 96³ i obje trenutačne Γ do 64³. Prazna polja u CSV-u označavaju nedostupno mjerenje.

## Rezultati na stvarnim pokusima

[Izvorni mobilni par](../mobile64_dt/README.md) ima identičnu početnu brzinu na 64³ i ν = 0,004 u FP32. SSPRK3 je zasebno ponovljen u FP64 od početne brzine i zapisanih Δt. Kasnija polja služe samo za provjeru.

| Do t = 4 | Δt | Δt/2 |
|---|---:|---:|
| Uzoraka od početka | 190 | 378 |
| Saldo u mreži iz zapisa | +0,04252826 | +0,04252427 |
| Z/Z₀ u ponavljanju | 4,316946 | 4,316952 |
| Najviši C/C₀ u uzorcima ponavljanja | 1,692696 | 1,692697 |
| Prvi korak s padom salda u odnosu na korak 2Z₀ | +0,9030 do +0,9460 | +0,9138 do +0,9352 |
| Isti pad u odnosu na korak 4Z₀ | −0,7790 do −0,7380 | −0,7788 do −0,7583 |
| Zajednički rast Q, √(A/Z) i maksimuma vrtložnosti uz pad salda | 50 koraka | 99 koraka |
| Zbroj trajanja tih koraka | 1,005882 | 1,006018 |
| Od toga bez upozorenja na oba ruba | **0** | **0** |

Dva udvostručenja Z dogodila su se bez ijednog zabilježenog udvostručenja C. Prvi pad laboratorijskog salda slijedi prvi Z-rekord i prethodi drugom. Interval razmaka dobivamo oduzimanjem intervala dvaju zabilježenih koraka. To ne određuje točan trenutak prelaska, redoslijed neopaženih događaja ili uzročnost. Upozorenja ostaju i kada se obje vremenske mreže dobro slažu. Ova putanja do t = 4 ima jedan opaženi obrat salda i nema dovršen niz pad–oporavak–novi pad.

**Provjere.** [Audit](audit.json) uspoređuje sve korake te sedam polja po zapisu, uključujući susjede obaju rekorda. Maksimalna apsolutna razlika salda prema FP64 manja je od 9,73 × 10⁻⁸, za C iz snimki manja od 2,51 × 10⁻⁷ i za trenutačne Γ manja od 1,61 × 10⁻⁸. [Raspon i neuspjeli pokušaji](bounds.json) uključuju sve izlaske iz procijenjenog raspona. Najveći je 9,73 × 10⁻⁸ nakon zaokruživanja, uz toleranciju testa 10⁻⁶. Na kraju pokusa širina procjene salda nakon projekcije pada s 3,397 uz samu energiju na 0,896 uz sedam pojaseva i Y. Za ovaj simetrični pokus FP64 ponavljanje nalazi zanemariv pomak.

**Test početnih podataka.** [Plan prije pokretanja](plan.json) odvojen je od retrospektivnih mobilnih zapisa. [Panel](panel.json) sadrži šest početnih uvjeta na 24³ uz Δt = 0,01 i 0,005 te na 32³ uz Δt = 0,01 do t = 0,30. Smicanje kontrolira rang jedan. Na asimetričnom −u pri t = 0 laboratorijska Γ iznosi +0,005884, a nakon projekcije −0,001850 na 24³. Suprotni predznaci opstaju na sva tri izračuna u zajedničkim uzorcima 0, 0,01 i 0,02. Kod MIX-a pojavljuju se u t = 0,03. Kod neparnog polja početna Γ je negativna uz pozitivan konačni saldo. Kod MIX-a je obrnuto.

Na faznom paru 32³ do t = 0,12 [kontrole Δt, Δt/2 i Δt/4](phase_controls.json) daju mali negativan saldo za scenu 7 i pozitivan za scenu 8. U prvoj Z raste i C pada, a u drugoj obje padaju. Predznak malog salda osjetljiv je na pogreške. Dva ugrađena mobilna primjera su mjerenja, sljedeća četiri su FP64 izračuni. Za fazni par Q₄ i RMS promjene tlaka dolaze iz izvornog zapisa na istim vremenima.

[Matematički izvod i granice zaključivanja](MATH.md)

## Ponovljivost

Pokreni u ovom direktoriju na Linuxu uz Bash, Python 3.10+, NumPy, Java 17+ i curl. Ovdje su korišteni Python 3.12, NumPy 2.3.5 i Java 21. Radni direktorij drži izvan repozitorija. Prva naredba obnavlja kontrolne ZIP-ove, putanje, panel i šest primjera. Druga provjerava postojeće putanje. Treća pokreće novi potpuni MAC18 ZIP.

```bash
./reproduce.sh /tmp/fluid-controls
./reproduce.sh /tmp/fluid-controls --check
OPENBLAS_NUM_THREADS=1 python3 replay.py /put/do/serije.zip /tmp/ponavljanje --divide 2
```

[Check.java](Check.java) i [audit.py](audit.py) provjeravaju rupe u vremenu, pogrešan sažetak polja, pomak pojasa, FFT na pet mreža, degeneraciju Gramove matrice, lokalne zapise i ZIP-ove. [bounds_check.py](bounds_check.py) provjerava međukorake i izravno rastavlja četiri puna polja. [DashboardTest.java](DashboardTest.java) u Robolectricu 4.14.1 na API-ju 30 provjerava zaslon, šest primjera, razlikovanje serija, redoslijed i predznake. To ne obuhvaća pokretanje izvornog C++ koda ni rad instaliranog APK-a na fizičkom telefonu.

## Izgradnja APK-a

[build.sh](build.sh) preuzima objavljeni APK 1.8.0, provjerava potpis i poznati SHA-256, sastavlja dodatni DEX, dodaje gumb u Lab, mijenja identitet paketa i autoritet za dijeljenje zapisa. Uspoređuje svaku izvornu datoteku u `lib/` i `assets/` prije potpisivanja. Nove dozvole nisu potrebne. Varijabla `BASE_APK` može sadržavati lokalnu putanju do istog izvornog APK-a.

U apsolutni direktorij `TOOLS` raspakiraj [Android build-tools 35](https://dl.google.com/android/repository/build-tools_r35_linux.zip) kao `android-15/` i [platformu Android 35](https://dl.google.com/android/repository/platform-35_r02.zip) kao `android-35/`. Spremi [Apktool 2.11.1](https://github.com/iBotPeaches/Apktool/releases/download/v2.11.1/apktool_2.11.1.jar) kao `apktool.jar` i [ECJ 3.38.0](https://repo.maven.apache.org/maven2/org/eclipse/jdt/ecj/3.38.0/ecj-3.38.0.jar) kao `ecj.jar`. Za test sučelja potreban je i Maven. Koristi vlastiti ključ izvan repozitorija i postavi `STOREPASS` u radnoj okolini. Potpis određuje buduća ažuriranja iste instalacije.

```bash
export TOOLS=/put/do/alata KEYSTORE=/put/do/privatnog/ključa.p12
./ui_test.sh
OUT=/tmp/DRNAS-Fluid-1.9.0.apk ./build.sh
```

SHA-256 isporučene istraživačke verzije je `792a9c08ffee9ab58d434533763cf85d71d46640b419ffb18ac807a12b4ab240`. Vlastiti potpis mijenja sažetak APK-a.
