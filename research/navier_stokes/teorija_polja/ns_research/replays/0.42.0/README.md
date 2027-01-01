# CORE 0.42.0 · dvije istraživačke iteracije

[Interaktivni izvještaj](izvjestaj.html) · [početna polja](classes.json) · [pogreške prognoza](errors.csv) · [uvjetne ograde](bounds.json) · [izvod](../../SIMULTANEOUS_THEOREM.md) · [metoda](../../SIMULTANEOUS.md)

Preuzmite HTML i otvorite ga lokalno. Radi bez mreže. Za svaki položaj klizača ukupna energija, visoki Z, svojstvene vrijednosti i rad prikazuju isti trenutak iste putanje. Prvi gumb vraća dno. Drugi i treći pokazuju razliku između povrata traga i obnove u svim smjerovima.

## Što je izmjereno

Šest različitih početnih polja, 18 glavnih putanja, dvije dodatne prostorne kontrole i 81 detaljan prostorni obračun. Praćenje bilježi 161 događaj na osnovnim putanjama, uključujući promjene orijentacije, dominantnog pojasa i dosege rekorda. To nisu 161 neovisna povrata. U [prvom krugu](round-0000/result.json) cilj je bio puni povrat. U [drugom](round-0001/result.json) cilj je bio niz rekorda na višim pojasevima. [Povijest ponavljanja](checks/history.json) prikazuje četiri poziva i stvarno korištenje postojećih rezultata.

Kontrolno koso polje iz 0eaba015 ima ε = 0,002, ν = 0,0005 i u₃ = sin(X + 4 sin Y). Mreže su 12 × 96 × 12 uz dt = 0,02 i 0,01 te 16 × 144 × 16 uz dt = 0,02. Za prikaz se koriste fizičke frekvencije √3, √2, √6. U t = 0,84 trag odziva pojasa [2,4) iznosi −0,04495 dok je u istom fiksnom smjeru na sve tri mreže usmjereni odziv +0,34340. U t = 2,30 ukupni Z pada, a visoki raste. U t = 4,68 visoki Z prelazi početnih 3,891559. Na dt/2 od minimuma u 2,06 do povrata u 4,68 doprinosi su +2,153601 transporta, +1,831394 istezanja, −0,055807 viskoznog rada i oko 3,3 × 10⁻¹⁷ neto projekcijskog rada u zadržanom pojasu. Izvan zadržanog spektra lokalni projekcijski član ostaje u ledgeru.

Na dt/2 u t = 4,68 spektar G(t)−G(0) iznosi (−0,001367, +0,000511, +0,038853). Prvi izmjereni istodobni povrat svih smjerova i kinetičkog i vrtložnog tenzora dolazi u 4,69. Na osnovnoj i prostornoj kontroli prvi takav čvor je 4,70. [Zajednička ocjena](checks/objective-0.json) koristi po pojasu maksimum normiranih cijena K i G, prema izvodu iz 3ecede2. Konstante diskretne frekvencijske rešetke izračunane su za zadržane modove, bez nultog moda. Integral zajedničke nuklearne norme je trapezna dijagnostika na izlaznim čvorovima. To je zasebna provjera od obračuna pozitivnog vrtložnog tenzora na svim RK4 stupnjevima.

## Prognoza na tri izdvojene obitelji

Brojke su relativne pogreške L² u postocima na osnovnoj mreži tijekom 0,4 jedinice vremena. U svakoj ćeliji prvo je R₀, a zatim zamrznuta korekcija iz prethodnog Z″.

| Obitelj | Jedan korak Y | Slobodna putanja Z | Slobodna putanja Z′ |
|---|---:|---:|---:|
| cells | 7,5741 → 3,2279 | 0,2394 → 0,0581 | 3,2822 → 0,5730 |
| weave | 2,8873 → 0,981984 | 0,08373 → 0,02041 | 6,3366 → 1,0903 |
| linked | 3,3635 → 1,0816 | 0,05757 → 0,01414 | 4,1570 → 0,7203 |

Izbor na unaprijed izdvojenim obiteljima je `slope`. Prvi korak i sve neprovjerene primjene zadržavaju R₀. Dugoročna pouzdanost toga izraza izvan provjerenih putanja ostaje otvorena.

## Otvoreni mehanizam

Oba generirana protivnika pokazuju uzastopne prijelaze pragova u sve višim pojasevima. Kod drugog se radi o pojasevima [4,6), [8,10) i [10,12) u trenucima 3,44, 3,84 i 4,28. Za oba polja osnovni i finiji tenzori prelaze dopušteni raspon u t = 4,78. Najveći raspon cijele putanje je 2,792 % odnosno 2,748 %. Dodatne kontrole 20 × 192 × 20 na istom fizičkom satu smanjuju razliku prema prethodnoj finijoj mreži na [0,0975 %](checks/spatial-0.json) i [0,1014 %](checks/spatial-1.json). One nemaju svoj par s dt/2. Oba prvotna nalaza ostaju **REFINE**. Dva uzastopna puna povrata i dalje su **OPEN**. Zaključak o beskonačnom nizu iz konačnog uzorka nije dopušten.

## Provjera bez ponovne simulacije

U istom checkoutu i okruženju prema [zapisu izvora](source.json) iz korijena izvršite

```sh
set -eu
ns=research/navier_stokes/teorija_polja/ns_research
root="$ns/replays/0.42.0"
tmp=$(mktemp -d)
python3 -B "$ns/simultaneous_run.py" audit "$root" "$tmp/verified.json"
for i in 0 1; do
  python3 -B "$ns/simultaneous_audit.py" "$root" "$i" "$tmp/objective-$i.json"
  python3 -B "$ns/simultaneous_refine.py" audit "$root" "$i" "$tmp/spatial-$i.json"
  cmp "$tmp/objective-$i.json" "$root/checks/objective-$i.json"
  cmp "$tmp/spatial-$i.json" "$root/checks/spatial-$i.json"
done
python3 -B "$ns/test_simultaneous.py" -v
```

Arhivska provjera ponovo računa numeričke bilance iz spremljenih tenzora i otiske izvora, odluke i granice. Za potpuno neovisnu novu integraciju koristite prazan izlaz i [javni CLI](../../SIMULTANEOUS.md). Točne verzije paketa, uključujući Python 3.12.14, sudjeluju u ključu arhive. Za svaku klasu `initial.npz` sadrži početne kompaktne Fourierove koeficijente osnovne mreže, modove i frekvencije. `ledger.json.gz` sadrži sat, sve glavne kontrole, kritične prozore, obrade područja i čestica, prognoze i JOJO dionice. Ne spremaju se ponovljene pune 3D snimke svake međufaze.

**Globalna regularnost svih podataka ostaje OPEN. ¾D₃ netaknuto.**
