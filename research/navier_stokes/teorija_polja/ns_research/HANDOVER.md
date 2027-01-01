# Tko preuzima rast nakon kočenja jezgre?

**DRNAS CORE 0.43.0 · puna neforsirana 3DNS · ν = 10⁻⁴**

[Izvorni K5](../sustavi_4_0/systems_adversarial/WORST_THREE_AXIS_NS.md) · [neovisna provjera i podaci](replays/0.43.0/README.md) · [grafovi za lokalno otvaranje](replays/0.43.0/report.html) · [potpisani izvod i ograde na ℝ³](HANDOVER_THEOREM.md)

**Glavni nalaz je popuštanje kočenja na istim česticama.** U K5 nakon pada proizvodnje početne jezgre rast nose okolina i zatim ostatak fluida. Kad se saldo okoline ponovno promijeni iz negativnog u pozitivan, najveći doprinos promjeni dolazi od čestica koje su na oba kraja intervala ostale u minusu. Dodatno raste proizvodnja dijela već pozitivnih čestica. Pokretno mjesto najveće vrtložnosti pratimo zasebno.

## 1. Isti fluid i početna klasifikacija

Polazište je [58677584](https://github.com/Frane12/DRNAS-GENESIS/commit/58677584b1938d93365bf26280a857f9d0262ffa). [worst3d.py](../sustavi_4_0/systems_adversarial/worst_three_axis/worst3d.py) učitava opt09.npz i ostale izvorne koeficijente. Ubrzani [integrator](../../../../runtime/core/integration/fluid3d/handover/advance.cpp) rabi isti poredak kompaktnih modova, solenoidalni Lerayev RHS, K=floor((N−1)/3), CFL i RK4. Referentni Python solver neovisno provjerava jedan korak i sve stare izlazne čvorove. Nijedan dijagnostički izvor ne mijenja brzinu.

U obilježenoj točki c optimizirana je početna lokalna proizvodnja. Uz period 2π odabrali smo glatku oznaku f₀=∏cos⁸((xᵢ−cᵢ)/2). Jedan skalar putuje konzervativnim Galerkinovim prijenosom ∂ₜf=−M div(uf) na svakom stupnju. Za g(l,h)=y²(3−2y), y=clip((f−l)/(h−l),0,1), udjeli su C=g(0.72, 0.97), N=g(0.24, 0.66)−C i O=1−C−N. C je jezgra, N neposredna okolina i O ostatak. Prijelazi su glatki i zbroj je jedan. Oznaka opisuje blizinu početnoj čestici u t=0. Kasnija udaljenost do prostornog vrha nema utjecaja na članstvo.

Uz to se prenose točno evaluirana Fourierova čestica i 4096 Soboljevih čestica iz kocke c+[−1.2, 1.2]³. Kocka sadrži cijelu početnu potporu C i N jer cos⁸(0,6)<0,24. Za dodatne čestice brzinu interpoliramo po šest točaka na svakoj osi. Njihove težine ostaju početne. Ostatak u kocki ne predstavlja cijeli O. Rezultat konačne mreže sadrži gubitak na oznaci, kvadraturni ostatak i Fourierov rez. Odvojeno se bilježe čestica, maksimum |ω| i maksimum P.

## 2. Prijenos kroz sve osi

Na 112³ prostorno usrednjeni potpisani doprinosi P=ωᵀSω imaju slijed

| t | Jezgra | Okolina | Ostatak | Najmanja svojstvena vrijednost G′ |
|---:|---:|---:|---:|---:|
| 0,05 | −1,232 | +13,128 | +5,666 | +1,130 |
| 0,075 | −4,130 | +13,341 | +9,022 | +2,359 |
| 0,175 | −3,104 | −0,701 | +24,219 | +3,375 |
| 0,25 | −1,314 | −3,677 | +28,607 | +3,389 |
| 0,325 | −0,693 | −0,351 | +30,472 | +4,264 |
| 0,35 | −0,585 | +0,871 | +31,927 | +4,915 |
| 0,50 | −0,253 | +8,895 | +68,963 | +20,350 |

U t=0,05 odgovor O ima dva negativna svojstvena smjera. Rast u svim smjerovima tada traži zajednički račun. U 0,075 i na kasnijim spremljenim čvorovima sam O ima pozitivan odziv u svim smjerovima. U t=0,25 spektar G′ za O iznosi (3,364; 3,729; 21,474). U G′ ulaze i viskoznost, projekcija i kretanje oznake. Nema dodatnog doprinosa pomičnog vrha.

Na 80³ i 112³ ponovno su dobiveni svi izvorni čvorovi. Na **19/19** čvorova od 0,05 do 0,50 su P čestice <0 i λmin(G′)>0 na svakoj od tri mreže. Isti rezultat ima svih **37/37** čvorova vremenske kontrole na 80³. Provjera vrijedi za uzorkovana vremena.

Smjer (−0,25489884, 0,45652860, 0,85241317) jednom je normiran prije kontrakcije. Za [a,b]=[0,25, 0,50] dodatna proizvodnja je ∫P dt−(b−a)P(a) iz sva četiri RK stupnja.

| Mreža | eᵀΔG e | Dodatni integral P | Z(b)/Z₀ | Rub Z | Projekcija u P′(b) |
|---|---:|---:|---:|---:|---:|
| 80³ | 1,92953116 | 3,76712334 | 3,94579830 | 5,319 % | −157,38 |
| 80³ dt/2 i CFL/2 | 1,92953117 | 3,76712335 | 3,94579831 | 5,319 % | −157,38 |
| 112³ | **1,97288678** | **4,07280428** | **4,00808218** | 2,304 % | −78,69 |
| 144³ | 1,98510200 | 4,14904378 | 4,02315050 | 1,177 % | −45,04 |

Na 112³ prirasti C, N i O iznose +0,00007754, +0,29631934 i +1,67648990. O nosi 84,98 % promjene. Na 144³ član C iznosi −0,00002897. Njegov je predznak **REFINE**. Na 112³ izotropna raspodjela traga dala bi 3,30261, samo dijagonala 3,22349. Križne komponente zato mijenjaju rezultat za −1,25061. Sva tri prikaza potječu iz iste putanje. Gubitak informacije može postojati uz stabilnu vremensku integraciju. [Neovisan primjer aliasinga](../sustavi_4_0/systems_adversarial/ALIAS_EXACT_THREE_AXIS_BREAKDOWN.md) dodatno je provjeren malim regresijskim testom na egzaktnoj Beltramijevoj putanji.

Na 112³ u 0,50 doprinosi P′ iznose +3126,2554 geometrije, −2312,0228 tlaka, −4,3842 viskoznosti i −78,6877 projekcijskog ostatka. Izravna derivacija RHS-a daje +731,1608. U Z″ ostaje +2νT=−3,94166 iz transporta gradijenta vrtložnosti. Iznos iznad za P′ ne uključuje još jedno oduzimanje te cijene.

## 3. Kako se okolina vraća u plus

Za svaku početnu oznaku u uzorku računamo χ_N(0)·[P(0,35)−P(0,25)] i težinu volumena. Svaka čestica pripada jednom od četiri polja matrice. Redak je predznak u 0,25, stupac u 0,35.

| 112³ · okolina | Završni P ≤ 0 | Završni P > 0 |
|---|---:|---:|
| Početni P ≤ 0 | **+6,93015** | +0,00010 |
| Početni P > 0 | −4,22063 | +2,30077 |

Ukupna promjena na česticama iznosi +5,01040. Na mreži s prenesenom oznakom ona je +4,54787. To je mjerljivo odstupanje dviju kvadratura. Prvi član matrice daje +6,86031 na 80³ i +6,90004 na 144³. Četiri bloka po 1024 čestice na 112³ daju raspon +6,69 do +7,08. Blokovi služe dijagnostici uzorkovanja. Nisu neovisne realizacije istog pokusa. Do 0,50 raste i uloga čestica koje mijenjaju predznak. Nalaz je specifičan za definiciju zone i interval. Ne isključuje višestruke prijelaze unutar njega.

## 4. Tlak može istodobno kočiti i pripremati zakret

U [izvodu](HANDOVER_THEOREM.md) odvojeni su tlak u DP i tlačna promjena kvadrata poprečne komponente Sω. Izraze provjeravamo na istoj čestici, uz istu ν. Za zakret i kočenje zahtijevamo da najmanji iznos s istim predznakom na svim kontrolama nadmaši njihov raspon. To je konzervativna empirijska odluka. Na 0,25 za 274 čestice s početnim udjelom okoline iznad 1/2 prolaze i kočenje i povoljan poprečni odziv. Do 0,35 P pouzdano raste na 88, pada na 102, a 84 ostaju neodlučene. Nijedna iz ove skupine ne prolazi strogi test promjene iz minusa u plus. Ovo opovrgava dovoljnost tog para uvjeta za obvezan kasniji porast na uzorku. Za kauzalnu atribuciju cijelog ciklusa rezultat ostaje otvoren.

Na 112³ u t=0,50 matrica tlačnog doprinosa B u DP ima sljedeće iznose. Redak je izvor, stupac prijemnik. Nema obveze da se redci zbroje na nulu.

| Izvor | C | N | O |
|---|---:|---:|---:|
| C | −6,019 | −4,766 | −9,764 |
| N | +1,359 | −41,820 | −47,146 |
| O | +5,427 | −114,769 | −2094,526 |

Za vremenski uređeni povrat C → N → C izdvajamo kanal u evoluciji q, prenosimo stari i svježi dio, potom svaki Hessian dijelimo prema udaljenosti izvora. Za svaki dio koristimo težinu (0,50−t) od 0,25 do 0,50. Brojke označuju jedan već sadržani dio promjene uslijed povijesti P. Nisu dodatna enstrofija. Jezgra prima i sve druge izvore.

| Mreža | Stari bliski | Stari daleki | Svježi bliski | Svježi daleki | Zajedno |
|---|---:|---:|---:|---:|---:|
| 80³ | −0,43268 | −0,06441 | +0,02256 | −0,00303 | −0,47756 |
| 80³ dt/2 i CFL/2 | −0,43410 | −0,06457 | +0,02257 | −0,00300 | −0,47910 |
| 112³ | −0,43405 | −0,06431 | +0,02225 | −0,00304 | −0,47915 |

**REFINE** za povratni kanal. Rub svježe memorije na 80³ doseže 10,5 %, a na 112³ 3,63 %. Stari doprinos na 112³ iznosi −0,49835, a svježi +0,01921. U svim provjerama zajednički je povrat kočnica. Potpuna provjera starosti na 144³ ostaje otvorena.

## 5. NEMESIS i kontrolne klase

Svi K i fazni protivnici imaju E=0,5, Z=4,89255963065 i ν=0,0001. K8, K12 i K16 ovdje imaju jednaku ν kao K5. U staroj arhivi neke putanje koriste 10⁻⁵. Za novi pokus poštujemo stvarni horizont pojedine kontrole.

| Pokus | N | t | Z/Z₀ | P jezgre | P čestice | Rep |
|---|---:|---:|---:|---:|---:|---:|
| K8 | 64 | 0,15 | 2,56201 | −5,54 | −15616 | 3,03 % |
| K12 | 80 | 0,08 | 2,45623 | +0,41 | −21041 | 3,94 % |
| K16 | 80 | 0,04 | 2,01620 | +84,18 | −63536 | 7,53 % |

K16 pokazuje izrazitu razliku između jedne čestice i velike zone. Iznos na završnom čvoru zahtijeva prostorno profinjenje. Deset početnih polja generirano je pri istim energijama pojedinih ljusaka promjenom faza, heliciteta i predznaka. Pregled 32³ za rangiranje prekida bodovanje prije prvog čvora s udjelom ruba iznad 8 %. Na 48³ ponovljena su tri različita vodeća kandidata s prepolovljenim vremenskim ograničenjima.

- phase-04 održava istodoban rast P i Z kroz 0,50 na obje mreže.
- phase-09 daje najveći ukupni kut vodeće osi na pregledu. Do 0,20 kut je 1,636 rad na 32³ i 1,668 rad na 48³. Koristimo apsolutni skalarni produkt uzastopnih osi i provjeru odvojenosti vodeće svojstvene vrijednosti.
- phase-00 daje najveći omjer Z u dopuštenom dijelu pregleda. Na 32³ nijedan kandidat nema potpuno udvostručenje prije praga. Tamo nema jedinstvenog pobjednika po broju udvostručenja. Na 48³ phase-00 ima jedno do 0,375. Na K5 112³ i 144³ vidljiva su dva do 0,50. Različite horizonte ne rabimo za proglašenje apsolutnog optimuma.

Za kompaktni curl(χA) iz K5, χ prelazi s 1 na 0 između 0,55 i 1,5. Kutije stranice 2π, 4π, 6π imaju N=40,80,120, zajednički Δx=2π/40 i rez |kᵢ|≤13. Fizički integrali Z u 0,04 su 1260,448, 1259,031 i 1258,540. Početna relativna pogreška projekcije je 3,50–3,70 %. Povećanje kutije na jednoj rezoluciji ne zatvara limit ℝ³.

## 6. Što ostaje

- **PASS** za algebarske identitete, rekonstrukciju K5, predznake na čvorovima i utvrđeni redoslijed preuzimanja u promatranom uzorku.
- **REFUTED** za numeričke zabrane rasta svih smjerova uz negativan P čestice i za dovoljnost povoljnog tlačnog zakreta za sljedeći porast P. Izotropna rekonstrukcija ne određuje kosi prirast.
- **REFINE** za predznak najmanjeg doprinosa, vremenski i prostorni limit povrata, drugi rekord i kasne kontrolne putanje.
- **OPEN** za beskonačno preuzimanje. [Ograda (1)](HANDOVER_THEOREM.md) ograničava zbroj svih obnovljenih tenzora iznad pasivnog prijenosa. Potrebna je nesumabilna donja cijena, koja ne slijedi iz samog udvostručenja.

[Egzaktna provjera uvjeta](replays/0.43.0/bounds.json) obuhvaća 144 kombinacije pretpostavki o visini, učestalosti, udjelu i dodatnom potencijskom faktoru. Za 48 dobiva se isključenje pod navedenim pretpostavkama. Ostalih 96 ostaje otvoreno za ovaj argument. Analitičke premise nisu dobivene procjenom na numeričkom uzorku.

**¾D₃ netaknuto. GLOBAL REGULARITY OPEN.**
