# Kada viskoznost preuzme prevagu u jezgri koja se sužava

Numerički pokus za zajedničku obvezu #291 i aksijalne provjere #295. Na mrežama 64³ i 96³ rješavali smo iste neforsirane nestlačive 3D Navier–Stokesove jednadžbe u periodičnoj kocki stranice 2π, uz ν=0,08. Vremena, duljine i cirkulacija prikazani su u bezdimenzijskim jedinicama pokusa. Rezultat vrijedi za ovu početnu konfiguraciju i promatrani vremenski interval.

## Početno stanje i praćenje

Početni uvjet je zbroj glatkog vrtloga i istezanja. Za a=0,72, b=0,92, A=2,8 i s=2 uzeli smo

    f = exp[−(2−cos x−cos y)/a²−(1−cos z)/b²]
    u_v = A f (−sin y, sin x, 0)
    u_s = s (−sin x cos y cos z / 2, −cos x sin y cos z / 2, cos x cos y sin z).

Oba polja imaju divergenciju nula. Polje istezanja dio je početnog uvjeta i dalje se razvija zajedno s vrtlogom. Izabrali smo upravo stanje u kojem u početku prevladava istezanje. Refleksija i rotacija za četvrtinu kruga omogućuju da ista jezgra ostane na osi. U laboratorijskom prikazu poznata Galilejeva translacija prenosi središte brzinom (0,25, −0,17, 0,12). Računamo u sustavu koji putuje s njom, razvijamo sve tri komponente i provjeravamo smjer vrtložnosti, lokalni i mrežni globalni maksimum. Pokus ne ispituje promjenu osi, identiteta jezgre ili interakciju odvojenih vorteksa.

Radijus r50 dobiven je iz površine središnjeg poprečnog presjeka u kojem |ω| prelazi polovinu trenutačne vršne vrijednosti. Mjerimo prvi izlaz iznadpragovnog područja po 192 zrake uz prostornu interpolaciju, potom je r50=√(površina/π). Isto radimo na pragu od 80 %. Hod u oba smjera na osi daje ukupnu visinu h50. Γ50 je integral brzine po kružnici radijusa r50. To je Eulerova kružnica promjenjivog radijusa, pa njezina cirkulacija nije cirkulacija jedne materijalne petlje. Prag se mijenja s maksimumom, zbog čega zasebno bilježimo apsolutni maksimum i cirkulaciju.

Na vrhu pratimo M=|ω|, ξ=ω/M, istezanje ξ·(ω·∇)u i potpisani viskozni član νξ·Δω. U praćenom središtu njihov zbroj daje materijalnu brzinu promjene M. Viskozni član uključuje smanjenje lokalnog vrha difuzijom. Početne vrijednosti M=2A, istezanje/M=s i viskozni član/M=−ν(1+4/a²+1/b²) daju neovisnu kalibraciju. Visina h50 iz ovog pokusa razlikuje se od širine definirane zakrivljenošću u Z-COLLAPSE02.

## Rezultat

Na 96³ uz korak 0,005 predznak zbroja promijenio se između t=0,400 i 0,405. Linearna interpolacija daje t≈0,4049 i r50≈0,45714. Najkraći radijalni presjek tada zauzima oko sedam mrežnih razmaka. Pri 80 % vršne vrtložnosti radijus u istom događaju iznosi 0,26662. Minimalni uzorkovani r50 na dugoj putanji iznosi 0,43982 pri t=1,20. Nakon obrata vršna vrtložnost i Γ50 padale su na svim kasnijim uzorcima do t=3. Na završetku su M=2,48866 i Γ50=1,24170. Aksijalna visina rasla je od 2,28940 na početku do 3,15076 pri obrtu. Nije opaženo potpuno gašenje ili singularnost. Broj 0,45714 ovisi o početnom stanju, viskoznosti i definiciji radijusa.

Uz isti korak 0,025 najveća razlika između mreža u r50 kroz t≤3 iznosila je 0,00000144. Fino uzorkovanje vremena pomaklo je interpolirano vrijeme obrata s 0,40542 na 0,40486. To su usporedbe diskretnih rješenja, bez rigorozne ograde pogreške za kontinuum. Relativno zatvaranje energetskog integrala na 96³ kroz t=3 iznosi 3,61×10⁻⁶, a integrala vršne vrtložnosti 2,47×10⁻⁴. Nije rađena ekstrapolacija do nultog radijusa.

## Ponavljanje

Python 3.12, NumPy 2.3.5, SciPy 1.17.0. Fourierova projekcija bez divergencije, strogo odsijecanje na 2/3 mrežne Nyquistove frekvencije po osi, egzaktni polukoraci za difuziju i eksplicitni integrirajući faktor s metodom srednje točke drugog reda. Bez vanjske sile. Skripta analyse.py ponavlja provjere za svaki vremenski niz i ispisuje sažetak.

```sh
python core_turn.py --n 64 --dt .025 --end 3 --out radius_64.csv
python core_turn.py --n 96 --dt .025 --end 3 --out radius_96.csv
python core_turn.py --n 64 --dt .0125 --end 1.6 --out radius_64_dt_half.csv
python core_turn.py --n 96 --dt .005 --end .45 --sample .005 --out radius_96_turn.csv
python analyse.py
```
