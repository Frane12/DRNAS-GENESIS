# DRNAS CORE 0.42.0 · Simultaneous Physics Engine

**Povrat traga prethodi povratu u svim smjerovima.** Na kontrolnom polju u trenutku 4,68 visoki je pojas nadoknadio početnu enstrofiju, a najmanja svojstvena vrijednost razlike tenzora iznosila je −0,001367. Na kontroli dt/2 prva izmjerena obnova u svim smjerovima bila je u 4,69. Energija je pritom padala.

[Podaci i upute za provjeru](replays/0.42.0/README.md) · [izvod na ℝ³](SIMULTANEOUS_THEOREM.md) · [izvorni zajednički račun](../sustavi_4_0/systems_adversarial/JOJO_SIMULTANEOUS_3DNS_LEDGER.md) · [objektivni povrat i zajednički kinetički račun](../sustavi_4_0/systems_adversarial/JOJO_OBJECTIVE_GLOBAL_FLUID.md) · [vektori sila i materijalni račun](../sustavi_4_0/systems_adversarial/JOJO_VECTOR_FORCES_NEWTON_BERNOULLI.md)

Ovdje su neforsirani periodički Fourierovi Galerkinovi pokusi i zasebne analitičke tvrdnje. **Globalna regularnost svih podataka ostaje OPEN.** ¾D₃ ostaje netaknuto.

## Jedinstveni CLI

Iz korijena repozitorija na Linuxu s Pythonom 3.12 i verzijama iz runtime/requirements.txt pokrenite

```sh
python3 drnas.py --ns-research simultaneous --seconds 1800 --out pokusi
```

U javnom JSON-u polje `report` vodi na samostalni HTML s klizačem vremena i trima kontrolama. `campaign` je zajednički registar. `directory` je zapis tog poziva s neovisnim provjerama. Sljedeći poziv s istim izlazom provjerava već izračunane putanje. Nakon prekida nastavlja od posljednjeg zatvorenog bloka. Za istraživanje prve otvorene karike upotrijebite

```sh
python3 drnas.py --ns-research simultaneous --ns-next --seconds 1800 --out pokusi
```

[Pokretač](runner.py) postavlja jedan vanjski monotoni rok, nadzire i zaustavlja cijelu grupu procesa. [Postupak](simultaneous_run.py) zaključava zajednički zapis, veže rad s izvorom, koeficijentom, pretpostavkama i numeričkim okruženjem te vodi tri paralelne neovisne putanje po pokusu. Isti fizički pokus koristi isti ključ kroz više krugova. Prije uporabe uspoređuje se otisak, ponovno se računaju bilance, događaji, ocjene i odluka. Promjena izvora ili numeričkog okruženja razdvaja zapis. Nepotpuna ili izmijenjena evidencija prekida odobrenje i javlja REFINE.

- GENESIS izričito zadaje hipoteze i [pretražuje 144 racionalne kombinacije eksponenata](../../../../runtime/core/integration/fluid3d/simultaneous/genesis.py). Za 97 slijedi uvjetno isključenje. Ostalih 47 ostaje OPEN za ovu metodu.
- NEMESIS rangira deset deterministički generiranih kratkih ili grubljih evolucija. Mijenja fazu, helicitet, spregu, omjer skala, jačinu početnog smicanja i ν. Protivnika bira prema najvećem odstupanju od traženog mehanizma. Rezultat pregleda služi isključivo za planiranje.
- CORE sprema [jedan obračun](../../../../runtime/core/integration/fluid3d/simultaneous/experiment.py) iz istog rješenja po kontroli. Model, pragovi i nove obitelji zamrznuti su prije prvoga testnog polja.
- NHC provjerava [numeričke identitete](../../../../runtime/core/integration/fluid3d/simultaneous/check.py), [objektivni povrat](simultaneous_audit.py) i zasebno [egzaktnu algebru](../../../../runtime/core/integration/fluid3d/simultaneous/rational.py). Analitičke premise zahtijevaju čitanje izvoda. Numerički rezultati nemaju pravo upisa u dokaznu memoriju.
- Prioritet preostalih pokusa ide od jednostrukog povrata preko istodobnog hranjenja i promjene smjera do niza sve viših pojaseva i ponovljenog povrata. Svaki novi krug vezan je uz prethodni registar. REFUTED zadržava provjerenog protivnika. Za novu hipotezu bez protivnika ostaje OPEN. REFINE označava nerazriješenost. PASS označava prolaz konkretne provjere u navedenom opsegu.

## Što ulazi u saldo

Srednjaci su volumenski normalizirani. [Jedan RK4](../../../../runtime/core/integration/fluid3d/simultaneous/flow.py) na svakom stupnju dijeli Fourierove koeficijente, brzinu, vrtložnost i gradijente. Puni rotacijski Lerayev RHS s viskoznošću daje uₜ. Usporedna advektivna jednadžba i −Δp = tr((∇u)²) daju potpisani rad. Mreža je pravokutna u ortonormiranoj fizičkoj bazi. Po svakoj osi zadržano je |nᵢ| ≤ Kᵢ = floor((Nᵢ−1)/3). Kompaktni realni FFT uračunava težinu negativnih partnera i cijelu ravninu k₃=0.

Radijalni rezovi 0, 2, 4, 6, 8, 10 i 12 daju sedam disjunktnih pojaseva. Posljednji ide do kraja numeričkog spektra. Visoki prijamnik |k|≥4 dobiva se zbrojem zadnjih pet. Isti rep ne ulazi ponovno u globalni račun. U svakoj putanji `storage` sadrži Kₘ = ⟨uₘ⊗uₘ⟩/2 i Gₘ = ⟨ωₘ⊗ωₘ⟩/2 s punim 3 × 3 matricama. `rates` sadrži osam simetričnih tenzora po pojasu, a `work` njihove kumulativne integrale na sva četiri međukoraka.

| Redovi | Prvi | Drugi | Treći | Četvrti |
|---|---|---|---|---|
| Kₘ | advekcija | puni tlak | viskoznost | projekcijski ostatak |
| Gₘ | transport | istezanje | viskoznost | projekcijski ostatak |

U ovom zapisu tlak može imati nenulti tenzorski rad čak i kada mu trag po pojasu iščezava. U zadržanim modovima ostatak uspoređuje rotacijski i advektivni RHS. Na [proširenoj mreži](../../../../runtime/core/integration/fluid3d/simultaneous/local.py) čuvamo i stvarno odbačenu akceleraciju ρ = −(I−M)Π(u × ω). Broj čvorova je veći od 5K po osi. Ista polja daju Hessian tlaka, Eulerov uₜₜ, materijalni trzaj Dₜ²u, Z‴ i Mᵢⱼ = ωᵢSᵢⱼωⱼ. U materijalnom računu ostaju derivacija tlaka, Hessian na u, difuzija, ρₜ i advekcija ostatka. Neovisno se uspoređuje izravna derivacija akceleracije. U Z″ ostaje +2ν∑ᵢⱼ⟨Sᵢⱼ ∂ᵢω·∂ⱼω⟩.

Lokalni E i Z imaju dimenzije [16 područja, 3 komponente, 7 veličina, 7 prijamnika, 7 partnera]. Veličine su zaliha, stvarna derivacija, pomak težine i četiri odgovarajuća rada iz tablice. Za uređeni par (i,j) koristimo vᵢvⱼ/2 i simetriziranu derivaciju. Svaki se par uključuje jednom. U diferencijalnom obliku transport i difuzija već sadrže rubne tokove. Dodavanje još jednog rubnog rada dvaput bi teretilo isti proces. Trijade zasebno prikazuju transport energije, transport vrtložnosti i istezanje po komponenti i trima pojasevima. Za prve dvije provjerava se antisimetrija.

Prvih osam područja ima glatke fiksne težine ∏(1+σᵢ cos Xᵢ)/2. Drugih osam ima težine (1+0,2∑σᵢdᵢ)/8 za sve trojke znakova. Pasivna polja dᵢ kreću iz cos Xᵢ i prenosi ih ista brzina. Svaka podjela zasebno vraća cijeli saldo. Ostatak prijenosa oznaka, promjene težine i odstupanje det J od jedan ostaju vidljivi. Osam označenih čestica zasebno rješava x′ = u(x), J′ = ∇u(x)J, uz Fourierovo vrednovanje u stvarnim položajima. Konačan skup točaka nema ulogu točnog integrala proizvoljnog polja. Globalnu rekonstrukciju daju područja s oznakama. Pomični maksimum uzorkovanog |ω|² ostaje odvojen od materijalnih položaja.

## Događaji, prozori i granice pouzdanosti

[Praćenje JOJO](../../../../runtime/core/integration/fluid3d/simultaneous/jojo.py) razlikuje pad veći od 1 % lokalnog vrha i milijuntog dijela početnoga Z, djelomičnu obnovu, puni povrat, prethodni rekord i dosege udvostručenja. Rast na kraju prozora ne označuje dovršeni vrh. Prati se promjena dominantnog pojasa i okret glavnog vlastitog pravca za više od 45° uz razmak svojstvenih vrijednosti. Znak vlastitog vektora nema fizičku težinu. Pri sudaru se praćenje smjera prekida. Svaka dionica čuva vremena, zalihe, potpisane tenzore rada u fizičkoj i početnoj vlastitoj bazi, viskozni gubitak, cijenu u energiji, oznake i maksimum. Radi se o uzrocima u smislu bilance jednadžbe. Iz opažanja ne slijedi nezavisna uzročnost kanala.

Svaki glavni pokus uspoređuje osnovu, polovični korak i finiju mrežu na istom fizičkom satu. Osnovni dt je 0,02. Za potvrdu predznaka traži se slaganje iznad raspona kontrola i zaokruživanja. Prag repa je 1 % enstrofije u vanjskih 20 % reza po barem jednoj osi. Za prostorni raspon uspoređujemo najveću apsolutnu razliku tenzorskih zaliha sa 2 % od max(1, najveća apsolutna osnovna zaliha). Upozorenje ostaje vidljivo i kad neka druga provjera prođe.

Na najviše pet odabranih mjesta po slučaju proširuju se prostorne bilance u svim kontrolama. Samo kritični vremenski prozori dodatno se dijele na dt/4 iz iste putanje s dt/2. To je test lokalne pogreške. [Dodatna prostorna kontrola](simultaneous_refine.py) aktivira se pri upozorenju o rasponu mreža. Za jednaku fizičku povijest integrira finiju mrežu iz početnog stanja, bez interpoliranja grubog kasnog čvora. Ne mijenja početnu ocjenu. Kontrolne točke s otiscima omogućuju nastavak nakon prekida. Privremene guste snimke brišu se nakon završne provjere. Ostaju početno polje, ledger, prostorna dopuna ako je potrebna i provjerljivi zapisi.

## Zamrznuta prognoza

Iz [0.41.27](replays/0.41.27/frozen.json) uzet je ranije predložen koeficijent β = 0,48996132305563544. Osnovna prognoza je R₀ = Z″/(2Z)². Za h = 0,04 korekcija dodaje β (Z″ₙ−Z″ₙ₋₁)/(2Zₙ)². Prvi korak ima nultu korekciju. Jednokoračna ocjena upotrebljava opaženo lijevo stanje. Zasebna slobodna prognoza proizvodi vlastiti niz brzina RK2 iz početnog stanja i iz njega računa ubrzanja aₙ. Do kraja se ne vraća na referentno stanje. Za q = Z′ i Δa = aₙ−aₙ₋₁ obnavlja

    qₙ₊₁ = qₙ + h(aₙ + β Δa)
    Zₙ₊₁ = Zₙ + h qₙ + h²(aₙ/2 + β Δa/3).

Oba modela koriste istu slobodnu brzinu. Za bazu je β = 0. Slobodni Z i q su skalarne prognoze uz tu brzinu. Ne pokreću zaseban korekcijski tok niti jamče da su točne funkcije predviđenoga polja. Obitelji `cells`, `weave`, `linked` imaju E₀ = 1/2, fizički horizont 0,4 i mreže 16³ te 22³. One su izostavljene iz generiranja protivnika i ranijeg prilagođavanja koeficijenta. Za odabir je potrebno poboljšanje relativne L² pogreške na svakom polju i na sve tri kontrole za jednokoračni Y, slobodni Z i slobodni Z′. Najmanji dobitak mora nadmašiti raspon dobitaka, uz pozitivne prognoze Z i prolaz fizičkih provjera. Odluka vrijedi samo za taj opseg. Za druge obitelji i izvan tih horizonata ostaje R₀.
