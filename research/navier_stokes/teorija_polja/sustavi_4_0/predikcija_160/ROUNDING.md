# Provjera numeričkih ulaza za MIX160

[Izvod stabilnosti, str. 6–8](predikcija.pdf) · [računski zapis](results/validated_inputs.json) · [aritmetičke provjere](enclosure.py) · [racionalna ograda](certificate.py)

Cilj je egzaktno rješenje pune 3DNS na torusu iz jednog konkretnog trigonometrijskog polinoma. Početak je matematički DFT pohranjenih FP32 brojeva polja 573, normaliziran s 160⁻³, rez svake koordinate na 52, pomak MAC lica za pola ćelije pa kontinuumska Lerayeva projekcija. Zadržava se sredina. Vrijeme h je egzaktna binarna vrijednost zapisana u results/source.json, približno 0.0026104634448320674. Viskoznost je 1/250. Pogreška fizičkog mjerenja, razlika prema nepoznatim modovima, pogreška izvorne MAC evolucije i razlika između nje i PDE ostaju izvan tvrdnje.

Ovo je računalno potpomognut argument s analitičkom kontrolom normi zaokruživanja. Ovisi o navedenom modelu aritmetike i ispravnom izvršenju programa. Nema formalne strojne verifikacije prevoditelja ni intervalske aritmetike po svim koeficijentima. Prethodna provjera sa SciPy FFT ostaje zasebna usporedba.

## 1. Što se provjerava

Za s = t/h uzimamo q = c₀ + sc₁ + s²c₂ + s³c₃. Samo c₀ određuje početno polje. Ostala tri koeficijenta su proizvoljni pomoćni podaci iz [kolokacije](defect.py). Njihove spremljene binarne brojeve interpretiramo egzaktno, simetriziramo ravninu k₃ = 0, dodamo negativne frekvencije konjugiranjem i ortogonalno projiciramo svaki mod. Zato egzaktni q zadovoljava potrebne uvjete bez obzira na greške kolokacijskog rješavača. Provjera zahtijeva samo mali puni rezidual dobivenog q. SHA-256 sva tri pomoćna niza u C poretku nalazi se u zapisu. Ponovna izrada koeficijenata može dati drukčije zadnje bitove. Tada se provjerava taj novi svjedok s istim matematičkim početkom.

Koristimo [transform.cpp](transform.cpp), [roots.py](roots.py) i [validate.py](validate.py). Neovisni račun ponovno čita arhiv provjerenog SHA-256. Izračunava devet prostornih stanja, dva kraja i svih sedam Gaussovih čvorova. U putanju, odluku o malom rezidualu i završni interval ne ulazi snimka 574. Ranija očekivanja poznata su iz arhiva, usporedba je retrospektivna.

## 2. Aritmetički model i DFT

- Koristimo IEEE 754 binary64, zaokruživanje na najbliži broj i jediničnu grešku u = 2⁻⁵³. Za osnovne operacije i kvadratni korijen uzimamo |fl(x)−x| ≤ u |x| + 10⁻³⁰⁰, za skaliranje realnim nazivnikom dopuštamo i množenje zaokruženim recipročnim brojem. Zbrajanja reduciraju zadane članove običnim binarnim zbrojem u bilo kojem poretku. Nema prelijevanja. Beskonačne i NaN rezultate odbacuje zapis. Pretpostavke uključuju točno čitanje FP32 u FP64 i cjelobrojnih frekvencija. Veličine indeksa su malene, a frekvencije se zaokružuju na cijele brojeve. Zaobljeni doprinosi ispod raspona ostaju daleko ispod 10⁻¹⁰⁰ čak i uz 10¹⁵ operacija i pojačanje 10¹⁰⁰. U dokaznim marginama ispod ostavljeno je višestruko više mjesta.
- Prostorna norma je kvadratni korijen srednjeg kvadrata na mreži. U Fourierovu prostoru koristimo neponderiranu normu punog kompleksnog spektra, odnosno težinu dva na pozitivnoj polovici treće osi i jedan na nuli. Sve granice uključuju vektorske komponente. Restrikcija proizvoljno poremećenog punog spektra na tu polovicu povećava normu pogreške najviše √2. U obrnutom smjeru dopunjavanje negativne polovice čuva tu normu. Zadržavanje realnog dijela kontrakcija je prema realnom cilju.
- Korijeni jediničnog kruga za 160, 320 i 324 provjeravaju se racionalno. Machinova formula s 32 člana arktangensa i alternirajućim ostatkom ograničava pogrešku π na 10⁻²⁹. Taylorov polinom za eksponencijal na imaginarnoj osi do stupnja 80 ima ostatak do 7⁸¹/81!. Racionalna provjera pojedinih pretvorbi u binary64 daje ukupnu kompleksnu pogrešku korijena manju od 2·10⁻¹⁶.
- U jednom koraku rastava DFT-a radix r je 2, 3 ili 5. Na svakom bloku ulaz v daje r izlaza. Izlaz je zbroj umnožaka s izravno tabuliranim korijenima. Nema rekurzivnog množenja korijena. Dva realna umnoška i jedan zbroj po komponenti daju grešku kompleksnog umnoška do √2 γ₂ |vᵢ| |z| gdje je γₘ = mu/(1−mu). Uz pogrešku korijena i najviše četiri zbroja, svaka koordinata izlaza odstupa do 2·10⁻¹⁵ Σ|vᵢ|. Nakon dijeljenja s √r, norma vektorske pogreške ne prelazi 2·10⁻¹⁵√r ‖v‖ ≤ 6·10⁻¹⁵ ‖v‖. Točan blok podijeljen s √r unitaran je. Ortogonalni zbroj blokova ima istu relativnu ogradu.
- Po osi je šest razina za obje mreže. Za najviše 18 razina i završnu normalizaciju dobiva se (1+6·10⁻¹⁵)¹⁸(1+10⁻¹⁴)−1 < 3·10⁻¹³. To je ograda operatora na cijelom polju s navedenim normama. Proizvodi na 324³ obuhvaćaju sve frekvencije do 160 po koordinati jer je 324 > 4·80.

## 3. Od koeficijenata do prostornih polja

Nizovi prije simetrizacije za stupnjeve 1, 2 i 3 imaju norme manje od .01. Srednji kvadrat sirovog polja je ispod .95. Za jedan Lerayev korak x − k(k·x)/|k|² uzimamo 3·10⁻¹⁴ ‖x‖. Dovoljno je zbrojiti apsolutne pogreške triju članova skalarnog produkta koristeći Σ|kᵢxᵢ| ≤ |k| |x|, podijeliti s točnim |k|² i pomnožiti s |k|. Na nuli preskačemo dijeljenje nulom. Zaokruživanje simetrizacije i rotacije MAC faktora manje je od 10⁻¹⁴ puta ulazna norma. S gornjom pogreškom DFT-a i faktorom √2 dobiva se pogreška c₀ do 6·10⁻¹³, ostalih do 10⁻¹⁵ po koeficijentu.

[Gaussovi čvorovi](roots.py) provjeravaju se promjenom predznaka polinoma P₇ na disjunktnim intervalima. Pogreška s najviše je 5·10⁻¹⁵. Za ‖∂ₛq‖ i ‖∂ₛ²q‖ dovoljne su ograde .061 i .081 iz normi koeficijenata. Hornerov račun s pogreškom do 10⁻¹⁴ puta zbroj normi članova i prethodne pogreške daju najviše 10⁻¹² za q i ∂ₛq po čvoru. Na nosaču vrijedi |k| < 139. Slijede granice pogreške u prostornoj normi nakon inverznog DFT-a.

| polje | provjereno prije DFT-a | pogreška u L² |
|---|---:|---:|
| q | norma < .95 | 2·10⁻¹² |
| curl q | norma gradijenta < 4.5 | 2·10⁻¹⁰ |
| Lq | norma < 45 | 3·10⁻⁸ |

Na primjer za curl q dovoljno je 139·10⁻¹² + 3·10⁻¹³·5 uz pogrešku dvaju umnožaka i razlike po komponenti. Za Lq koristimo 139² umjesto 139. Za maksimum na mreži grešku L² množimo s 324^(3/2) < 5900. Tako su na mreži točne i računske norme maksimuma q, curl q, Lq redom ispod 3, 30, 10001, uz Lq samo gdje se računa.

Za a₁ iz početnog koeficijenta koristimo devet derivacija. Greška mrežnog maksimuma tenzora manja je od 10⁻⁵. Stvarni rez c₀ je 52. Donji kraj .86 za cos(52π/324) slijedi iz 1−x²/2. Za druge koeficijente ili više izvode pogreška Fourierovih apsolutnih suma pri redu j ne prelazi √(161³)·139ʲ puta zbroj normi pogrešaka koeficijenata. Uzimamo 10⁻⁸·139ʲ plus relativni dodatak 10⁻⁶ za redukcije. U [enclosure.py](enclosure.py) to daje a₁ < 80, a₂ < 21000, a₃ < 670000, a₄ < 27000000. Za sud o maksimumu na cijelom torusu primjenjuje se trigonometrijska Bernsteinova nejednakost iz rukopisa.

## 4. Rezidual i izlaz

Pogreška svake redukcije zbroja ograničena je s γₘ puta zbroj apsolutnih vrijednosti. Ispod 35 milijuna članova to je manje od 4·10⁻⁹ puta taj zbroj. Za nenegativne norme uzimamo relativni dodatak 10⁻⁷, uključujući skaliranja i korijen. Za osnovni izlaz Y izravno koristimo kraću redukciju opisanu niže.

1. Za rotacijski produkt q × curl q primjenjujemo razliku bilinearnog produkta u dvije varijable. Prostorna greška je do 30·2·10⁻¹² + 3·2·10⁻¹⁰ uz dodatak manji od 10⁻¹² za skalarne operacije. Proizvod ima normu do 15. Nakon DFT-a, faktora √2 i projekcije greška N je ispod 2·10⁻⁹. Za rezidual se dodaju 10⁻¹²/h, ν·3·10⁻⁸ i zaokruživanje oduzimanja, ukupno ispod 10⁻⁸. Na izlazu je |k| < 278. Greška D³r stoga je manja od .22. S redukcijama se provjeravaju margine 2·10⁻⁸ i .25. Svaki od sedam čvorova prolazi ograde .00006 i 55. Budući da kvadrati normi imaju stupanj do 12, pozitivna Gaussova formula zbroja težina 1 daje iste ograde za vremenski RMS.
2. Gradijent P iz rukopisa računa se na punom nosaču produkta. Greška za LN je do 278²·2·10⁻⁹. Za produkt ω × Lq prostorna greška je do 30·3·10⁻⁸ + 10001·2·10⁻¹⁰, a za Lq × q do 3·3·10⁻⁸ + 10001·2·10⁻¹². Norme samih produkata ispod su 1500 odnosno 150. S DFT-om, poluspektrom, faktorom 278 za drugi rotor i završnom projekcijom ukupna greška gradijenta manja je od .01. Za D⁴q pogreška je do 139⁴·10⁻¹² uz zaokruživanje norme. Oba testa koriste marginu 1.
3. Na oba kraja Y = 2⟨Lq,N−νLq⟩. Pogreška faktora ukupno je manja od 2(3·10⁻⁸·10 + 50(2·10⁻⁹ + .004·3·10⁻⁸)) < 9·10⁻⁷. Za zbrajanje najviše 161²·81 vrijednosti u svakom od dva zbroja uzimamo γ₂₂₀₀₀₀₀. Zbroj apsolutnih vrijednosti s multiplicitetom i vanjskim faktorom dva je ispod 1000 po Cauchyju. I s unutarnjim proizvodima i zadnjim zbrojem dovoljan je ukupan dodatak 3·10⁻⁶.

Rezultat za točan početak je Y(0) ∈ [7.28145, 7.28147]. Na pomoćnoj putanji Φ(q(h)) ∈ [7.25993, 7.25994]. [Racionalna provjera](results/certificate.json) dodaje najviše 0.000164695443. Slijedi **Y(h) ∈ [7.259765, 7.260105]** za punu kontinuumsku evoluciju toga interpolanta pod navedenim računalnim pretpostavkama. Time je Y(h) pozitivan i manji od Y(0). To ne utvrđuje monotonost unutar koraka. Za daljnju provjeru ostaju neovisna implementacija sa zaokruživanjem prema van i vanjska revizija računalnog dokaza.
