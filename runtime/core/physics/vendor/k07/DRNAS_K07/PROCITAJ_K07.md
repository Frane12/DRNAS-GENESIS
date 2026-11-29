# DRNAS K07 · Logički izvor rezultata 136,436

Pokreni `python3 logicki_izvor.py` uz NumPy i SciPy. Mapa DRNAS_K06 sadrži prethodnu verziju i pripadne licence. Nova skripta koristi istu središnju granu, Q² spajanja 9 GeV² i oba člana QCD korekcije za teški top. K07 može se ponoviti bez mreže. Dijagnostičku metodu i kontrafaktualna pitanja odabrao je autor pokusa. Program izvodi račun, vraća protuprimjere i provjerava ih u polaznoj jednadžbi. Zadržana je standardna konvencija prirodnih jedinica.

## Teorijski izvor oblika

Uz jednu Higgsovu dubletnu reprezentaciju i standardnu normalizaciju hiper­naboja, neutralna masena matrica na stablu proporcionalna je matrici s redcima (g², −gg′) i (−gg′, g′²). Njezin nul-vektor proporcionalan je (g′,g). Bezmasna fotonska kombinacija spaja se na električni naboj jakošću e = gg′/√(g²+g′²), odnosno 1/e² = 1/g² + 1/g′². Mase W i Z tada određuju cos²θ = MW²/MZ², a raspad miona mjeri G_F, odnosno na stablu 1/(√2 v²). Iz toga slijedi α_stablo = √2 G_F MW²(1−MW²/MZ²)/π. Promjena (g,g′,v) → (λg,λg′,v/λ) pri nepromijenjenim masama vodi do λ²α i λ²G_F na stablu. Vrijednosti vezanja g i g′ ulazni su parametri modela. Ove relacije na stablu objašnjavaju oblik K06 izračuna, dok precizno povezivanje mjerenja i niskoenergijske α zahtijeva radijativne korekcije.

## Je li neodređenost ostala i nakon korekcija?

Neka je a = α, F = G_F, A = √2 MW²(1−MW²/MZ²)/π. U odabranoj grani jednadžba je

    a (1 + a K + F B) = A F .

K sabire leptonski i hadronski kernel, Δρ i konačni jednopetljni ostatak, dok B daje dva dodatna člana za teški top u K06. Uz fiksne ostale ulaze A, B i K su pozitivni. To omogućuje rješavanje za F pri bilo kojoj probnoj a u intervalu 0,003–0,015:

    F(a) = a (1 + a K)/(A − a B).

Mionski model u K05 daje F² = C / [t (P − d a)], uz C = 192 π³ ℏ / mμ⁵, P faktor faznog prostora i d = (π² − 25/4)/(2π). Stoga svaka probna a daje kandidata za trajanje života

    t(a) = C (A − a B)² / [(P − d a) a² (1 + a K)²].

Skripta za svaki prikazani par ubaci tako dobiveno trajanje u K06 i ponovno izračuna inverznu α. Na cijelom ispitivanom intervalu derivacija ln t po a iznosi d/(P−d a) − 2B/(A−aB) − 2/a − 2K/(1+aK) i strogo je negativna. To je dokaz jednoznačnosti rješenja za konkretno trajanje čiji je korijen u tom području. Slobodno trajanje ostavlja kontinuum rješenja. Promjene trajanja hipotetske su promjene ulaza uz ostale fiksne parametre, a ne dopuštena eksperimentalna pogreška.

## Računsko porijeklo pomaka

Budžet u rezultati_K07.json rastavlja 1/a = [1 + aK + FB]/(AF) aditivno pri istom, konačnom a i F. Doprinosi u toj konvenciji su +4,1687 za leptone, +3,5188 za hadrone, −5,3347 za član s Δρ, +1,4876 za konačni ostatak i +0,4968 za dodatnu QCD korekciju topa, povrh 132,0985. Zbroj daje 136,43564. Pojedinačni članovi ovise o načinu razlaganja; to nisu zasebno izmjerene veličine. Ako se sve te korekcije ugase i F samodosljedno ponovno odredi iz istog mionskog trajanja, račun daje 132,0893. Različite osnovice imaju izričito različito značenje.

## Što ostaje otvoreno

Ovaj pokus objašnjava podrijetlo brojke unutar postojećeg modela i ulogu podataka. Ne određuje zašto u prirodi g i g′ imaju baš izmjerene vrijednosti, ukupnu teorijsku nesigurnost K06 niti uzrok preostalog razmaka do 137,036. Za fizički nastavak vrijedi otvoreni zadatak K06: poboljšanje Adlerove funkcije, provjera prijelaza na vremenski pol i nedostajuće korekcije viših redova uz provjeru ovisnosti ulaza. Dodatna reprodukcija istoga središnjeg broja ne rješava to pitanje.

Izvori: PDG, Electroweak Model and Constraints on New Physics, https://pdg.lbl.gov/2025/reviews/rpp2025-rev-standard-model.pdf ; PDG 2024, mase i trajanje života miona, https://pdg.lbl.gov/2024/download/db2024.pdf . Za popis izvora i kod K06 vidi DRNAS_K06/PROCITAJ.md.
