# Geometrijski višak rastezanja i inverzna enstrofija

Zadatak spaja [RENEWAL-BOUND13](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48575017642), [GEOMETRIC-THRESHOLD01](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48571386963) i [VORTEX-AXIS01](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48570607678). Cilj je procijeniti preostalo rastezanje vrtložnosti tijekom ponovljenih epizoda rasta. Sljedeći izvod daje dovoljan uvjet za nastavak glatkog rješenja. Univerzalna ograda i neovisna recenzija ostaju otvorene.

## Jedinice i odabir skale

Za glatku solenoidalnu putanju bez vanjske sile na cijelom prostoru s konačnom energijom i pozitivnom viskoznošću uzimamo

    E = ||u||₂²/2,   Z = ||ω||₂²/2,   Q = ||∇ω||₂²,
    W = ∫ ω·Sω dx,   E′ = −2νZ,       Z′ = W − νQ.

Za trivijalnu putanju tvrdnja vrijedi izravno. U nastavku uzimamo Z₀>0 i Z>0. U arhiviranim CSV-ovima izvorni stupac Z predstavlja ||ω||₂². Pri spajanju dijelimo taj stupac s dva. Za svaki oštri sferni Fourierov rez k mjerimo Wₖ=∫ω·S_{≤k}ω. To je zbroj triju potpisanih doprinosa iste pune vrtložnosti u glavnim osima niskofrekvencijske deformacije. Geometrijski član rada visokofrekvencijske brzine u bilanci kinetičke energije druga je veličina.

Neka L=1+log₊(Z/Z₀), K₀>0 i Kmax=K₀(Z/Z₀)^(1/3)L^(2/3). U eksperimentu je K₀=2 u valnim brojevima periodične kutije. Na svakoj putanji primjenjujemo isto pravilo. Među dijadskim k≤Kmax odabiremo najveći potpisani rad M=sup({0}∪{Wₖ}). Definicija dopušta i praznu skupinu rezova. U eksperimentu su dostupni k=1,2,4,… do mrežnog ograničenja. Zasebno računamo jednoznačnu varijantu s najvećim dopuštenim k, kao i kontrolu M=0.

Bernsteinova procjena za niskofrekvencijsku Fourierovu potporu daje ||S_{≤k}||∞≤C k^(3/2)√Z. Stoga 0≤M≤C K₀^(3/2)Z²L/√Z₀. Izbor k je trenutačan i ne derivira se. R=[W−M−νQ]₊ je višak koji preostane nakon izdvajanja niskih skala i jednokratnog uračunavanja pune viskoznosti. Na R>0 nužno je W>νQ.

## Izvod dovoljnog uvjeta

Izaberimo primitivnu funkciju Φ s Φ(Z₀)=0 i derivacijom Φ′(z)=1/[z L(z)]. Za z≥Z₀ ona iznosi log(1+log(z/Z₀)) i raste do beskonačnosti. Za svako t<T imamo

    Φ(Z(t)) ≤ C K₀^(3/2)/√Z₀ · ∫₀ᵗ Z ds + I(t),
    I(t) = ∫₀ᵗ R/(Z L) ds,
    I(t)² ≤ D(t) J(t),
    D(t) = ∫₀ᵗ νQ/Z² ds,       J(t) = ∫₀ᵗ R²/(νQ L²) ds.

Na Q=0 uzima se nulti doprinos za trivijalno polje. Posljednja nejednakost slijedi iz Cauchy–Schwarza primijenjenog na √(νQ)/Z i R/(√(νQ)L). Konačnost I(T) već je dovoljna.

Za vezu s BOUND13 pretpostavimo prvi konačni slom u vremenu T. Standardna procjena rastezanja W≤C Z^(3/4)Q^(3/4) i Youngova nejednakost daju Z′≤Bν Z³−νQ/2. Ovdje Bν označuje pozitivnu konstantu koja ovisi o ν. U hipotetskom prvom slomu Z(t)→∞ po lokalnom H¹ nastavku. Definiramo A(t)=∫ₜᵀ Z i b(t)=Bν A(t)−1/Z(t). Integracija derivacije 1/Z daje b(t)≥0 te, za a<c<T,

    ∫ₐᶜ νQ/Z² ≤ 2[b(a)−b(c)].

Dakle D(T)≤2b(0)<∞, dok energetska bilanca daje ∫₀ᵀ Z≤E₀/(2ν). Ako je J(T)<∞, gornja ograda za Φ proturječi Z(t)→∞. Ovo je kriterij preko ukupne enstrofije. Za ekstremnu prostornu masku iz BOUND11–13 i njezin raniji potpisani ostatak ovdje nije izvedena nova procjena. BOUND13-ov argument o inverznoj enstrofiji vrijedi i za ovaj zasebni kriterij.

U nativnim blokovima D je pomnožen fiksnom pozitivnom konstantom λ s odgovarajućim jedinicama, J je podijeljen s λ i b je pomnožen s λ. Tada svaki blok ima 2Iᵢ≤Dᵢ+Jᵢ. Core provjerava zbrajanje dvaju blokova uz točnu razliku b na rubovima. Ista se procjena teleskopski ponavlja za svaki konačan broj blokova. Proizvoljan prefiks može završiti unutar bloka.

## Gdje se dokaz zaustavlja

U skalarnom modelu izaberimo 0≤t<1, Z=(1−t)^(−1/2), E=4+4ν√(1−t), Q=Z³, W=(ν+1/2)Z³ i sve Wₖ=0. Tada vrijede obje skalarne bilance, Q≥2Z²/E, niskofrekvencijska gornja ograda te deficit s Bν=(1+ν)/2. D(1)=2ν, ali J ima integrand Z³/(4ν L²), čiji integral divergira. Ovaj primjer zadovoljava navedenu skalarnu relaksaciju. Realizacija takvih vremenskih funkcija jednim prostornim NS poljem zaseban je zahtjev. Za opći dokaz potrebno je iz dinamike visokih modova ograničiti ukupan I ili J, uključujući ponovnu pobudu i duljinu epizoda.

## Podaci i provjere

Spajanje provjerava sva vremena, E, Z, Q i parametre obaju integratora po svakom koraku. Zbroj triju kvadratnih projekcija pune vrtložnosti provjeren je za svaku skalu i svaki uzorak. Deset izvorišnih ZIP-ova provjereno je pomoću izvorišnih SHA-256 i ZIP CRC-a. Sažete vremenske serije i otisci izvora nalaze se u direktoriju data. Pet putanja uključuje dvije referentne mreže pri dvije viskoznosti i jednu perturbiranu putanju. Svaka sadrži 31 zajednički uzorak do t=1,5, razmak 0,05. Osjetljivost na prorjeđivanje računa se i pri razmaku 0,10. Nule u uzorcima ostavljaju otvorenu mogućnost viška između dvaju uzoraka. Udio Q u repu iznad N/4 na 128³ pri ν=0,02 doseže 7,04 posto.

Za fizičku negativnu kontrolu na torusu uzimamo isto početno polje premješteno na trostruke frekvencije uz jednake amplitude i energiju. Egzaktni nulti Fourierovi modovi pri t=0 daju W/V=432, Q/V=98658/25, W₁=W₂=0 i (W−νQ)/V=220671/625 za ν=1/50. Pri Z=Z₀ dopušteni su samo rezovi do 2. Kontinuitet na početku daje interval pozitivnog viška jer prvi novi valni broj ima modul 3. Obitelj pokazuje da pojedinačne epizode viška treba dopustiti.

Kratki pokus na punim mrežama 32³ i 48³ traje do t=0,05. Produljeni pokus koristi točnu periodičku istovjetnost u(x,t)=v(3x,3t) s viskoznošću 3ν za v i mjeri fizički rez k na pomoćnom rezu k/3. Vrtložnost se množi s 3, Z s 9, W s 27, Q s 81. Pomoćne mreže 32³ i 48³ odgovaraju razlučivosti 96³ i 144³ na očuvanoj Fourierovoj podrešetki. Izbor rezova obavlja se na fizičkoj putanji. Taj pokus ispituje posebno početno polje s tom simetrijom.

## Prvo očitanje

Pri ν=0,02 najveći uzorkovani omjer (W−M)/(νQ) iznosi 0,2161 na 96³ i 0,2177 na 128³. Pri ν=0,04 obje mreže daju približno 0,08875. Perturbirana putanja na 64³ daje 0,2278. U svih 155 uzoraka R=0, dok je na referentnoj putanji na 128³ vrh ukupnog omjera W/(νQ) dosegnuo 22,393 odnosno 11,173.

U trostruko-frekvencijskoj kontroli početni je omjer 5,47345. Na produljenim pomoćnim mrežama 32³ i 48³ pozitivni su uzorci t=0…0,19 i t=0,45…0,50. Zadnja je epizoda još aktivna na kraju promatranja. Na finijoj od te dvije mreže I=0,61872, J=100074,18, a udio J nakon t=0,25 iznosi 0,0261 %. Najveći je udio Q iznad četvrtine mrežne frekvencije 16,26 %, pa je za drugu epizodu posebno važna provjera finijom mrežom. Parametar --extended --fine u skripti modal_replay.py pokreće provjeru na pomoćnoj mreži 96³, s prepolovljenim vremenskim korakom. Svi ovi omjeri i integrali odnose se na zadani vremenski horizont.

Za reprodukciju na pripadajućem commitu pokrenuti skripte iz workflowa. Rezultati nativnog Corea uključuju ulazne premise, Farkasove težine ili racionalni model za svaki pojedini zadatak. Skripta ih neovisno provjerava racionalnom aritmetikom.
