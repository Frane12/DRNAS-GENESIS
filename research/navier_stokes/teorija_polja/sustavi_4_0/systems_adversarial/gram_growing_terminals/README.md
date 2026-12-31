# DRNAS CORE · Gram na rastućim terminalima

Ovdje su izvor izvještaja, simboličke provjere i numerička reprodukcija. Izvod nastavlja [audit na mainu](https://github.com/Frane12/DRNAS-GENESIS/commit/9be13a7a481cc211c167a7fe6621840f2274dc18). Novi zaključci predloženi su za neovisnu provjeru. Opća regularnost je otvorena. Rezerva ¾D₃ ostaje netaknuta.

## Brza provjera

U mapi s raspakiranim datotekama pokrenuti naredbe bez opcije -O. Ispitano s Pythonom 3.12.16, NumPyjem 2.3.5, SciPyjem 1.17.0 i SymPyjem 1.14.0. Skripte prepisuju samo istoimene rezultate u radnoj mapi. Za provjeru izvornog sadržaja prvo pokrenuti provjeru kontrolnih zbrojeva.

```sh
sha256sum --check SHA256SUMS
python check.py
python identities.py
python quadrupole.py
python check.py
```

- **identities.py** simbolički diferencira potencijal za opću simetričnu matricu bez traga te provjerava vodeće koeficijente sa str. 9. Varijabla q u kodu označava z iz tog dokaza. Za pozitivnost se dodatno testiraju stupnjevi od 3 do 100. Opći dokaz je u tekstu.
- **quadrupole.py** egzaktno bira cjelobrojne smjerove za posebnu osnu matricu i sprema determinante. **check.py** neovisno koristi izravno diferenciranje Newtonove jezgre i računa iste retke preko koeficijenta linearnog člana.
- **gram.tex** je izvor 13-straničnog izvještaja za XeLaTeX. Traži P052 iz URW Base 35 na putanji iz zaglavlja, Noto Sans, Latin Modern Math i navedene pakete. Izrada izvještaja nije uvjet za provjere.

## Ponovni račun iz jednadžbi

```sh
python terminals.py 6 96 16
python terminals.py 9 144 24
python terminals.py 12 224 32
python rank.py
python check.py
```

Na trodimenzionalnom torusu koristi se egzaktno rješenje u = 0,3 exp(−t) (sin y, sin x, 0) za ν=1. Fourierov rez odnosi se na pasivnu i adjungiranu jednadžbu. Zbog neovisnosti o trećoj koordinati dovoljna je dvodimenzionalna mreža. Skalarni produkt odgovara srednjaku preko torusa. Nema normalizacije pojedinačnih stupaca u bazi izravne i središnje p3 sonde, osim kod posebno označenog testa adapt.

Argumenti terminals.py su rez K po koordinati, broj točaka M po osi i broj vremenskih Gaussovih čvorova. Račun koristi antisimetričnu advekciju u realnim sinusima. Član exp(−r) odvaja se u oba propagatora. Na taj način može se izračunati Schurov izraz i kad je izvorna sonda vrlo mala.

| Polje JSON-a | Značenje |
|---|---|
| action, local, fraction | Puna akcija, projicirana akcija i njihov omjer na istom prozoru [0,2] |
| fractions_lost | Udio gubitka u projiciranoj akciji. 1 znači potpun gubitak |
| raw, raw_tiny | Fiksni parametar 10⁻¹⁰ i 10⁻¹⁸ |
| faster, slower, balanced | exp(−9T), exp(−3T), 10⁻⁴ exp(−6T) |
| adapt | Druga baza sa središnjim stupcem pomnoženim s exp(3r), parametar 10⁻¹⁰ |
| measured | Izvorna baza, parametar 10⁻⁴ min(λ₊,X)/(1+X) |
| raw_tiny_residual, measured_residual | Vremenski integrali euklidske norme preostalog vektora radova |
| scaled_C3prime, scaled_C3second | Integrali prvoga i drugog izvoda pomnoženi s exp(3T) |
| err1, err2 | Razlika integrala i prirasta istog momenta ili njegova izvoda nakon skaliranja |
| max_duality | Najveća razlika dvaju izračuna rada u Gaussovim čvorovima nakon izdvajanja exp(−3r) |

U rank.py terminal je 1. Podaci za h od 10⁻³ do 10⁻⁶ mjere spajanje sondi pri t=1−h. Količina ratio uspoređuje manju svojstvenu vrijednost s predviđanjem κh² na istom Fourierovu rezu. Koeficijent κ ovisi o rezu. Taj omjer nije procjena pogreške kontinuuma. projected_fraction je udio tlaka koji vidi smjer središnje sonde okomit na izravnu. Referentni JSON-i sačuvani su uz skripte. Posljednje znamenke mogu ovisiti o platformi.

## Granice zaključka

Ove provjere pokrivaju konkretne algebarske identitete i periodičku putanju. Dokaz za lokalizirane globalne putanje na ℝ³ nalazi se na str. 7–10. Prilagodljivi izbor sa str. 5 zahtijeva poznavanje pozitivnog spektra, a terminalna procjena sa str. 11 zahtijeva provjeru neovisnosti. Nijedan od numeričkih testova sam po sebi ne utvrđuje kontinuirani rang proizvoljne obitelji sondi.
