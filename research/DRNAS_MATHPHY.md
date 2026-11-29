# DRNAS MathPhy

MathPhy 0.1.0 dio je integracije DRNAS CORE 0.41.4. Formalni ulaz sadrži matematičke objekte, operaciju i njezine parametre. C++ računa egzaktnim racionalnim brojevima i provjerava certifikate. Postojeći ulaz povezuje MathPhy s korisničkim sučeljem, portfeljima i istraživačkim kampanjama.

## Izgradnja i pokretanje

Za Linux pripremi prevoditelj C++20, Make i razvojne pakete `libgmp-dev`, `libssl-dev` i `nlohmann-json3-dev`. Izvorni MathPhy može raditi lokalno s datotekama i egzaktnim JSON ulazima.

```sh
make -C runtime/core/mathphy
make -C runtime/core/mathphy test
python3 drnas.py --capabilities
python3 drnas.py --file runtime/developer_kit/examples/mathphy.json --out runs --seconds 20
```

Samostalni C++ program prihvaća unutarnji objekt `task` vrste `mathphy`. Za ponovnu provjeru upotrijebi sljedeću naredbu s datotekama iz istog izvršavanja.

```sh
runtime/core/bin/drnas-mathphy solve request.json 5000
runtime/core/bin/drnas-mathphy verify request.json certificate.json 5000
```

Vrijeme je u milisekundama. SHA-256 veže certifikat uz bajtove izvornog `request.json`. Sačuvaj tu datoteku za ponovnu provjeru.

## Formalni ulaz i dokazni opseg

| Operacija | Podaci koje istraživač predaje | Tvrdnje koje provjerivač može prihvatiti |
| --- | --- | --- |
| `relation` | `variables`, `left`, `right`, `relation` | Jednakost, nejednakost ili racionalni protuprimjer. Jednostavan dokaz predznaka traži parne potencije i ujednačen predznak koeficijenata. Stroga ograda traži konstantni član odgovarajućeg predznaka. |
| `conservation` | `variables`, `field`, `law` | $\nabla H\cdot F=0$ na čitavom prostoru stanja ili točka s egzaktnom derivacijom različitom od nule. |
| `discover_invariants` | `variables`, `field`, `max_degree` | Popis pojedinačno provjerenih nekonstantnih zakona očuvanja. Pretraga povećava stupanj do prvog skupa kandidata koji može predati provjerivaču. |
| `periodic_shear` | `viscosity`, `modes` | Egzaktno glatko rješenje za dostavljenu početnu Fourierovu sumu na periodičkom trotorusu. Provjerava se da su svi relevantni skalarni produkti $A_i\cdot k_j$ nula. |

Član polinoma je `["koeficijent", [eksponenti]]`. Eksponenti slijede redoslijed varijabli. Koeficijenti su tekstualni racionalni brojevi, primjerice `"-3/7"`. Prazan niz predstavlja nulpolinom. Polinom može imati do četiri varijable, ukupni stupanj do osam i do 256 ulaznih članova. Pretraga zakona očuvanja koristi stupnjeve od jedan do četiri. Dopuštene relacije su `eq`, `ne`, `le`, `lt`, `ge` i `gt`.

Zapis polja `field` daje jednu polinomsku komponentu po varijabli. Za oscilator iz primjera vrijedi $q'=p$, $p'=-4q$. Sustav predlaže $H=q^2+p^2/4$ i egzaktno provjerava $2qp+(p/2)(-4q)=0$. Opseg tvrdnje su rješenja zadane EDO dok su definirana.

Smično strujanje koristi do 32 realna sinusna ili kosinusna moda s cjelobrojnim nenultim valnim vektorima i racionalnim amplitudama. Provjera izravno daje $e^{-\nu |k|^2t}$ po modu. Zaključak obuhvaća zadani početni podatak i model bez vanjske sile s pozitivnom konstantnom viskoznošću. Izostanak uvjeta poništenja advekcije ostavlja tu rutu otvorenom.

## Izvršavanje i prijenos dokaza

```mermaid
flowchart TD
    R["Formalni zadatak i rok"] --> S["C++ pretraga i prijedlog"]
    S --> V["C++ provjera nad izvornim ulazom"]
    V -->|"Valjan certifikat"| P["Tvrdnja, opseg i SHA-256"]
    V -->|"Nedovoljni uvjeti"| U["UNKNOWN"]
    S -->|"Nema kandidata"| U
    P --> C["Kampanja i sljedeći pokus"]
    U --> C
```

MathPhy čuva `request.json`, `candidate.json` i, kad ima kandidat, `certificate.json` i `proof.json`. Integrirano izvršavanje dijeli jedan rok između pretrage i zasebnog procesa provjere. U kampanji se mogu mijenjati racionalni ulazi i tražiti točan ID tvrdnje. Status `UNKNOWN` označava otvoren slučaj, uključujući dosegnutu granicu traženja. Potvrđeni kandidat zakona očuvanja nosi identitet i formulu, a potpunost baze zahtijeva zaseban dokaz.

| Komponenta | Stanje migracije i sljedeći uvjet |
| --- | --- |
| DRNAS SAT | Postojeća C++ jezgra i RUP kalkulacija. Preostaje prenijeti omotač provjere DIMACS-a, modela i postupaka dokaza na zajednički MathPhy ugovor. |
| MATH i AR07 | C++ provjerava polinomske relacije i zakone očuvanja te traži polinomske invarijante. Za potpunost AR07, racionalne invarijante i funkcionalnu neovisnost trebaju zasebni certifikati. |
| GENESIS, NEMESIS i NHC | Nativna ruta ima pretragu, racionalne svjedoke i provjeru. Ostali moduli i dokazna memorija zadržavaju postojeće ulaze kroz integrirani CORE. |
| Navier–Stokes | C++ pokriva opisanu Fourierovu klasu. Za NS60–63 slijedi prijenos projekcije, egzaktnog reziduala, vremenskih ograda i neovisnih testova svake metode. |
| Yang–Mills | Dio postojećih izračuna je nativan. Migracija treba vezati precizan diskretni model i numeričke tolerancije uz pojedinačni izlaz. Kontinuumska tvrdnja treba zaseban certifikat. |
| Upravljač i kampanje | Registrirani C++ moduli izvršavaju se iz zajedničkog Python ulaza. Za prijenos kampanja u C++ treba sačuvati ugovor cilja, kontrola, ponavljanja, budžeta i izvora dokaza. |

Pri migraciji modula usporedi izvornu i C++ rutu na pozitivnim, negativnim i otvorenim slučajevima. Provjeri da se certifikat može ponoviti nad izvornim objektom te da promjena pretpostavke ili svjedoka mijenja ishod gdje to matematika zahtijeva.

## HO05 — egzaktna Weylova algebra

`mathphy / weyl_product` računa Moyalov produkt dvaju realnih polinoma, s realnim i imaginarnim dijelom izlaza. `mathphy / weyl_powers` generira sve operatorske potencije zadane realne Hamiltonove funkcije od 1 do 12 (ako resursi dopuštaju). Eksponenti su fiksno [X,P,hbar,g]; hbar i g su središnji formalni parametri. Primjer ulaza je `runtime/developer_kit/examples/weyl_ho05.json`.

Generator koristi diferencijalni razvoj, a auditor zasebnu monomsku kontrakciju, provjeru svakog člana rekurzije i nestanak komutatora. SHA-256 veže certifikat uz izvorni zahtjev. Riječ je o egzaktnim formalnim identitetima, ne dokazu spektra, domena neograničenih operatora niti znanstvene originalnosti. Granice su 12 potencija, ulazni stupanj 8, najviše 4096 članova u međurezultatu i zajednički rok; otvoreni slučajevi nisu dokaz nepostojanja relacije. Potraga za općim centralizatorom izvan potencija Hamiltonijana ostaje zaseban razvojni zadatak.

## HO06 — potpuna ograničena pretraga Weylova centralizatora

`mathphy / weyl_centralizer` prima `hamiltonian` i `max_degree` (1–6). Traži sve realne racionalne polinomske simbole Q u X,P,hbar,g koji komutiraju s H, modulo središnjih polinoma Q[hbar,g]. Granica je ukupni stupanj u sve četiri varijable. Generator ne pretpostavlja da je Q potencija H: izgradi matricu komutatora na svim nesredišnjim monomima i izračuna jezgru. Auditor zasebnom monomskom kontrakcijom i rijetkom eliminacijom provjerava rang slike, nezavisnost svih vektora i nulti komutator; dimenzijska jednakost rang + dimenzija = broj monoma dokazuje potpunost u tom prostoru. Nulta dimenzija isključuje samo nesredišnje polinome u tom opsegu. Ne dokazuje potpunost racionalnih, nepolinomskih, višemodnih ni analitičkih operatora; posebne vrijednosti parametara mogu imati više simetrija. Ograničenja resursa ostaju UNKNOWN.
