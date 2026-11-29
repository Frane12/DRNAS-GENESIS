# DRNAS GENESIS 0.18.0 — Causal Memory Engine

Kumulativna nadogradnja lokalnog paketa 0.17.0, postojeći moduli sačuvani. Nova ruta `causal` u zajedničkom run_all.py. Bez izmjena native CORE-a ili GitHuba.

## Reprodukcija

```
cd DRNAS_GENESIS_0_13
python benchmark_causal.py
python run_all.py causal example_causal.json --seconds 10
python run_all.py causal example_causal.json --audit certificate_causal.json --seconds 10
```

Python 3, za simboličke kontrole SymPy. Novi solver i auditor koriste samo standardnu biblioteku za racionalnu aritmetiku. Dispatcher ograničava zidno vrijeme; budget ograničava broj parova izvor-događaj. Maksimalno 128 izvora i 128 događaja. Nema formalnog jamstva trajanja pojedine racionalne operacije; preporučeno koristiti dispatcher. 

Model: u=t-x, v=t+x, ds²=-Omega² du dv, Box U=-S. Uz nultu retarded povijest, 4 U_uv=Omega² S, pa je U=1/4 integrala densitiziranog izvora po kauzalnom pravokutniku u'<=u, v'<=v. Ulaz čine racionalni pravokutni separabilni pulsevi: box ili glatka težina 30 s²(1-s)² na 0<s<1, amplituda i neovisna oznaka kanala. Box rubna lokalna vrijednost definirana je kao nula; distribucijski odziv ne ovisi o vrijednosti na rubu. Izvor može biti predznačen. Solver koristi egzaktni polinomski primitiv; auditor koristi egzaktno Booleovo kvadraturno pravilo (stupanj 5) i zasebnu evaluaciju polinoma. Dijele validaciju i format. Svaki certifikat vezan je SHA-256 na ulaz. Prikaz pojedinačnih doprinosa otkriva i slučaj poništavanja ukupne memorije. 

79/79 razvojnih zadataka (uključuje 32 svježa racionalna primjera s parovima transformiranih koordinata), 79/79 izmijenjenih certifikata odbijeno. Dodatno dvije simboličke nulte rezidualne kontrole, tri negativne kontrole ulaza/budžeta/veze s ulazom. Transformacije su translacije i Lorentzovi boostovi u null koordinatama s međusobno recipročnim skaliranjem. Izvori se transformiraju zajedno s koordinatama. 

Zakrivljeni kontrolni primjer: sigma=ln Omega=P(u)P(v)/2, P(s)=10s³-15s⁴+6s⁵ za s u [0,1], izvan intervala 0 ili 1. U=2sigma; stvarni Riccijev skalar 2D metrike zadovoljava Box U=-R i Omega² R=4P'(u)P'(v). Simbolički izračun iz Christoffelovih simbola u unutrašnjosti pulsa. Nije samodosljedno rješenje gravitacijske dinamike. 

Ograničenja: 1+1 bezmasena skalarna jednadžba na propisanoj konformalnoj pozadini; bez kvantnog stanja, 3+1 gravitacije, Greenovih repova, punog tenzorskog transporta unutar memorije ili povratnog djelovanja. Oznake R/W samo su kanali zadanih izvora osim posebne Riccijeve 2D kontrole; nisu proizvoljne stvarne komponente zakrivljenosti. Pravila, izvorne obitelji i kontrolu definirao je autor prototipa, ne autonomna teorijska sinteza. Testovi su razvojni i sintetički. Novi otvoreni problem dodan je ručno u katalog.
