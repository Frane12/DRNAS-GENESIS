# CORE-FLUID01 reprodukcija

## 0.41.24-candidate

Dodat je neobvezni izlaz `lyapunov_energy_budget` iz već prihvaćenih punih scalarnih panela. On ne mijenja prvi-dodirni kriterij i ne provjerava PDE provenijenciju. Core također ne audita parnu kompresiju, materijalni tlačni rad ni tlačno-vrtložni, modalno-fazni ili normalizirani enstrofijski proračun; predznak tlaka ili lokalne viskozne pretvorbe ne pretpostavlja se.

[Plan otvorenih obveza](roadmap.json). CI na točnom PR headu treba potvrditi kompatibilnost; u ovom integracijskom ciklusu nisu pokrenuti novi Core testovi, scalarni audit ili DNS.


[Nalaz, formule, statusi i granice](../../findings/CORE-FLUID01.md).

Iz korijena repozitorija:

```sh
python3 migration/check_ns_residual.py -v
python3 research/navier_stokes/teorija_polja/evidence/CORE-FLUID01/verify_evidence.py --rebuild
python3 drnas.py --file runtime/developer_kit/examples/ns_fluid_frontier.json --out state --seconds 180
python3 research/navier_stokes/teorija_polja/evidence/CORE-FLUID01/continue.py --out state --seconds 240
```

Ponovljeni poziv `continue.py` nastavlja istu obvezu. Ograde su uvjetne na pune norme. Domena izvornog numeričkog panela je T³. `METHOD_STAGNATION` ostavlja otvorenu razvojnu obvezu; nema automatskog teorema.

Za ponovno izvođenje dodatnih numeričkih kontrola (NumPy, plivajuća aritmetika):

```sh
python3 research/navier_stokes/teorija_polja/evidence/CORE-FLUID01/dns_reference.py research/navier_stokes/teorija_polja/evidence/CORE-FLUID01/validation/new_case.json 16 .0025
python3 research/navier_stokes/teorija_polja/evidence/CORE-FLUID01/dns_reference.py research/navier_stokes/teorija_polja/evidence/CORE-FLUID01/validation/new_case.json 16 .00125
python3 research/navier_stokes/teorija_polja/evidence/CORE-FLUID01/dns_reference.py research/navier_stokes/teorija_polja/evidence/CORE-FLUID01/validation/new_case.json 24 .00125
```

`gnd11_reference.py` je neizmijenjeni izvor #360, SHA256 `9564b9d0b2c9e07799aa9d776b36d9e8b7b44d3279195b6ab0fdd987ac6c46e7`. Originalni reprodukcijski ZIP SHA256 `e549affa680e96c3cc45b5df06e499346642697ee96a20ee2a81c1ebf3564fa6`. Ugrađeni `dns_reference.py` je drugi solver iz tog arhiva. Sve izvorne reference reproducirane su identično kroz kanonski JSON. Generator nije intervalna DNS.

Pregledani povezani arhivi: GND19 `103b182feed549430eeaa0a99d0b8b62c2832201550e558b75a53b834f307c56`; ENERGY_CLOCK08 `ab543c6e4c0450ff4214d78da5e4ba09d94b7eb444d662b1e23e5005b4f2a03d`; FT31 hash i puni audit u susjednom direktoriju FT31. Kopija tuđeg nalaza u planu nije neovisna revalidacija.
