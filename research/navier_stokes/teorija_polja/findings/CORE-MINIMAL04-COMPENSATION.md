# CORE-MINIMAL04 — Dopuna teorije: potpisana geometrijska kompenzacija (13.12.2026.)

P0 #424. Ova dopuna nadograđuje MINIMAL02–04 i povezuje ih s COMPOSITE54, NEAR35–37 i FIELD-PRESSURE-STRETCH-EVOLUTION. Nije zatvoren reducirani model, intervalni certifikat ni dokaz globalne regularnosti.

## 1. Egzaktni sloj

Za glatko solenoidalno visokopropusno polje w=Hu, f=(w·grad)w−H[(u·grad)u], S=sym grad w, Ω=skew grad w, p_H=Hp, materijalna evolucija glasi D_w S=−S²−Ω²−Hess p_H+νΔS+sym grad f. Betchov: P=−(4/3)∫tr S³. Za svaki vremenski interval [a,b] unutar glatke putanje vrijedi P(b)−P(a)=B_self+B_p+B_ν+B_H, gdje B_j(a,b)=∫_a^b A_j(s)ds i

- A_self=4∫tr(S⁴+S²Ω²)
- A_p=4∫tr(S² Hess p_H)
- A_ν=8ν Σ_i∫tr(S(∂_i S)²)
- A_H=−4∫tr(S² sym grad f)

Transport u kontinuumskom prostornom integralu nestaje; u diskretnoj kvadraturi mjeri se posebno. Prvi dio A_self je nenegativan, drugi nepozitivan; ni ukupni A_self ni preostali članovi nemaju unaprijed nametnut znak. Tlak ovdje redistribuira deformaciju, nije izvor izravne disipacije ukupne kinetičke energije. Viskozna disipacija energije i enstrofije jest nenegativna, no A_ν je doprinos derivaciji kubnog invarianta i ne mora biti negativan.

## 2. Dinamički koeficijent i stvarna dokazna obveza

Ako B_self(a,b)>0, definiraj Θ_K(a,b)=−(B_p+B_ν+B_H)/B_self. Tada ΔP=B_self(1−Θ_K). Θ≥1 je dovoljan i nužan uvjet za ΔP≤0 na tom intervalu uz B_self>0; nije kriterij regularnosti niti nužno trenutni pad P. Za B_self≤0 ili blizu nule koristi potpisani aditivni budžet bez dijeljenja.

Neka D=νQ_H, R=P−D i A=Σ_j A_j. Egzaktno, za t≥a,
∫_a^t R(s)ds=(t−a)P(a)+∫_a^t(t−s) A(s)ds−∫_a^t D(s)ds.
Ekvivalentno (t−a)R(a)+∫_a^t(t−s)(A(s)−D'(s))ds. Ovaj identitet povezuje kubnu kompenzaciju s MINIMAL02 ciljem: kontrolirati supremum svih potpisanih prefiksa na [0,T), apriorno u početnim normama, ν,K,T, bez pretpostavljanja sup H¹ ili drugog kriterija regularnosti. Prozor na kojem Θ≥1 sam ne zatvara taj cilj. Za intervalne procjene nužno je obuhvatiti početni P ili R, vremenski ponder, disipaciju, prelaske pragova, obnovu iz ostalih skala i sve prefikse. Nema univerzalnog dokaza Θ≥1 ili konačnog budžeta.

## 3. Izvršeni DNS (izvorni CI run 49146805904)

T³, periodički Fourier–Galerkin, RK4, strogi 2/3 rez, E0=1, T=.2. A24/A32/A32fine seed8124, ν=.01, dt=.005/.005/.0025; B32 seed8125, ν=.002, dt=.0025. 4/4 DNS poslova PASS; 12 kombinacija putanja i K, ne 12 neovisnih putanja. Prvo pokretanje 49146674850 palo na skalarnoj FFT osi pri izračunu Hessiana; ispravak commit 23b87e41121aca61c290be6ae4647cee60fef021, bez promjene uvjeta ili tolerancija.

| Run | K | B_self | B_p | B_ν | B_H | B_transport (diskretno) | Θ (bez transporta) |
|---|---:|---:|---:|---:|---:|---:|---:|
| A24 | 2 | 94.19553 | -41.59169 | -2.11431 | -34.25289 | 0.003078 | 0.827628 |
| A24 | 4 | 62.31867 | -25.14882 | -1.25459 | -27.95001 | -0.002930 | 0.872185 |
| A24 | 6 | 10.95780 | -2.11862 | -0.07144 | -8.40683 | -0.018022 | 0.967064 |
| A32 | 2 | 98.37849 | -57.51198 | -4.63457 | -8.75159 | 0.002954 | 0.720667 |
| A32 | 4 | 65.97439 | -39.18094 | -3.37384 | -6.25458 | 0.003272 | 0.739823 |
| A32 | 6 | 12.58151 | -6.75208 | -0.55754 | -3.10254 | 0.001334 | 0.827577 |
| A32fine | 2 | 98.37669 | -57.51096 | -4.63480 | -8.75037 | 0.002953 | 0.720660 |
| A32fine | 4 | 65.97284 | -39.18009 | -3.37403 | -6.25357 | 0.003270 | 0.739815 |
| A32fine | 6 | 12.58055 | -6.75168 | -0.55757 | -3.10201 | 0.001331 | 0.827567 |
| B32 | 2 | 107.47062 | -59.60582 | -1.08477 | -12.19524 | -0.012590 | 0.678193 |
| B32 | 4 | 72.49981 | -40.50609 | -0.78987 | -10.56810 | -0.012499 | 0.715368 |
| B32 | 6 | 16.80905 | -9.11117 | -0.15492 | -4.30663 | -0.006083 | 0.807465 |

Svi 12/12 uzorkovani integrali B_p,B_ν,B_H negativni; B_self pozitivan. Θ je dijagnostika, ne ograda. Nijedan od ovih 12 Θ nije dosegnuo 1; kubni P porastao je na svakom promatranom punom intervalu prema zbroju diskretnih doprinosa. A32fine K2: tlak kompenzira 58.46% B_self, svi trije kanali oko 72.07%; P ipak raste. Na K6 uzorkovani maksimum potpisanog HHH prefiksa od početka jest nula u sva četiri slučaja, uz B32 pozitivni integral 0.02370126; to ne znači univerzalnu nepozitivnost.

Max strain residual 5.3290705182007514e−14; max cubic budget defect 1.1368683772161603e−13; max direct eigenvalue residual 5.684341886080802e−14. To su algebraički reziduali na diskretnim poljima, ne pogreške kontinuumskog rješenja. A32/A32fine blisko vremensko slaganje; razlika A24/A32 značajna, prostorna konvergencija nije uspostavljena. Pojedinačni kubno-derivacijski integrali sadrže kvartične produkte i mogu aliasirati; transportni defekt je nenula. Sljedeća provjera mora koristiti podstavljenu Fourierovu kvadraturu za pojedinačne doprinose, iste početne modove i nezavisne/adversarijalne ulaze. Ne zaključivati univerzalni znak tlaka iz ovog uzorka.

Native CORE status pri zapisu: IN_PROGRESS, rezultat nije još dostupan. Glavni PDF 3.0 nije mijenjan.

Izvori: [CI run](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49146805904), [kod](../../../challenges/core_minimal04_strain.py) (kanonska putanja research/challenges/core_minimal04_strain.py), [MINIMAL04](CORE-MINIMAL04.md), [MINIMAL02](CORE-MINIMAL02.md), [MINIMAL03](CORE-MINIMAL03.md).
