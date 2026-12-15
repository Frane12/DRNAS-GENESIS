# CORE HARMONIC-COST07

Zajednički numerički test geometrije vrtloga, tlaka i disipacije na istim putanjama. Nastavlja [zapis o ponderiranom budžetu](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7727471521) i [izvod za tlak](../../findings/FIELD-PRESSURE-STRETCH-EVOLUTION.md). Izolirana dijagnostika, bez promjene aktivnog NS-SAT posla, dokaznog registra ili statusa regularnosti.

## Reprodukcija

U ovom direktoriju uz Python 3.11 ili noviji, NumPy 2.3.5 i SciPy 1.17.0 pokreni

```bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for run in low low_fine low_step; do
  python flow.py "$run" out
  python lanes.py "out/$run" geometry & geo=$!
  python lanes.py "out/$run" pressure & pres=$!
  python lanes.py "out/$run" dissipation & diss=$!
  wait "$geo"
  wait "$pres"
  wait "$diss"
done
python audit.py out/low out/low_fine out/low_step
python compare.py out low low_fine low_step
```

Dodatni lokalni slučajevi su base, space, time, fine, planar, low_ref i low_check. GitHub Actions unaprijed odvaja tri slučaja hold36, hold48 i hold_dt s dvostrukom amplitudom z-ovisne komponente. Uspoređuju se mreže 36³ i 48³ pri istom koraku te dva koraka na 36³. Za svaki slučaj evolucija se računa jednom. Tri posla analiziraju iste spremljene koeficijente i potvrđuju SHA-256 prije usporedbe. Kontrole oba predznaka utjecaja tlaka koriste dva poznata egzaktna polja. Nema uvjeta da test mora dati rast, zaustavljanje ili određeni broj prijelaza.

## Što se mjeri

Neforsirani nestlačivi periodički Fourier–Galerkin na [0,2π)³, prostorni prosjeci, početno u=(sin y, ε sin(z+0.2), sin x). RK4, kockasti rez |kᵢ|≤M, 3M<N, bez nultog moda. Kvartične dijagnostike koriste 4(M+1) točaka po osi i puni kvadratni izvor tlaka. Pozitivni i negativni dijelovi lokalnih gustoća računaju se uzorkovanjem. Poredak matrice je Aᵢⱼ=∂ⱼuᵢ. Za ω=curl u, S=sym A, E=⟨|u|²⟩/2, Y=⟨|ω|²⟩, X=⟨|Δu|²⟩ i P=⟨ω·Sω⟩ vrijedi E′=−νY i Y′=2F s F=P−νX.

- Geometrija daje oba dijela lokalnog istezanja, ⟨|Sω|²⟩ i viskozni doprinos V u P′ s uključenim ν.
- Tlak daje Bp=−⟨ω·Hess(p)ω⟩ iz Δp=−tr(A²). To je doprinos promjeni P. Globalni rad tlaka u E′ jednak je nuli.
- Disipacija izravno računa E, Y, X, F, X′ i P′ iz projicirane desne strane. Posebno je prikazan R=P′−⟨|Sω|²⟩−Bp−V zbog Galerkinove projekcije. Taj ostatak nije novi fizikalni član.

Za a=0.1 prate se prvi prijelazi Y+a s L=2^n(Y(0)+a) na 2L i završni dio od posljednjeg dodira L. Koriste se kubni Hermiteovi interpolanti E i Y s derivacijama iz desne strane, linearna interpolacija dijagnostika na rubovima i Simpsonova kvadratura. Prijelazi su procijenjeni. Mogući dodatni prijelazi unutar koraka nisu isključeni. Ponderirani trošak provjerava se i trapeznom sumom prema padu E. Usporedba s pragom unutar numeričke pogreške ostaje neodlučiva. Podaci iz više rezolucija nisu neovisni fizički primjeri.

## Uvjetna ograda

Na završnom dijelu [s,b] vrijedi L−a≤Y≤2L−a. Uz L>a i H=[F(s)]₊+∫ₛᵇ[F′]₊dt vrijedi F≤H te L=2∫ₛᵇ F dt≤2H(b−s). Za Kₙ=H/[L(L−a)] slijedi

**ΔEₙ ≥ ν(L−a)(b−s) ≥ ν/(2Kₙ).**

Za glatko rješenje F′=⟨|Sω|²⟩+Bp+V−νX′. U konačnoj projekciji treba dodati R. U numeričkom izvještaju H, K i donja granica samo su procjene.

Kad bi se za iste početne podatke neovisno o budućem maksimumu dokazalo Kₙ≤C(n+1), slijedila bi tražena harmonijska ograda. Dovoljno je i za beskonačno mnogo disjunktnih blokova m≤n<2m dokazati Σ Kₙ≤Cm², uz isti C. Cauchy tada daje Σ ΔEₙ≥νm²/(2Σ Kₙ)≥ν/(2C) po bloku, protivno konačnoj raspoloživoj energiji. Takva apriorna kontrola za proizvoljne podatke ostaje otvorena. Negativna skalarna kontrola Y=(1−t)^(-1/2), E=2ν√(1−t) zadovoljava energetsku bilancu uz beskonačno mnogo udvostručenja s konačnim ukupnim padom energije. Nije rješenje NS. Nema zaključka o univerzalnoj regularnosti na R³.

## Lokalni pilot od 15.12.2026.

U [tablici rezultata](pilot.json) nalazi se deset evolucija s ukupno 1530 stanja i 15 procijenjenih prijelaza uz ponavljanje istih ulaza pri različitim rezolucijama. Za svaki ulaz pokrenut je isti trostruki pregled. Izvorni referentni main bio je 2ae4d1f264c8ad3110e77efdbd6e4703ce40bc6e.

Pri ε=0,10, ν=0,0025, N=72 i dt=0,0125 procijenjeni prijelazi Y+0,1 redom nastupaju u t=2,135536 i 3,803179. Padovi kinetičke energije su 0,00734675 i 0,01306999, omjer 1,7790. Drugi pad mijenja se za 0,000957 % između 60³ i 72³ pri istom dt. Promjena drugog pada na 36³ uz prepolovljeni dt i korak spremanja iznosi 1,56·10⁻¹¹. To nisu stroge granice pogreške.

Na 72³ tijekom drugog prozora ∫Bp≈0,002918 uz oba lokalna predznaka u vremenu, ∫R≈−0,00007455. Vršni |R| na [0,4] pada od 0,001717 na 60³ do 0,0004602 na 72³. Najviši dio spektra s max |kᵢ|≥0,8M sadrži do 0,697 % veličine X na 72³. Apsolutni defekt integralne bilance E na [0,4] iznosi 5,31·10⁻¹². Za drugi prozor vremenska procjena ponderiranog troška premašuje prag za samo 4,62·10⁻¹¹, manje od razlike kvadratura oko 2,40·10⁻⁸. Stroga pozitivna razlika nije razlučena. Dva prijelaza ne mogu odrediti asimptotski zakon. Iduća neovisna provjera mijenja ε na 0,20.
