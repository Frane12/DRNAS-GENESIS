# FT30-GND09 — segmentirana rezidualna ograda s adaptivnim korakom
11.12.2026. | nastavak FT30-GND08 (10cedebdda8bc891a15de6605248be94b2f8bff6). Analitička ograda i plivajući periodički Fourier-Galerkin pokusi, ne egzaktni intervalni certifikati. R³ UNKNOWN.

## 1. Izvod
Na svakom segmentu duljine h neka je p solenoidalni Taylorov polinom, R=p_t-QP(p×curl p)-νΔp, e=u-p. Iz energetske bilance GND08 slijedi D⁺||e||₂≤S||e||₂+||R||₂, gdje S≥sup_x,t λmax(-sym∇p). Stoga ako r_j omeđuje pogrešku na početku segmenta:
r_{j+1}=exp(S h)[r_j+Σ||R_k||₂ h^(k+1)/(k+1)].
Novi polinom počinje iz vlastitog krajnjeg stanja p(h), NE iz budućeg DNS polja. r i ograda pogreške putanje z prenose se bez resetiranja. Kod filtrirane putanje za z dovoljno je L≥sup λmax(sym∇(G*p)) (jednostrana Lipschitzova konstanta, iz integriranja duž ravnog segmenta između dviju točaka na periodičkom pokrovu). Zadržavamo GND08 chord/rezidualnu ogradu putanje i q.
Za pooštravanje S i L: za simetrični periodički tenzor H(x), maksimum λmax(H(x)) doseže se u x*, uz fiksni jedinični smjer v*. Gradijent skalara v*^T H(x)v* u x* je nula. Na uniformnoj mreži m³ na [0,2π]^3 najbliža točka udaljena je ≤√3π/m. Taylor daje
sup_x λmax(H) ≤ max_grid λmax(H)+ (3π²/(2m²)) Σ_k |k|² ||Hhat_k||_F.
Ovo je analitička ograda prostorne diskretizacije; računska evaluacija još nije s usmjerenim zaokruživanjem. Za H=±sym∇p_0 (ili filtrirani p_0) koristimo m=2N te ostatak vremenskog polinoma omeđujemo zbrojem Fourierovih normi gradijenata koeficijenata puta h^j. Uzimamo minimum s prethodnom valjanom l1 ogradom. S,L imaju jedinicu T^-1; r brzina, z duljina.
Adaptivni postupak bira najdulji dopušteni segment (među preostalim maksimalnim brojem koraka, njegovom polovicom, četvrtinom i jednim korakom) čiji novi doprinos exp(S h)Σ||R_k||₂ h^(k+1)/(k+1)≤10^-8. Stara pogreška se i dalje amplificira; prag nije ograda ukupne pogreške niti dokaz dugoročne stabilnosti. Ako minimum ne prolazi, postupak mora stati.

## 2. Stvarno izvršeni pokusi
Osam pokretanja, 8112 uzoraka uključujući ponavljanja. Puna nelinearna periodička Fourier-Galerkin NS, strogi 2/3 rez, GND08 seed20261213, 24 čestice seed42, l=.30, polinom reda6, korak referentne putanje .005, nezavisna RK4 evaluacija .0025. Random ν=.08 H=.2; TG ν=.02 H=.25. Prag η=.1. Nema novog neovisnog početnog polja u ovom ciklusu. Segmenti birani bez budućih DNS podataka; DNS koristi se za evaluaciju.
| slučaj | N | segment / metoda | r(H) | medijan eps(H) | odzivi s kandidatom gornjeg kraja / uzorkovani |
|---|---:|---|---:|---:|---:|
| random |24|.05 l1|3.800177|431.59058|1/23|
| random |24|.05 jednostrana|4.17035e-5|.14058429|18/23|
| random |32|.05 jednostrana|1.47493e-4|.14476039|18/23|
| random |24|.025 jednostrana|1.01145e-7|.09112424|19/23|
| random |32|.025 jednostrana|2.79397e-7|.08161807|19/23|
| random |24|adaptivno|1.01145e-7|.09112424|19/23|
| random |32|adaptivno|2.79397e-7|.08161807|19/23|
| TG |24|.05 jednostrana|3.28095e-9|.00627606|1/2|
Oba adaptivna pokusa odabrala su 8 segmenata duljine .025. Rezultati identični odgovarajućim fiksnim .025 kontrolama. Za random isti skup 19 čestica ima gornji kraj na obje mreže: 1,2,3,4,6,7,9,10,11,12,13,14,15,16,18,19,20,22,23. Svaki je prvi uzorkovani DNS odziv u izračunatom intervalu (nije dokaz stvarnog prvog odziva numeričke trajektorije bez intervalne aritmetike). 0/8112 opaženih kršenja krajnje ograde uz toleranciju 1e-10. TG 22/24 bez odziva prema ogradi, jedan od dva uzorkovana odziva dobiva gornju granicu. N24 prethodna GND08 nesegmentirana r(H)≈1.61e17, N32≈3.71e25; novi postupak daje višestruko užu procjenu na istoj skali i horizontu. Najveća stvarna razlika q reference i evaluacijskog RK4 za adaptivni N24/N32 2.71e-9/4.61e-9; sama mala razlika nije certifikat. Medijan z(H) .0007123/.0006354, dominantni doprinos završne ograde je putanja, ne brzinsko polje. Nema neovisne promjene dt, novih viskoznosti, intervalne aritmetike, punog kontinuumskog reziduala ili zasebne native Core provjere.

## 3. Reprodukcija i kontrolna točka
DRNAS_FT30_GND09_adaptive_response.zip, 322816 bytes, 27 stavki, CRC PASS, SHA256 567caf99b0f177e620902e60675689c9921a65b6fa4c5429dad3047845e4ab57. Sadrži segmented.py, adaptive.py, osam JSON/NPZ parova, logove i audit.json (8112 uzoraka). Primjer OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python adaptive.py 24 .08 random .3 .2 6 .05 --sharp --adaptive; ponoviti za 32. Fiksni: python segmented.py 24 .08 random .3 .2 6 .05 --sharp; bez --sharp za l1 kontrolu; .025 za kraće segmente. Binarni ZIP lokalno isporučen, nije prenesen u GitHub. Sljedeće: zamijeniti linearni referentni segment višerednom putanjom, kontrolirati zaokruživanje, provjeriti puni rezidual i q na novim neovisnim početnim uvjetima/skaliranju. Globalna regularnost R³ otvorena.
