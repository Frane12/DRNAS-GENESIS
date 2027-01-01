# Egzaktno proširenje periodičke klase na |A| ≤ 1/20

Nastavak neovisnog second-Picard certifikata 5412cad. Isto početno polje pune tri osi, d=1, u0 = A(sin y, sin z, sin x−cos x sin y), nu=1/10, torus 2pi-periodički. Potvrđena cijela familija |A|≤1/20 uz proizvoljnu glatku srednjenultu solenoidalnu perturbaciju norme X^-1 ≤ 109136146550199255184/10^24. Nije globalni R³ dokaz. Bez trošenja dodatne 3/4 D3 rezerve.

## Što smo promijenili

Prijašnji pokušaj uniforme Amax=1/20 na T=7 ostao je UNKNOWN jer bootstrap eta=.005 i Young koeficijent beta=.0475 pregrubo ograničavaju error. Ne mijenjamo ni polje ni analitički drugi Picard v=v1+v2, Fourier residual, prag small-data ni aritmetiku, nego samo legalni error comparison.

Za stvarni error w=u−v: E=X^-1(w), D=X^1(w),
E'+nu D <= R+2 V sqrt(E D)+E D.
Pod bootstrap E≤eta=1/50=.02, uz beta=3/40=.075,
2V sqrt(ED) <= beta D + (V²/beta) E.
Stoga **E'+(1/200)D <= R+(V²/beta)E**. Ostaje striktno pozitivan koeficijent 1/200=.005, koji je potreban za continuation i nije uklonjen. Ovo je Young-ova procjena error jednadžbe, a ne korištenje rezerve 3/4 D3.

Na svakom slabu duljine dt=1/200, E_next <= (E_prev+dt R_upper)/(1−dt V_upper²/beta); provjera E_next < eta na svakom slabu zatvara first-exit bootstrap. Poslije T, ako X^-1(v(T))+E(T)<nu, small-data kriterij iz prethodnog rada dovršava globalnu glatkost torusa. Koeficijent beta se koristi samo za error comparison; preostali pozitivni D jamči ∫||grad u||∞ konačan do T na glatkom prefiksu.

Uniformna provjera grupira Fourier koeficijente po (k,stupanj A) tako da ista gornja residual and norm ograda vrijedi za svako A u [-1/20,1/20]; kompletnu signed cancellation unutar stupnja zadržava, različite stupnjeve zbraja sigurnom trokutnom nejednakošću. Svi izlazni modovi su uključeni, nema numeričkoga cutoffa. Kod koristi racionalne koeficijente Pi i outward BigInt intervale 10^-24; isti rigorozni Taylor s geometrijskim repom za exp, intervali nad CIJELIM vremenskim slabom, ne samo čvorovima.

## Rezultati

| Početna klasa | T | approx norm upper | error upper | terminal upper | status |
|---|---:|---:|---:|---:|---|
| A=1/20 | 7 | 0.091290541 | 0.008691143 | 0.099981684 | PASS |
| uniform Amax=1/20 | 7 | 0.095967152 | 0.009589046 | 0.105556198 | UNKNOWN |
| uniform Amax=1/20 | 8 | 0.086402195 | 0.011366737 | 0.097768932 | PASS |

Na T=8 terminal upper numerator=97768931287210826290502, denominator=10^24; exact comparison < 1/10. Max E=.011366736498175729<.02. Maksimalni amplification bound K=10.221492985199687 (decimal prikaz); cijeli BigInt radius=109136146550199255184/10^24. Tube upper=98884465643605413145244/10^24<.1. Tube error remains <eta. Tako dokaz obuhvaća svako glatko početno polje u0(A)+w0, |A|≤1/20, X^-1(w0)≤certificirani radius, mean-zero, div w0=0, bez ograničavanja smjera ili spektralne strukture w0.

Certifikacija je neovisna o mreži i uključuje cijelu periodičku putanju, ne samo jedan predstavnik amplitudnog parametra. Amax proširen s 1/24 na 1/20 (20% veća amplituda). Originalni A=1 ostaje UNKNOWN za globalnu regularnost; početni jet exact Z(0)=1, Z'(0)=0, Z''(0)=303/400 ponovno uključen. T=7 uniform UNKNOWN znači samo gornja granica ne daje ulazak do tog vremena, nije neregularnost. Scope periodički unforced T³, opći finite-energy NS na R³ GLOBAL OPEN.

Reproducibility: node optimized_entry_1over20.js; raw output optimized_entry_1over20.json; code same analytic residual generator with updated bootstrap parameters, 3 independent trials. All threshold decisions BigInt. The verifier is auditable arithmetic, not formal Lean proof.
