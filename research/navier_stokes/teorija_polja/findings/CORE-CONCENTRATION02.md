# CORE-CONCENTRATION02 — razlučivanje koncentracije i predznačene kritične memorije
13.12.2026. Privremeni audit 11/12 završenih poslova; 11/11 tail screen PASS. R³ OPEN. Izvor: https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49162247067 ; workflow commit dc2f2e001da6c9dcf015e41d94a5629729d26699. Povezano: CORE-COMPOSITE-BRIDGE03, CORE-MEMORY-CLOCK05, RAW-FEEDBACK39, P0 #424. CONCENTRATION01: 7/7 računalno uspješnih, 0/7 tail screen PASS; ne prihvatiti kao konvergirane.

## Egzaktni identitet
E=||u||²/2, A=||u||_{Ḣ^{1/2}}²/2, Z=||curl u||²/2, B=||u||_{Ḣ^{3/2}}²/2. E'=-2νZ, A'=Pcrit-2νB. Γ=(Pcrit-149νB/84)/(ZA), D=(19ν/84)(B/A-Z/E)≥0 iz BE≥ZA. Za nenulto glatko rješenje M=log(A/A0)-(19/168)log(E/E0), M'=ΓZ-D. To je egzaktno knjigovodstvo, ne neovisna a priori ograda. Cilj ostaje sup M≤C_T iz početnih podataka i ν, ne iz buduće norme A.
Za normaliziranu spektralnu energijsku mjeru μ, BE-ZA=(E²/2)∫∫(r-s)²(r+s)dμ(r)dμ(s). D je momentni spektralni deficit, ne lokalna fizička gustoća disipacije.

## Metoda
Neforsirani T³=[0,2π]³, normaliziran prostorni prosjek E0=1, rotacijski Leray-projicirani puni Fourier–Galerkin, RK4, strict 3|k_i|<N. Izvorno kompaktno polje curl potencijala (raw) i zasebno filtrirano polje (smooth), množitelj exp[-|k|²/(4λ)²] prije normalizacije. Raw T=.02/λ^(5/2), smooth T=.04/λ^(5/2). Tail screen max_t B_{max_i|k_i|≥N/4}/B<.001 na uzorcima; nije rigorozna pogreška kontinuuma. Vrijeme i mrežu refinirati zasebno. Filter mijenja početni podatak; ne uspoređivati kao isto rješenje.

## Provjereni logovi (11/12)
| profil | N | λ | ν | znak | koraci | max Γ | max M | max tail B | replay error |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| raw |160|1|.001|+|12|.006925022505|.000901461168|3.427614e-4|2.031e-9|
| raw |160|1|.001|+|24|.006925022505|.000901461168|3.427614e-4|5.076e-10|
| raw |192|1|.001|+|24|.006924929410|.000901445378|8.067199e-5|5.076e-10|
| smooth |48|1|.001|+|24|.035035082628|.004073766681|3.900083e-8|7.689e-9|
| smooth |48|1|.001|+|48|.035035082629|.004073766681|3.900083e-8|1.922e-9|
| smooth |64|1|.001|+|48|.035035058670|.004073764881|1.929749e-11|1.922e-9|
| smooth |96|2|.001|+|48|.047673985167|.003897973213|2.694427e-8|1.731e-9|
| smooth |128|2|.001|+|48|.047673970976|.003897972644|1.354350e-11|1.731e-9|
| smooth |128|4|.001|+|48|.068342608708|.003966447348|4.595758e-5|1.703e-9|
| smooth |96|2|.001|-|48|-.012294376376|0|3.041455e-8|4.066e-10|
| smooth |96|2|.02|+|48|.005530059438|0|2.378227e-8|3.844e-9|

Pending smooth 192³ λ4 job 151233618107; ne imputirati. Raw 160→192 matched dt Δmax M=1.579e-8; smooth λ1 48→64 Δ=1.800e-9; smooth λ2 96→128 Δ=5.683e-10. Max observed energy nonlinear defect 3.109e-15, critical algebra defect 3.020e-14, trapezoid replay defect 7.689e-9. All are sampled floating-point diagnostics.
Signed integrals: smooth 64 λ1 ∫ΓZ=.004082595092, ∫D=.000008832134; 128 λ2 .003903777264, .000005806351; 128 λ4 .003970551530, .000004105885. Reverse λ2 final M=-.002298650182; ν=.02 final M=-.000538482190 despite max Γ positive. D alone does not dominate positive transfer in forward cases. Negative-control evidence retained.

## Interpretacija i sljedeći korak
Γ grows with concentration; max M nearly unchanged for this smooth family on short matched nonlinear-time intervals. This is compatible with dimensional scaling: on R³ fixed-energy uλ=λ^(3/2)u(λx), A~λ, Z~λ², B~λ³, Pcrit~λ^(7/2); ΓZ nonlinear part scales λ^(5/2), while interval scales λ^(-5/2). Thus bounded observed M over these windows is not evidence for uniform long-time closure or a viscosity-dominated mechanism. D scales λ² for the scaled initial data, and relative integrated D can decrease. Periodic fixed mean energy does not constitute a full-space certificate. Next: finish λ4 refinement, test same physical time and multiple turnover windows with adaptive tail audits, independent initial profiles and larger domains; avoid any claim of universal regularity. No changes to prior findings or PDF.


## Završni audit 12/12 — 13.12.2026.

Prethodni odjeljci ostaju povijesni presjek 11/12. Run je dovršen: 12/12 poslova računalno uspješno i 12/12 prošlo empirijski tail screen. Nedostajući smooth 192³, λ=4, ν=.001, sign=+1, 48 koraka, dt=.00002604166666666667 sada je pročitan iz izvornog job loga https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49162247067/job/151233618107.

max Γ=.06834247037312312, final/max M=.003966441425481909, max tailB=2.191804404088828e−8, memory replay error=1.7027282925644038e−9. A0=7.225035933528627, Afinal=7.253631309868718; ∫ΓZ=.003970545557157573 i ∫D=.000004105834403957753. Prostorna razlika max M128/192 uz jednak broj koraka iznosi 5.922656974e−9 (oko .00014932% prema finijem rezultatu). Izvorni summary spremljen u evidence/CORE-AUDIT-BRIDGE11/concentration_completion.json.

Novi BRIDGE07 pri λ2, N128 i duljem endogenom τ=1 daje M=.044190058094004794, prema .0040037850901495494 za τ=.18. Stoga kratki rezultati nisu plafon memorije. U duljem testu nema zasebnog para profinjenja; razlikovati opaženi rast od rigorozne pogreške. [Aktualni audit](CORE-AUDIT-BRIDGE11.md) zadržava sve negativne kontrole i domenska ograničenja.

