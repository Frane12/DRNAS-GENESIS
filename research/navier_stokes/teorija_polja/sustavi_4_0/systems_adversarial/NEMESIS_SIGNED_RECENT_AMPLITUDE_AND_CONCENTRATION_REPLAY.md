# NEMESIS: puni 3DNS potpisani povrat amplitude i prirodni koncentracijski test

2027-01-01. Numerička provjera ff9053b1c85e2b882d200a9b645f06a030f6da2a. GLOBAL REGULARITY OPEN; ¾D₃ netaknuto. **PASS algebra, signed finite-Galerkin replay; REFINE prirodna skala i kasna prostorna projekcija.** Nema dokazne promocije numeričkih podataka u R³.

## 1. Isti stvarni puni 3D pokus

Sedam konjugiranih Fourierovih parova identično prethodnome exact testu iz cumulative_tensor_entropy.py (znak −1, amplitude bez promjene), unforced periodički Fourier–Galerkin NS, ν=.02, domena (2π)³, T=.16. ν, u se ne resetiraju na rekordima. RK4, 2/3-retained K=(N−1)//3, Leray i full Poisson −Δp=tr A²; eksplicitni Galerkin e=u_t+(u·∇)u+∇p−νΔu. Fizički integrali koriste volumen domene, u tablicama Z gdje je navedeno je Fourierov prostorni prosjek. Stvarni prvi doseg 2Z0, Z0_mean=151.
 
Primarne kontrole:
- N32, Q48 (observation grid), dt=.001, sample .02; puni 4-komponentni G + h passive;
- N32, Q48, dt=.0005, sample .01; isti puni passive;
- N48, Q64, dt=.0005, sample .02; passive h only, G/Phi kompletni fizički izvodi;
- dodatno N32/Q48/dt=.001 i N48/Q64/dt=.0005, sample .04, neovisan full-input split bez pasivne evolucije. **Power/reaction fizičkih izvoda isti, no dummy passive output u split-only pokusu nije interpretiran.**
 
N32 true hit .142, Z_mean 303.0159885, N32 half 303.0159899; N48 .1415, 302.2827912; final .16 Z_mean 344.2966813, 344.2966834, 345.4387291. Hitovi su diskretni prvi dosezi, ne intervalno certificirani kontinuirani hitovi. 
G=(P,√(2/9) q ω)/(r²+λ²)^(3/2), h=||G||=√trΦ, Φ puni isti 3×3. Analitički prvi i drugi izvodi po svim komponentama, s punim H, α_i tri ∂_iA, i e. Račun:
D_tG=DG[A_t+u·∇A] = DG[−A²−H+νΔA+∇e],
R_G=DG[−A²−H+∇e]−νΣ_i D²G[∂_iA,∂_iA].
Isto za Φ. Numerički provjeravamo odvojeno algebraic chain closure i neovisni spectral G_t+u·∇G−νΔG (potonji uključujući projekciju opservable). G/R prirodna normalizacija i diagnostic normalizacija izračunate na istom A:
- diagnostic λ=128→512 na stvarnom prvom rekordu (nije prirodna λ);
- natural λ=(2R_j)²/ν³, R_j fizički integral rekorda; za ova konačna polja r_max≪λ, pa je K=1 dovoljan samo na opaženom polju.
 
## 2. Zatvaranje svih devet komponenti i tri viskozne osi

| pokus | max ||closure G|| | max ||closure Φ|| | max Q-mixed closure G (rel.) | max Q-mixed closure Φ (rel.) |
|---|---:|---:|---:|---:|
| N32 primarni | 2.52e−15 | 7.19e−17 | — | — |
| N32 half | 2.81e−15 | 6.12e−17 | — | — |
| N48 h | 3.80e−15 | 1.05e−16 | — | — |
| N32 split | ≤2.52e−15 | ≤7.19e−17 | 2.16e−15 | 1.89e−15 |
| N48 split | ≤3.57e−15 | ≤9.09e−17 | 1.89e−15 | 2.20e−15 |
 
U split kontrolama low filter glatko pada od 1 do 0 između κ/2 i κ, κ=2.5 (Z/Z0)^.4/(1+j)^.4. Računa se q_mix=tr(2 A_l A−A_l²), q_hh=tr A_h², dva Poissona neovisno, H_mix+H_hh=H relative closure ≤1.27e−15. Low geometric −A_l A−A_h A_l, high −A_h². Miješani viskozni Hessiani dobiveni POLARIZACIJOM D²F[B_h+B_l,B_h+B_l]−D²F[B_h−B_l,B_h−B_l] kroz faktor 1/2, plus low square; svaka viskozna os zadržana zasebno. Zbroj low/mix/high potpuni fizički R (bez e, e se vodi odvojeno) zatvoren kako gore. U toj numeričkoj podjeli "paid" je low geometry + mixed INPUT pressure + mixed chain-visc, ne cijeli teorijski far/ultrahigh/age račun.
 
N48 fizički pozitivni poravnati high dio (sup (G/|G|)·R_high)_+:
t=.0 .000470; .04 .007747; .08 .045621; .12 .117445; .1415 predskok .180474; poslije skoka .009359; .16 .013874. Low/mix dio .08 .141410, na .16 .006278. To nisu zasebni izvori koji se smiju sumirati kao isti receiver. Na .08 projekcijski poravnati sup .000761, dakle visoki fizički odgovor značajno nadilazi Galerkin ostatak na toj ranoj stvarnoj točki. Na .1415 projekcijski sup je .126952 i kasni high dio nije prostorno certificiran. Na .72–.94 ranijeg irregular pokusa ne prenosimo brojke; ovdje je novi exact pokus.

Važna granica: max neovisnog spectral G closure na prvom hitu N32 .06810, N48 .05410; rani N48 t=.08 oko 7e−6. Ovo je truncation/aliasing normalizirane opservable i ∇e, ne algebra greška chain pravila. Integral poravnatog projection supa (trapez, sample .02/.01) .005751/.005692/.002665, integral spectral G closure .001259/.001200/.000781. Kasno REFINE, nije dokaz kontinuumskog povoljnog ili nepovoljnog predznaka.

## 3. Stvarni potpisani odziv istom primatelju

Paralelno integriramo isti pasivni advection–diffusion operator duž RK4 velocity stageova, ne mijenja u. Na startu P=projected G,h. Retained passive Kp=(Q−K−1)//2, tako da 2Kp+K<Q; advection product retained dealiased. Na stvarnom rekordu passive initial ponovno je ista promatrana opservabla s novom λ; fluid nije resetiran. Na t=.08 drugi passive start = tadašnje G,h. Za h je A^obs(t)=max_x (P_obs h(t)−U_obs(t,t_j)P_obs h(t_j))_+; to je stvarni numerički signed increment uključujući nelinearnu Kato korekciju, nije identičan teorijskom A^sig s gornjom poravnatom reakcijom. G vector response = max norm signed difference. 
Za mlad/stari dio: old=passive_recent−passive_old, recent=current_projected−passive_recent, total=old+recent na ISTOM receiveru. Age split točan za ove linearne numeričke propagatore (kompozicija), algebra closure ≤3.47e−18. Početak recent window .08, starost na prvom hitu .062 / .0615; **ovo je razlučeni DIAGNOSTIC vremenski prozor, ne prirodna τ=ℓ²/ν**. 
 
| pokus | A_h max, signed | vector G max | W_h=∫sup positive aligned (incl e) |
|---|---:|---:|---:|
| N32 .001 | .01710602158 | .01749349344 | .02336866014 |
| N32 .0005 | .01710602138 | .01749349342 | .02313208566 |
| N48 .0005 | .01917463011 | nije integriran (h-only) | .02437427364 |
 
Vremenski N32 half potvrđuje G response do 1.99e−11, h do 2.03e−10; W diskretna kvadratura ima ≈1.0% razliku. Na N48 stvarni signed povrat je 21.3% ispod uzorkovanog zbroja positive-aligned supremuma; puno prikladniji receiver cilj. N48 h max sa .00524837 na .02042914; rast .01518077 < signed response .01917463. Nije rigorozni maksimum princip za Galerkin: passive h projection max .00054522 (N32 .00088477), passive h min −.00015280 (N32 −.00034203), pa positivity nije egzaktna numerički. Ovi brojčani odnosi konzistentni su s analitičkom ogradom, ne njezin dokaz.
 
**N48, isti receiver na prvom stvarnom hitu:** h ukupno +.01917463010875 = stari +.00601275417741 + recent +.01316187593133. Recent daje oko 68.64% stvarnog signed povrata. Zasebni prostorni maksimumi staroga .00689815442 i novog .01366555567 dali bi .02056371009, precijenjeno oko 7.25%. Ne pretpostavljamo da je stari odziv nestao. N32 vektorski normirani old max .00750646 + recent max .01290099 vs total .01749349. Puna signed dinamika dopušta da različiti receiveri/smjerovi ne ostvaruju zajednički maksimum, zato je stari+novi zbroj odvojenih supova pogrešna jednakost.

## 4. Prirodna gornja i donja ograda: test i granica prostorne rezolucije

R0=151 (2π)³=37455.5822298, ℓ0=5.3396580e−9, λ0=7.0146032e14. ℓ0/dx na N32/Q48 4.0792e−8; N48/Q64 5.43893e−8. Fizička prirodna jezgra toliko manja od najfinijeg kvadraturnog grida NE MOŽE se proglasiti razriješenim kontinuumskim DNS.
Za finite trigonometric A, |A|² je polinom stupnja ≤2K i Q>4K pa se prostorni ball integral može izračunati Fourierovim analitičkim multiplikatorom 3 j1(kℓ)/(kℓ) (serija u nuli). Maksimum po grid centrima je donja procjena; gornja za isti trigonometrijski polinom (zanemarujući floating intervalnu verifikaciju) dobije se dodavanjem nearest-grid udaljenosti puta Σ |k| |r²_hat ball_multiplier|. Tako jasno razlikujemo egzaktni polinom ball integral i nerazriješeni continuum.
N48 sup pred prvim rekordom sampled γ≈1.1684e−25, Fourier Lipschitz upper≈6.4968e−25. U dodatnom razlučenom prostornom polumjeru .5 radijana gamma max ≈.0388755 (N32 .0389528), to nije prirodna kugla. 
Prirodni h_peak na rekordu N32 1.7488204e−40, N48 2.0634897e−40. X0 iz time quadrature ~3.36e13 (izrazito skupa B grana; ne A); X0³ max h_natural 6.6168 (N32 half), 7.7297 (N48). Ovaj izračun koristi stvarni λ0 i fizičke integrale, ne λ_diag. Za glatko r≤λ, konkretna donja konstanta direct peak izvedbe: P_+/r²≤2^(7/6) λ h^(1/3), Z'≤2Z sup(P_+/r²), na posljednjem prolazu λ|J|≤4X, pa X³ sup h≥(log2/(4·2^(13/6)))³≈5.7491e−5 za K=1. Podaci su daleko iznad donje ograde, ne daju kontradikciju. Stvarna Γ i S još prostorno ne certificirani.
 
Gornje (4) sampled ratio sup_G_reaction/(λ γ_sample^p), N48 p=1.4 ≤1.814e−18, p=16/15 ≤4.402e−27. Puni Φ p=2.8 ≤6.241e−23, p=2 ≤1.932e−43. To je vrlo SLABA numerička provjera u ovoj ekstremno nerazriješenoj prirodnoj skali, nije univerzalna C=1 tvrdnja niti intervalni sup pressure/gradient. Vremenski uzorci i diskretni vrh, stvarni continuum može imati drugačiju koncentraciju. 
Stvarni pointwise kontrakcijski ratio amplitude na prvom skoku, DIAGNOSTIC λ128→512: N32 .02440946498945208, exact formula .02440946498945207; N48 .02540353497261097, formula .02540353497261097. Svi r_max<λdiag i ratio <(2/17)^(3/2)≈.0403526083. Prirodna λ ratio≈1/64=.015625; to je opažena dijagnostika, NE fizički gubitak energije. Lokalni contraction bound dodatno uključuje volumen shrink faktor8 (teorem). 
**Zaključak:** PASS algebra punih triju osi, miješanog tlaka/viskoznosti i signed passivnog povrata na konačnoj periodičkoj evoluciji. Recent dominantan u tom slučaju, ali stari nije nestao. Prirodna skala i kasni visoki odgovor REFINE; novi globalni signed supremum ostaje otvoren. ¾D₃ netaknuto.

## Reprodukcija
 
```
python signed_recent.py --N 32 --Q 48 --dt .001 --sample .02 --T .16 --out n32.json
python signed_recent.py --N 32 --Q 48 --dt .0005 --sample .01 --T .16 --out n32half.json
python signed_recent.py --N 48 --Q 64 --dt .0005 --sample .02 --T .16 --h-only --out n48h.json
python signed_recent.py --N 32 --Q 48 --dt .001 --sample .04 --T .16 --split-only --out n32split.json
python signed_recent.py --N 48 --Q 64 --dt .0005 --sample .04 --T .16 --split-only --out n48split.json
python summarize.py n32.json n32half.json n48h.json n32split.json n48split.json > summary.json
```
Raw JSON GZ includes all sampled diagnostics; N32 primarne raw datoteke su nastale prije dodavanja same_receiver ispisa (iste dinamike i reakcije). N48 h-only štedi memoriju, ali zadržava sve fizičke vektorske i matrične dijagnostike.
