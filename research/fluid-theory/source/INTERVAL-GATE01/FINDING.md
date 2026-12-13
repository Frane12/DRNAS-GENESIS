# INTERVAL-GATE01 — racionalni intervalni certifikat pomičnog praga
13.12.2026. Nastavak MOVING-GATE01 (d9a0010a30631d031b92bfb33dd989d75723b2a0). Egzaktne racionalne ograde za puni periodički NS na T³. Opća regularnost R³ OPEN. Ne tvrdi se bibliografska novost.

## Polazni podatak i dijagnostika
Na [0,2π]^3, prostorno usrednjeni L², ν=1/500. L: (φ,ψ)=(0,π/2); H: (π/2,0).
u0=(0, cos x+(cos 4z+sin(4(x+z)+ψ))/4, cos y+sin(x+y+φ)+cos(4x)/4).
Oba su bezdivergentna, sredina nula. U0=51/32, G0=4, Q0=51, P0=1/4. R=P/(νQ), a=G²/(UQ), h=R−1−a, τ'=νQ/G. F=R_τ+R², E=F−a_τ−(1+a)². Na h>0 vrijedi (log(W/W0)+h)_τ=E−h²−2ah.

## Puni neodrezani rezidual i a posteriori ograda
A=−Δ, B(u,v)=−Leray((u·∇)v). Egzaktni p(t)=p0+p1t+p2t², p0=u0, p1=B(p0,p0)−νAp0, 2p2=B(p0,p1)+B(p1,p0)−νAp1. Broj nenultih modova 12,36,140. Sve konvolucije i projekcije računaju se kao kompleksni racionalni brojevi, bez odrezivanja. Rezidual r=p'−B(p,p)+νAp ima samo stupnjeve 2,3,4 i uključuje sve nastale modove.

||f||_α=Σ exp(α|k|₁)|f_k|₂; ||f||_{α,1} s dodatnim |k|₁. Za α≥0, ||B(f,g)||_α≤||f||_α||g||_{α,1}, jer Leray kontrahira euklidsku normu, a težina je submultiplikativna. Racionalnim gornjim korijenima i težinom (257/200)^|k|₁ > exp(|k|₁/4) (provjeren Taylorov zbroj i geometrijski rep) dobivamo Pbar≥sup||p||_{1/4}, Cbar≥sup||p||_{1/4,1}, rbar(t)≥||r(t)||_{1/4}.

Za Galerkinov rez koji sadrži p, e=u_M−p, α(t)=1/4−(Pbar+1)t. Gornja Dini derivacija zadovoljava:
D+||e||_α ≤ (α'+Pbar+||e||_α)||e||_{α,1}+Cbar||e||_α+rbar(t).
Viskozni član je nepozitivan. Dok ||e||_α≤1, prvi član je nepozitivan. Premise α(T)≥1/8, Cbar*T<1, eps=∫_0^T rbar(t)dt/(1−Cbar*T)<1 provjerene su egzaktno. Gronwall i prvi dodir daju ||e||_α≤eps za sve t≤T, uniformno u rezu. Koristi se exp(x)≤1/(1−x) za 0≤x<1. Uniformni pozitivan analitički radijus daje kompaktnoću u svim Soboljevljevim normama; PDE daje uniformne vremenske derivacije, a prolaz na podnizu i standardna lokalna jedinstvenost daju glatko rješenje punog periodičkog PDE-a i istu ogradu. Nije certifikat na R³.

Za j≥1, Σ|k|₁^j|e_k|≤eps*(3j/(8α(T)))^j (maksimizacija x^j exp(−αx) i e>8/3). Za j=0 granica je eps. Konvolucijskim binomnim ogradama dobiva se u_t−p' u izvedenim normama, uključujući −νAe i puni rezidual. U,G,Q iz egzaktnih polinomnih unutarnjih produkata i Cauchy–Schwarzovih ostataka; P=G'/2+νQ i neovisno <Au,B(u,u)> (presjek intervala); Q'=2<Au,A u_t>; P'=<Au_t,B(u,u)>+<Au,B(u_t,u)+B(u,u_t)>. Za svaki vremenski panel Hornerova intervalna aritmetika s racionalnim krajevima i puni ostatak do njegova desnog kraja ograđuju dijagnostike. R_τ=G/(ν²Q²)*(P'−P Q'/Q), a_τ=a*[4(R−1)+2a−Q'/Q/τ']. Svi nazivnici isključuju nulu. Integrali E_+ τ' na panelu između širina*max(0,E_lower)*τ'_lower i odgovarajuće gornje ograde.

## Rezultati i negativna kontrola
8 panela širine 1/2000 po konfiguraciji, 16 ukupno. Za T=1/400=.0025 cijelim intervalom:
- L: h>1.2539, E>238.31, Q'∈[-4.779,-1.317], ∫E_+dτ∈[.03527588,.06532201].
- H: h>1.2534, E>156.72, Q'∈[17.627,21.253], ∫E_+dτ∈[.03118465,.06283167].
Za T=1/250=.004: h>1.2048 (L), >1.1947 (H); integral ≤.14085164 (L), ≤.13864533 (H). E interval uključuje oba predznaka; to nije dokaz obrata. Sve prikazane granice zaokružene prema van; točne racionalne krajeve čuva lokalni panel_results.json. Dvije konfiguracije imaju isti početni spektar, ali je različit predznak Q' sada certificiran na cijelom kratkom intervalu, ne samo u t=0. E nije univerzalno nepozitivan.

Četiri neovisne periodičke Fourier-Galerkin RK4 evolucije, N=32/48, dt=1/10000, T=.003, dva polja, 124 uzorka, 1364 usporedbe, 0 izvan ograda među dostupnim dijagnostikama. Numerička kvadratura E_+ u viskoznom satu na 48³, t=.0025: .05029359619346935 (L) i .04700087223165502 (H), unutar certifikata. DNS je samo komparator, ne dokazuje kontinuum niti interval. Neovisna stručna recenzija i native CORE nisu izvršeni. Lokalni reprodukcijski ZIP s Python Fraction kodom, točnim JSON intervalima i sirovim DNS nije prenesen ovim tekstualnim commitom. PDF nije mijenjan.

## Sljedeće
Viši Taylorov red ili certificirani adaptivni restart koji prenosi analitičku ogradu pogreške (ne resetira grešku prema DNS), da se ostatak ne akumulira od t=0; primijeniti na Taylor–Greenov obrat, 3D stresne podatke, zatim R³ adapter. Cilj ostaje apriorni kumulativni budžet za proizvoljne početne podatke, ne samo konačan lokalni prefiks. Opća regularnost OPEN.
