# FT30-GND11-CRITICAL — kritična ograda punog reziduala
11.12.2026. | nastavak GND09-R i GND10. Lokalno egzaktna racionalna aritmetika za puni periodički PDE, uvjetna analitika na R³. Ne tvrdi se nova kritična norma ni globalna regularnost. R³ UNKNOWN.

## Analitika
P je puni Lerayev projektor; e=u-p, R=p_t+P div(p⊗p)-νΔp, p solenoidalni glatki referentni polinom. Fourierova norma χ^j(f)=∫|ξ|^j|f̂| dξ (normalizacija (2π)^(-3) direktnog transformata), na torusu normalizirana suma bez nultog moda, isti srednji mod. X=χ^-1(e), D=χ^1(e), M=χ^0(p), F=χ^-1(R). Kontrakcija Lerayevog projektora i konvolucija daju X'+νD ≤ χ^0(e)^2+2Mχ^0(e)+F. Cauchy: χ^0(e)^2≤XD; Young: 2M√(XD)≤bD+M²X/b. Za X≤ν/4, b=ν/2 dobivamo X'+νD/4≤2M²X/ν+F. X i ν imaju jedinicu L²/T, D jedinicu T^-1. X je invarijantna pri u_λ=λu(λx,λ²t). To je rezidualna primjena poznatog Lei–Lin okvira (Lei & Lin, CPAM 64 (2011), 1297–1304; DOI 10.1515/math-2021-0060).

Na segmentu I_i neka A_i≥(2/ν)∫M², F_i≥∫F. U_i=exp(A_i)(U_(i−1)+F_i), prema gore. Ako je svaki U_i<ν/4 i početni X≤U_0, argument prvog dodira daje X(t)≤U_i na cijelom segmentu. Kontinuirana p, bez resetiranja; za skok dodati χ^-1 skoka. Integriranjem J=(4/ν)[U_0+Σ(A_i U_i+F_i)]≥∫D. Na glatkom lokalnom rješenju s u0∈H^m, m>5/2, i ∫χ^1(p)<∞, to daje ∫||∇u||∞<∞ i nastavak glatkoće kroz certificirani T standardnom H^m energijom. Na R³ zahtijevamo konačne Fourierove norme, odgovarajući početni podatak i pune prostorne reziduale. Ne daje univerzalnu ogradu iz E0.

Za materijalne putanje x'=u(x), y'=p(y), isti početak, ∫||e||∞≤√(T Umax J). Neka G≥∫χ^1(p), W≥∫χ^2(p); z=sup|x-y|≤exp(G)√(T Umax J). ∫||curl e||∞≤J i ∫||curl u(x)|−|curl p(y)||≤J+Wz. Bez filtra, vrijedi i za svaku Gaussovu skalu uz filtrirane putanje (kontrakcija). Ne daje točkastu pogrešku ili prvi prag. Egzaktno smicanje e_N=N^-1/2 sin(Ny) e_x ima χ^-1=N^-3/2, max|curl e_N|=√N, energiju 1/(4N). Puna NS putanja e_N exp(-νN²t). Trenutačna kontrola iz X same je opovrgnuta.

## Lokalni rezultati
Referenca reda 2, Fourierovi koeficijenti iA/10^10, A cijeli, k·A=0 i A(-k)=-A(k). K=2 ograničava samo referencu, rezidual sadrži sve konvolucijske modove do 4. Egzaktno zaokruživanje potencijala, korijena i eksponencijala prema gore. 32 segmenta, 64 egzaktne kontrole advektivnog/rotacijskog oblika. Dvije 3D geometrije. T=.2.

|Pokus|ν|amplituda|h|U(T)|L2 ograda|J|J+Wz|status|
|---|---:|---:|---:|---:|---:|---:|---:|---|
|1|.05|.05|.05|1.10421e-5|1.03210e-5|9.36093e-4|9.43577e-4|PASS|
|2|.02|.05|.025|2.32927e-5|1.03613e-5|5.27078e-3|5.29663e-3|PASS|
|3|.05|.05|.025|9.80637e-6|1.01066e-5|8.04555e-4|8.11076e-4|PASS|
|4|.02|.2|.05|nevaljano|7.94080e-4|—|—|FAIL bootstrap|
|5|.05|.05|.025|2.84570e-5|2.02912e-5|2.33410e-3|2.35956e-3|PASS|

Pokus 4 ima kandidatski komparator 1.33221e15, ne valjanu kritičnu ogradu. Početne χ^-1 norme .2598076 odnosno .2280239 u uspješnim slučajevima, iznad ν. Sedam lokalnih neovisnih periodičkih Fourier-Galerkin RK4 pokretanja (16³/24³, dt=.0025/.00125) empirijska su kontrola, ne intervalna verifikacija PDE-a. Na 24³ u pokusima 1,2,5 izmjereni χ^-1(T): 6.1224007e-6, 6.2930594e-6, 1.7764465e-5; L²(T): 9.2056345e-6, 9.7341152e-6, 1.8502421e-5; integral χ^1: 5.7092435e-6, 5.8647136e-6, 1.5086367e-5. Na svim spremljenim koracima uspješnih DNS parova omjer izmjerenog i gornjeg segmentnog komparatora ≤.973329. Mreža i dt mijenjani istodobno; materijalne putanje nisu zasebno numerički mjerene. Pokus 4 DNS χ^-1(T)=.000481085, neuspjeh oštrine kriterija, ne singularnost. Na R³ nema novih numeričkih putanja.

## Provenance i dokumentacija
Main 75e1deff1f3ba3d21b0ccecc9bd8a164c51743d3: GND10 već integriran, njegova plivajuća metoda nije ista kao ova. #359 run 48770752797 exact SUCCESS, Core FAILURE (kod 1 prije provjere ishoda), nije mijenjan. #358 zaseban. Nema novog native Core dokaza u lokalnom ciklusu. Lokalni PDF DRNAS_Sinteza_2_8_GND11_CRITICAL.pdf (3 str., render pregledan), SHA256 39c9c29466ab86ce06006a6d9f96eb0504112cafa38b552c87d19a7c0383afd2. ZIP DRNAS_FT30_GND11_CRITICAL_reprodukcija.zip SHA256 e549affa680e96c3cc45b5df06e499346642697ee96a20ee2a81c1ebf3564fa6, CRC PASS, gnd10.py, dns.py, verify.py, 5 case JSON, 7 DNS JSON, FINDING.md. Binarno lokalno, nije preneseno u GitHub. Skripta u ovom PR-u služi ponavljanju racionalnih premisa. Stari 2.6 i 2.8 očuvani, ne mijenja runtime ili raspored. Sljedeće: smanjiti eksponent A ponderiranom disipacijom, povećati K i red za jaču pobudu; odvojeni sweep, zatim puni rezidual na R³. Nije dopušteno tretirati ovaj nalaz kao dokaz opće regularnosti.
