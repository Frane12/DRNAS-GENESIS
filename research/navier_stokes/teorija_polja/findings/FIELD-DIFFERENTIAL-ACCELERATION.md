# FIELD — diferencijalno ubrzanje i unutarnja kinetička energija

Nastavak [FIELD-MATERIAL-ENERGY-LAW](FIELD-MATERIAL-ENERGY-LAW.md) i [FIELD-ENERGY-LIFECYCLE-T8](FIELD-ENERGY-LIFECYCLE-T8.md), 11.12.2026. Razlikovati K (kinetička energija relativnog gibanja unutar paketa) od termodinamičke unutarnje energije i enstrofije.

## Egzaktni identitet iz pune NS jednadžbe
Za materijalni volumen V stalne mase m uz gustoću 1, U=mean_V(u), K=1/2 ∫_V|u-U|², a=D_t u=−∇p+νΔu. E=K+m|U|²/2. Reynoldsov transport daje K'=∫_V (u−U)·a, jer ∫_V(u−U)=0.
Parna reprezentacija: K=(1/(4m))∫_V∫_V|u(x)−u(y)|² dxdy, K'=(1/(2m))∫_V∫_V [u(x)−u(y)]·[a(x)−a(y)] dxdy. Jednoliko ubrzanje ne mijenja K izravno; za unutarnje gibanje bitna je korelacija razlika brzine i diferencijalnih sila, ne samo neto sila na paket.
Za omeđeni materijalni volumen na R³, X=mean_V(x), r²=mean_V(|x−X|²), Lp=sup_conv(V)||Hess p||op, |W_p|≤Lp sqrt(2m K r²) za W_p=−∫_V(u−U)·∇p. Dokaz: parni identitet, srednja vrijednost duž spojnice, Cauchy–Schwarz i ∫∫|x−y|²=2m²r². Za torus treba dosljedan lift i odgovarajuću ogradu. Nije apriorna kontrola Lp niti numerički testirana nova ograda.
Stres T=−p Id+2ν S daje K'=W−D, W=∫∂V(u−U)·Tn, D=2ν∫V|S|². Za pojedini paket W>0 nije dovoljan za rast K: potrebno W>D. Predaja energije ne jamči trajno smirivanje; ni K ni ukupna E ne kontroliraju sami najveći gradijent.

## Novi stvarno izvršeni numerički pilot
Isti periodizirani rotor lokaliziranog Gaussova potencijala, kutija 16×8×8, A=1.4, σ=.85, centar (3,4,4), ν=.03, bez sile, T=4. Puni nelinearni Fourier-Galerkin RK4, strogi 2/3 mask, 8192 materijalnih čestica, kubična interpolacija. Pet proračuna na pojasima (dva simetrično združena; tri pojedinačni), jedan na 128 početnih kocki. Dodatni pokušaj 27648 čestica nije završen. Pojedinačni pojasi pozitivne strane od izvora, i=8,9,10 odgovaraju udaljenosti [0,1),[1,2),[2,3). W dobiven volumenskim stresnim identitetom, nije neovisna površinska kvadratura. Galerkinov ostatak R=P_mask N−P N, N=u×ω, eksplicitno uključen u Kdot=W−D+∫(u−U)·R.

N64×32×32, dt=.025, pojas 9: K .5159134148884→.2829844220745 (−45.15%); C=m|U|²/2 .0607704753916→.0507010066828 (−16.57%). Integrali W=.2345209766104, D=.4671631566216, Rwork=−.0001676022733, bilančni ostatak −.0001192105294. W>0 i Kdot<0 u svih 41 uzoraka. Pojas 8: K pada 58.17%, W<0; pojas 10: K .0099198541161→.0319735511860, W>0. N48×24×24 dt=.025 daje pad K susjeda 45.13%; dt=.05 gotovo identičan. Algebraičko dodavanje konstantne brzine uzorcima mijenja K za najviše 1.33e−15 (nije nova boostana DNS). Simetrični združeni pojasi imaju gotovo nultu srednju brzinu. Mali signali na kockama ne daju robustan dokaz suprotnih predznaka E' i K'.

Lokalni arhiv DRNAS_unutarnja_energija.zip SHA256 dd2472b08051de59e8da58c84501f393183cd05c609e9c99a70ca8ad7132bd8f; sadrži internal.py, one_side.py, boxes.py, šest tragova, audit.py i audit.json. Reproducirati python one_side.py 64 .025 32 .03 4; python audit.py. Arhiv nije binarno prenesen u repo.

## Daljnji rad
Pratiti diferencijalni tlak i viskoznu silu duž parova materijalnih čestica, geometriju paketa i kumulativni W−D, u više početnih geometrija i pri zasebnoj kontroli N, dt, čestične gustoće i domene. Posebno provjeriti fizičke zajedničke deformirane plohe i odvojiti stvarno unutarnje smirivanje od usporavanja središta. Nema nove native Core provjere, neovisne površinske ili gušće čestične konvergencije ni općeg dokaza na R³. Bez promjene runtimea, rasporeda ili dokazne memorije.
