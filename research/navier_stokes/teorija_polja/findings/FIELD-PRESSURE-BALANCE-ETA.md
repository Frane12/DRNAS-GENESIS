# FIELD-PRESSURE-BALANCE-ETA
11.12.2026. Nastavak FIELD-PRESSURE-CANCELLATION. Egzaktni identiteti i osam novih periodičkih 3D pokusa. Opći R³ UNKNOWN.

A=grad u, S=sym A, Ω=skew A, H=Hess p, a=|S|², b=|Ω|²=|ω|²/2, h=a+b=|A|², g=a−b. η=g/h za h>0, |η|≤1. D_t A=−A²−H+νΔA.
D_t a=−2tr S³−ωᵀSω/2−2S:H+2ν S:ΔS.
D_t b=ωᵀSω+νω·Δω.
D_t η=2(b D_t a−a D_t b)/h².
Ako D_t a=νΔa+R_a, D_t b=νΔb+R_b, tada R_a=−2tr S³−ωᵀSω/2−2S:H−2ν|∇S|²; R_b=ωᵀSω−ν|∇ω|². R_g=R_a−R_b, R_h=R_a+R_b. D_t η=νΔη+2ν∇log h·∇η+(R_g−ηR_h)/h.
J=g²/h=hη² (ovdje J nije raniji kvadrat relativnog kutnog momenta). D_t J=νΔJ+2ηR_g−η²R_h−2νh|∇η|². Posljednji član nenegativne disipacije s minusom je egzaktan, ne znači da je ukupni viskozni doprinos uvijek negativan. J,g,h [s⁻²]; η bezdimenzionalna, D_t η [s⁻¹], D_t J i svi članovi [s⁻³]. Identiteti točkasto za h>0; J=0 za h=0 kontinuirano, za integralnu diferencijalnu bilancu kroz nule treba opravdati regularizaciju h+ε. Na R³ bez sile ∫₀ᵀ∫J≤∫₀ᵀ||∇u||₂²dt≤E0/ν, E0=1/2∫|u0|². Jedinica m³/s. To je podkritična ograda, ne kontrolira sup J, g² ili integral H₀ u L∞.

Egzaktni negativni kontrolni primjer: na T³ 2π, u=c(t)(sin x cos y,−cos x sin y,0), c=e^(−2νt), p=c²(cos 2x+cos 2y)/4. U x=π/6, y=π/3, a=b=3c²/8, η=0, D_tg=√3 c³/2, D_tη=2√3 c/3>0. Na zamijenjenim koordinatama predznak obrnut. Ravnoteža η=0 nije invarijantna duž materijalne putanje; ne postoji univerzalno monotono približavanje nuli. Planarni periodički primjer, ne konačnoenergijski R³.

## Pokusi
Puni nelinearni nestlačivi Fourier-Galerkin 2/3, RK4, T³ 2π, T=.5, pet uzoraka; E0=.5 prostorna sredina. Random seed 413 i perturbirani TG na N24/32/48 dt=.025 ν=.03, random N32 dt=.0125, novi random seed 721 N32 dt=.025 ν=.015. Osam dovršenih pokusa. D_t A iz stvarnog projiciranog NS RHS i u·∇A; usporedba s −A², −H, νΔA bez projekcije cijelog lokalnog produkta. H iz projektiranog g. Rezidual uključuje truncation/aliasing. J bilanca iz lančanog pravila, viskozni split iz gradijenata S,Ω na mreži. J_norm=mean J/mean h, ne mean η². Lokalni away znači η D_tη>0 u točki, nije dugoročni materijalni obrat. Near: |η|<.1 i h>medijan; high: h≥95. percentil. Uzorci korelirani.

|ulaz|N|dt|ν|J_norm(0)|J_norm(.5)|relativni h-ponderirani defekt η' na .5|
|---|---:|---:|---:|---:|---:|---:|
|random413|24|.025|.03|.19252211|.23142011|.02730658|
|random413|32|.025|.03|.19252205|.23143110|.00286933|
|random413|32|.0125|.03|.19252205|.23143109|.00286935|
|random413|48|.025|.03|.19252254|.23143057|.0000607584|
|TG|24|.025|.03|.36058987|.30448826|.05131725|
|TG|32|.025|.03|.36058072|.30446155|.01175320|
|TG|48|.025|.03|.36058034|.30445936|.000951094|
|random721|32|.025|.015|.25181650|.25256639|.00227377|

Na N48 random/TG E(.5)=.47034271985587917/.4586613409282715; mean J .38473130→.46079716 / 1.00795079→.84825075. Završne srednje stope J od −A²,−H,νΔA: random .45754449,−.23237673,−.08713583; TG .09461818,−.23578307,−.15685036. Izravne D_t J sredine .13803191/−.29801530. Viskozni split −2ν mean h|∇η|²: −.18617994/−.31912317, gradijentni R_a,R_b doprinos +.09904590/+.16229592; defekt integriranog splita −1.786e−6/−2.312e−5. Near away 51.146%/51.733%, high away 57.034%/21.320%; nije statistička neovisna validacija. Random721 J_norm pet uzoraka .2518165,.2526322,.2535592,.2537612,.2525664; ν i seed promijenjeni zajedno, ne pripisivati razliku viskoznosti. Grad eq relativni defekt N48 random/TG 5.94e−5/.00107425. Dvije konfiguracije uz kontrolu i jedan dodatni ulaz nisu univerzalna predikcija.

Arhiva DRNAS_eta_balance.zip SHA256 28a7bc2834b0ad5b50cfff93f7f1fe379b872a7d8ac8ee2782ecd5fa713c3b3f, eta.py, osam JSON, logovi, SHA256SUMS. Pokretanje python eta.py N dt random|tg ν T [seed]. Sirovi podaci lokalni. Dalje: integrirati puni J budžet kroz duže vrijeme, odvojiti utjecaj ν od seeda, kontrolirati koncentraciju h i g na malim skalama, izvesti kritičnu ogradu iz PDE bez kružne pretpostavke regularnosti. Native Core nije pokretan niti mijenjan. R³ UNKNOWN.
