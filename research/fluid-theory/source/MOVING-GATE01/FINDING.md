# MOVING-GATE01 — kritični produkt, pomični prag i zajedničko spektralno prigušenje
13.12.2026. Nastavak SPECTRAL-RENEWAL01 (644012ae34808fa8653a828420900ad5189de1b7) i VISCOUS-RICCATI01 (26065cf00be9227f3b00f805f608fb9a62514a90). Egzaktni identiteti uz glatkoću, uvjetni kriteriji, numerički pilot. Opća R³ regularnost OPEN. Javno tekstualno izdanje uz aktualno odobrenje vlasnika; roditeljski privatni PDF nije objavljen ovim commitom.

## Kritični produkt — ispravak i jači nastavak
Neforsirani nestlačivi NS na R³, ν>0, glatko H¹ solenoidalno početno polje; dovoljno opadanje za navedene integracije po dijelovima. U=||u||₂², G=||ω||₂², Q=||∇ω||₂², M=||Δω||₂², W=UG. Soboljev i interpolacija daju ||u||₃ ≤ C(UG)^(1/4). Stoga sup_{t<T*}W<∞ pri konačnom maksimalnom T* isključuje singularnost prema endpoint kriteriju Escauriaza–Seregin–Šverák (2003), Russian Math. Surveys 58(2), 211–250, DOI 10.1070/RM2003v058n02ABEH000609. Ne treba pretpostaviti pozitivnu donju ogradu U ni ulaz ispod Millerova praga. Ovo je primjena poznatog teorema, ne dokaz apriorne ograde W. Ispravlja nepreciznu napomenu o U u SPECTRAL-RENEWAL01.

## Riccati i pomični prag
P=∫ω·Sω, R=P/(νQ), ρ=UQ/G², a=1/ρ, 0<a≤1; dτ/dt=νQ/G. U_τ/U=−2a, G_τ/G=2(R−1), (log W)_τ=2(R−1−a). T=∫|Sω|², Lp=−∫ω·Hess p ω, V=ν∫(2Sω·Δω+ω·ΔS ω); P'=T+Lp+V, Q'=2J−2νM. R_τ=f P'−R Q_τ/Q, f=G/(ν²Q²), F=R_τ+R². a_τ=a[4(R−1)+2a−Q_τ/Q]. h=R−1−a, z=h_+, E=F−a_τ−(1+a)². Na h>0 vrijedi z_τ=−z²−2(1+a)z+E. Na h≤0, z_τ=0 a.e. (uključujući nultu razinu). Za Φ=log(W/W0)+z: Φ_τ=E−z²−2az na h>0, Φ_τ=2h≤0 inače. Dakle log(W/W0)+z+∫(z²+2az)dτ ≤ z0+∫1_{h>0} E dτ ≤ z0+∫1_{h>0} E_+ dτ. Ograničen posljednji integral daje W≤W0 exp(z0+budget), pa ESS nastavak. Vrijednost izvan aktivnog rasta W ne naplaćuje se. Nije apriorni dokaz konačnosti budžeta.

## Zajedničko prigušenje viših momenata (novi egzaktni izvod)
A=−Δ, N=Leray(u×ω), J=<A²u,N>; m=G/U, v=Q/U−m², μ3=< (A−m)^3u,u>/U. c=2m+μ3/v=(UM−GQ)/(UQ−G²), J=cP+Jperp. Za a<1, d=GM/Q²≥1, β=cG/Q−1=(d−1)/(1−a)≥0, j=G Jperp/(νQ²). Q_τ/Q=2[R(1+β)+j−d]. Na h>0 (R=h+1+a), iz gornjih identiteta:
Φ_τ = A_geo − 2(h+1)[j+(h+2a)β],
A_geo = f[T−P²/G+Lp+V] + 1−5a²+2(1−2a)h−h².
Dokaz: h_τ=fP'−(R−a)Q_τ/Q−a[4(R−1)+2a]; uvrsti d=1+(1−a)β i dodaj 2h. Kvadratni spektarski član −2(h+1)(h+2a)β uvijek je nepozitivan na aktivnoj grani. T−P²/G=||Sω−(P/G)ω||₂²; Lp i V nemaju univerzalni povoljan predznak. Ako a=1, Au=mu, P=0 zbog <u,N>=0, pa aktivna grana ne postoji. Na R³ nenulto L² polje ne može biti poduprto na jednoj Fourierovoj sferi. U Galerkinu dodati puni odrezani doprinos P' u A_geo.

Neka L=A_geo+2(h+1)[−j−(h+2a)β]_+. Tada Φ_τ≤L na h>0. Još slabiji dovoljan uvjet: s=1−U/U0, s_τ=2(1−s)a, Y=(log(W/W0))_++z. Ako L≤C s_τ(1+Y) na h>0, C konačan i ovisan o početnom polju, onda Y_τ≤C s_τ(1+Y) a.e.; Y≤(1+z0)exp(Cs)−1; W≤W0 exp((1+z0)exp(C)−1). Dovoljno je dokazati ovu ogradu ili integrabilnost pozitivnog dijela L na aktivnoj grani. Niti jedno nije dokazano za proizvoljne podatke. Za β>0 Young daje −2(h+1)j−2(h+1)(h+2a)β ≤ (h+1)j²/[(h+2a)β]−(h+1)(h+2a)β. Ne dijeliti nulom; upotrijebiti izvornu formulu pri β=0. Iz SPECTRAL-RENEWAL01, Jperp² ≤ U κ (||N||₂²−P²/(Uv)), κ=μ4−v²−μ3²/v. Zajednički nelinearni budžet još otvoren.

## Provjera
56 ranijih uzoraka iz 8 VISCOUS-RICCATI01 periodičkih evolucija: 4 uzorka na h>0; maksimalni relativni defekt nove razložene Φ_τ formule 7.33e−16, uključujući Galerkinovu korekciju. Dodatno 4 završene pune periodičke evolucije, 464 uzorka, TG na [0,2π]^3, RMS=1, 2/3 maska, RK4, tangentni P', Q'. Prostorno usrednjeni normativi, ne R³. Tablica: N; ν; dt; T; W/W0 na kraju; stari ∫(F−1)_+ dτ; novi ∫1_{h>0} E_+ dτ (interpolacija linearnog prijelaza h=0 i izvora E dτ/dt):
32;.02;.005;.4;.965622919431;2.290338582;.366453215
48;.02;.005;.4;.965622919937;2.290338682;.366453355
32;.02;.0025;.4;.965622919436;2.290353381;.366459144
48;.002;.01;1.4;2.071776784901;31.268760844;29.566388807
Prva tri daju početak aktivnog režima oko t=.320294 i približno 6.25 puta manji numerički budžet; W se na tim prefiksima još ne vraća na početnu vrijednost. Stresni slučaj: Q rep na posljednjih 20% zadržane spektralne kutije doseže .157545; nema zaključka o prostornoj konvergenciji. Stres 64³ i 48³ s dt=.005 nisu dovršeni. Uzorkovanje i interpolacija nisu intervalne ograde. Svi defekti odnose se na diskretnu algebru, ne puni kontinuum. Native Core nije izvršen.

## Daljnji rad
Na intervalnim panelima odvojiti h≤0 od mogućeg h>0; za drugi režim ograničiti L ili E uz puni PDE rezidual, podjelu tlaka i Jperp, te pozitivni i negativni spektralni dio. Kontrolirati visoke momente i domain refinement. Cilj je energetsko-satna Osgoodova ograda izvora bez pretpostavljene regularnosti, ne još jedan identitet koji preformulira otvorenu obvezu. Roditeljski dostupni EXIT66 PDF (387 str.) SHA256 fed69f0e645f2f4f0fd19707749d3c217e9fc44280aea2820f0214cd815022e7; lokalna dopuna čuva sve stranice i stare oznake. Paralelni EXIT67/PRODUCT-CLOCK nisu prepisani. PDF i binarni reprodukcijski paket nisu preneseni ovim tekstualnim commitom.