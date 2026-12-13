# DRNAS COMPOSITE47–52 — međuskalni tok, memorija i iscrpljivanje donorskog pojasa
13.12.2026. Sinteza COMPOSITE47–51 i nova COMPOSITE52. Nastavak CORE-COMPOSITE43–46, TAIL30, NEAR36–38, COMPOSITE35–37. Neforsirani nestlačivi 3D NS, ν>0. Analitički identiteti za glatka dovoljno opadajuća polja R³ (ili T³ uz dosljednu normalizaciju); izvršena numerika je periodički Fourier–Galerkin RK4, ne kontinuumski intervalni dokaz. General R³ OPEN. Native CORE NOT_RUN. Ne mijenjati proof memory, runtime ili postojeće radove.

## 1. Sirove jednadžbe i sinteza 47–51
u_t=N(u)+νΔu, N(u)=−P_Leray[(u·∇)u], div u=0. E=||u||²/2, E'=-ν||∇u||². Za radijalni Fourierov multiplikator M definiraj E_M=<u,Mu>/2, J_M=<Mu,N>, D_M=ν<∇u,M∇u>. E_M'=J_M−D_M. Ovdje i niže D označava stopu disipacije energije, ne normu gradijenta.
x=|ξ|²/K², W=clip((x−1)/3,0,1), U=clip((4x−1)/3,0,1), ρ=1/16, V=W−ρU, λ=19νK²/8. Z=E_V, R=<u,(|ξ|²−19K²/16)V u>≥0, P=J_V−νR. Z'+λZ=P.
COMPOSITE47: ∫₀∞ V_K(r)dK=7r/12, ∫₀∞ K²V_K(r)dK=r³/18; C=||Λ^(1/2)u||²/2, D_c=ν||Λ^(3/2)u||², P_c=<Λu,N>. Slijedi ∫Z dK=7C/12, ∫J_V dK=7P_c/12, C'+19D_c/168=(12/7)∫P dK. Konačnost ∫dt∫[P]_+dK je dovoljan uvjet nastavka uz standardni kritični energetski argument; nije dokaz da je integral konačan.
COMPOSITE48/49: za puni N, A=sqrt((r²−19K²/16)V), X=A u, Y=(V/A)N (nula na A=0), P=||Y||²/(4ν)−ν||X−Y/(2ν)||². Na ljusci e_r=Σ|û|², j_r=Σ Re(conj(û)·Nhat), j_r²/e_r≤Σ|Nhat|², nulti slučajevi nula. Ne pretpostavljati univerzalni pad ostatka ni koherencije. Ovdje nisu ponovljeno auditirane sve numeričke konstante 48–49.
COMPOSITE50: Π(s)=<P_≥s u,N>, ∫ ukupnog nelinearnog rada nula. Stieltjes/Fubini: J_V=2/(3K²)∫_K^(2K) sΠ(s)ds−1/(6K²)∫_(K/2)^K sΠ(s)ds. Stoga ∫[P]_+dK≤(2/3)∫Π_+ds+(1/12)∫Π_-ds. Ograda ne sadrži eksplicitni 1/ν. Nije apriorna konačnost toka.
COMPOSITE51: za I=[a,b], wλ(t)=exp(−λ(b−t)), Φ(s)=∫_I wλΠ(s)dt. Zamijeni Π s Φ u prethodnom J_V identitetu i oduzmi ν∫wλR. Rezultat je Z(b)−wλ(a)Z(a). Pozitivni dio uzeti nakon vremenskog integriranja; [∫wΠ]_+≤∫wΠ_+. Ne pretpostaviti vremensko poništenje na svim prozorima.

## 2. COMPOSITE52 — egzaktni donor
F=E_W, B=E_U, G=E_(U−W)=B−F≥0, H=J_W, L=J_U. G'=L−H−D_G; G je glatko ponderirana energija spektralnog međupojasa (nije materijalni paket), podrška K/2≤r≤2K. μ=νK²/2, D_G≥μG. Za wμ=exp(−μ(b−t)):
∫_a^b wμ(H−L)dt = wμ(a)G(a)−G(b)−∫_a^b wμ(D_G−μG)dt
≤wμ(a)G(a)−G(b).
Stoga ∫wμH≤∫wμL+wμ(a)G(a)−G(b). Ovo je zajednički potpisani proračun zalihe, dopune i gubitka. Ne zbrajati disipaciju ponovno u P.
Ako H−L≥η>0 na cijelom [a,b], slijedi G(b)≤exp(−μ(b−a))G(a)−(η/μ)(1−exp(−μ(b−a))). Budući da G(b)≥0, b−a≤μ^(-1)log(1+μG(a)/η). Opći oblik za vremenski promjenjiv neto izlaz je gornji integralni identitet. Nema univerzalnog η>0: donor se može obnavljati, pa ograda nije trajanje svih pozitivnih H prozora.
Za λ iz COMPOSITE43, Z=(1−ρ)B−G, P=(1−ρ)(L−D_B+λB)−(L−H−D_G+λG), egzaktno. Ovo izlaže puni vanjski ulaz u donor; ne zatvara ga.
Za B>0, q=F/B, q'=[H−qL−(D_F−qD_B)]/B. Pod vjerojatnosnom mjerom U|û|²/(2B), f=W/U (nula gdje U=0), q=E[f], D_F−qD_B=2νB Cov(r²,f)≥0 jer su r² i f monotone funkcije r (U=1 gdje W>0). Tlak se nalazi u punom Lerayevom N. Ne tvrditi da q' uvijek pada, niti da normalizacija vrijedi pri B=0.

## 3. Veza s COMPOSITE43
I_K=sup pozitivnog dijela ∫wλ P kroz pozitivne ekskurzije Z, duljine ≤1/(νK²); B*=sup B, S_K=I_K/B* (nula ako B*=0). S punim P nema zasebnog udaljenog izvora. Uz h=1−exp(−19/8), M_r=(r/ν²)sup E_{1_{|ξ|≥r}}, slijedi M_(2K)≤(4ρ+4S_K/h)M_(K/2)+2K Z_+(0)/ν². Ako limsup S_K<(1/4−ρ)h≈0.170059783273, rep kontrahira pod premisama COMPOSITE43/TAIL-POOL09. Ovdje nije dokazano uniformno S_K; pojedinačni periodički uzorci nisu R³ limsup.

## 4. Izvršeni COMPOSITE52
Šest novih lokalnih izvršenja prethodnih inicijalizatora, aktivna/obrnuta faza, mješovito seed4701, N24/32/40, strogi 2/3 komponentni rez i puni nelinearni rotacijski operator uz Leray. 162 snimke, šest skala K=2,3,4,6,8,12, 19452 preklapajuća prozora, 10072 pozitivnog neto drenažnog impulsa, 308 punih viskoznih prozora od kojih 45 uz uzorkovano Z>0. Aktivna obitelj nema punih prozora (T=.12). Eksponencijalna kvadratura komadno-linearne interpolacije, ne intervalni backend. Tablica: n, ν, dt, T, faza, max relativni P impuls na pozitivnom Z, max μ-ponderirani H−L impuls:
|n|ν|dt|T|faza|max S (uzorkovano)|max drain|
|---|---|---|---|---|---|---|
|32|.001|.005|.12|active|.107138471905|.072264746326|
|32|.001|.005|.12|reverse|.052631166476|.070264117193|
|32|.001|.0025|.12|active|.107138471890|.072264746413|
|40|.001|.005|.12|active|.107003519287|.072180183946|
|24|.05|.02|1.32|mixed|0|.007786175958|
|32|.05|.02|1.32|mixed|.003393652238|.041594296260|
Max algebraic P split defect 1.7763568394002505e-15, nelinearni ukupni rad 7.355227538141662e-16; min uzorkovana D_G−μG=.00016809864332, min covariance=0. Najveći donor endpoint defect .00043380550534, source endpoint defect .00064849385258 (kvadratura nije egzaktna); maksimalni izmjereni udio iscrpljenja početne ponderirane zalihe .41484927366. Ne interpretirati preklapajuće prozore kao nezavisne pokuse. N24/N32 mixed razlika pokazuje neriješenu prostornu konvergenciju.
Lokalna reprodukcija: python DRNAS_COMPOSITE52.py uz DRNAS_COMPOSITE47.py i DRNAS_COMPOSITE51.py. SHA256: 47 5bcb704abdf26564dd9efc3a2879836849ad23b9aa7d40d54c19ad1468cba8fc; 51 1098f75909b09047a9ccd00897c16d4c7a3e5f58a08add47a476897d927e4549; 52 78ed2b3f7696ea489a82522d5697176b2f58ee8da7b56d3b294d7d85cb69bdf9; JSON 6a730149e2bb8dbc458df921faef85eaa64e7ff00332c02d807bd7c2cf268a0d. Izvorni lokalni Python i JSON isporučeni u razgovoru; ovaj nalaz bilježi formule i sažetak, ne tvrdi da su svi sirovi arhivi već na mainu.

## 5. Otvoreni problem i sljedeći smjer
COMPOSITE53: kompozicija bilanci susjednih donorskih pojaseva, bez dvostrukog brojanja zalihe/disipacije, i uniformna kontrola njihovog neto ulaznog impulsa L. Testirati unaprijed napunjeni rep, male ν, puni viskozni prozori, odvojene prostorne/vremenske mreže i nezavisne početne podatke. Tenzorsku disipaciju i tlak vezati kroz puni N, ne pretpostaviti njihovu univerzalno povoljnu orijentaciju. R³ adapter i kontinuumski rezidual ostaju zasebne obveze. Ne postoji univerzalni dokaz globalne regularnosti iz ove bilance.
