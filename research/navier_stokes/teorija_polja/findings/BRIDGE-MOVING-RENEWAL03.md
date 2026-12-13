# BRIDGE-MOVING-RENEWAL03 — kumulativna obnova donora iz punog operatora
13.12.2026. Nastavak BRIDGE-MOVING-DONOR02, FEEDBACK41, BRIDGE09–10 i COMPOSITION01. R³ opća regularnost OPEN. Analitički dio za glatke neforsirane solenoidalne putanje s dostatnom integrabilnošću, fizičke norme i unitarni Fourier. Periodički početni testovi zasebno; nema nove vremenske DNS integracije ni native dispatcha. Bez tvrdnje o bibliografskoj novosti.

## 1. Ispravak prethodnog radijalnog dokaza
L_K doseže 1 pri K/r=1, nije ≤15/16 posvuda. S(x)=∫_x^4 L(s)ds, x=k/r, S(0)=19/6=:s0. Za x≤1/2, S(x)(1+x²)≤95/24. Za 1/2≤x≤2, S≤31/8−x; ponderirani polinom raste (derivacija −1+31x/4−3x²>0), maksimum 75/8. Za 2≤x≤4, S=(15/16)(4−x), maksimum S(x)(1+x²)=125/18+65√13/72<41/4. Za x≥4 je nula. Dakle prethodna ograda ℳA≤(41/4)H ostaje točna; ispravljen dokaz, ne novi numerički prag. Također k A_k≤(255/4)H: x≤2 daje xL(1+x²)≤10, x≥2 daje ≤(15/16)68. Ispravak u BRIDGE-MOVING-DONOR02, commit 71720e18feb3cba22243ae5588b7da79ba5896b6.

## 2. Egzaktni rastav kumulativne obnove
K je varijabla integracije, k fiksna donja granica u trenutnoj procjeni, b_K=P_{≥K/4}u, c_K=P_{<18K/5}b_K, g_K=N(b_K)−N(c_K), N(u)=−P_Leray[(u·∇)u]. A_K=<u,L_Ku>/2, I_K=<L_Ku,N(u)−g_K+νΔu>, P_K=J_H−d_K=I_K−d_K−∂t A_K. ℳA,ℳI,ℳd,ℳP integrali po K∈[k,∞) kao prethodni rad; ne poistovjetiti s Pcrit ili enstrofijskim izvorom.
M_k(r)=∫_k^∞ L_K(r)dK=r S(k/r), 0≤M_k≤s0 r, M_k=0 za r≤k/4, radijalno Lipschitz s konstantom ≤s0+4=43/6 jer m'=S+xL a.e. Egzaktno
ℳI−ℳd=<M_k u,N(u)>−∫_k^∞<L_Ku,g_K>dK−ℳD,
ℳD=2ν∫r²[S(k/r)+c(k/r)]dα,
gdje dα=r|û|²dξ/2 i c(x) iz MOVING-DONOR02. ℳD je zbir viskoznosti unutar I_K i d_K; nije novi neovisni fizički viskozni kanal.

## 3. R³ niska/visoka dekompozicija (dovoljna ograda)
v=P_{r<k/8}u, z=u−v, C_z=||Λ^(1/2)z||²/2, B_z=||Λ^(3/2)z||²/2, L_v=(2π)^(-3/2)∫|q||vhat(q)|dq. N(v) nema potpore u M_k; M_k u=M_k z. Za T=−<M_k z,(v·∇)z>=−<z,[M_k,v·∇]z>/2, solenoidnost v daje |l·vhat(q)|=|p·vhat(q)|≤sqrt(|l||p|)|vhat(q)| za p=l+q. Lipschitz M, Cauchy u l i konvolucija daju |T|≤(43/6)L_v C_z. Za stretching −<M_k z,(z·∇)v>, na |q|<k/8, |p|,|l|≥k/8 imamo |p|/|l|≤2; m(p)≤s0 sqrt(2|p||l|). Isti Fourier Cauchy daje |stretch|≤2 sqrt(2)s0 L_v C_z. Zbroj koeficijenata <17. Ova uporaba integriranog M (Lipschitz) izbjegava pretpostavku glatkoće oštrog Q reza pojedinog L_K.
Neka S_{1/2} bude valjana homogena Soboljevljeva konstanta Hdot^(1/2)→L³ za vektore/tenzore. Hölder (3,3,3), M≤s0 r daju
|<M_k z,N(z)>|≤2 sqrt(2)s0 S_{1/2}³ sqrt(C_z) B_z.
Za povratni g, ∇L_K u ima Fourier potporu K/4≤r≤2K, |L_K|≤1. Cauchy s težinom r u normi u daje ||∇L_Ku||∞,op≤(2/π)K² sqrt(C_{b_K})≤(2/π)K² sqrt(C_z), jer b_K⊂z. Integracijom po dijelovima i Lerayem u testu,
|<L_Ku,g_K>|≤||∇L_Ku||∞,op (||b_K||²+||c_K||²)≤(8/π) K² sqrt(C_z) F_{K/4}, F_r=||P_{≥r}u||²/2.
Tonelli: ∫_k^∞ K² F_{K/4}dK≤(64/3)∫_{r≥k/4} r³ dε≤(64/3)B_z, dε=|û|²dξ/2. Zato s c_* = (19sqrt(2)/3) S_{1/2}³ +512/(3π),
ℳI−ℳd ≤17 L_v C_z+c_* sqrt(C_z)B_z−ℳD.
Ne tvrditi da je ova konstanta optimalna ili mala. U T³ potrebne su diskretne Fourierove i Soboljevljeve konstante; brojčani R³ koeficijenti nisu automatski ograde periodičkog prosjeka.

## 4. Most prema kvantilu i novi uvjet neto obnove
H=∫w dα, w=r²/(r²+k²), B_H=∫r²w dα, ℓ=∫w(1−w)dα/H. Za r≥k/8 w≥1/65, pa C_z≤65H. Bolje od B_z≤65B_H vrijedi egzaktno r²=(r²+k²)w, stoga
B_z≤B_H+k²H.
Na r≥2k, x≤1/2, S=s0, c(x)≥c_2=312857/5898240, a0=s0+c_2=18990617/5898240≈3.219709099664. Kako je w≤1 i donji r<2k daje ∫r²w dα≤4k²H,
ℳD≥2νa0[B_H−4k²H]_+.
Ako H≤h i c_* sqrt(65h)≤ν a0, kombiniranjem (bez dvostrukog trošenja) slijedi
ℳI−ℳd≤1105 L_v H +νa0(9k²H−B_H)
≤H[1105 L_v+νa0 k²(10−1/ℓ)].
Druga nejednakost koristi BRIDGE10 Jensen B_H≥k²H(1/ℓ−1). Dovoljan uvjet za nepozitivnu neto obnovu je 1/ℓ≥10+1105 L_v/(a0 ν k²). Fourier Cauchy daje L_v≤sqrt(E) k^(5/2)/(sqrt(5)π 8^(5/2)), pa stroža dovoljna premisa jest 1/ℓ≥10+0.27 sqrt(k E)/ν (0.27 zaokruženo prema gore). Ovo je izravni spoj s BRIDGE09 Q_1=k E. h mora zadovoljiti novi, potencijalno vrlo mali prag; NE poistovjetiti s dijagnostičkim hstar=C(0)/4 iz UNIFIED01 ili ranijim pragom BRIDGE10 bez minimuma. H=0 obrađuje se nulom. Dimenzije: L_v [T^-1], C_z,H [L_phys^4/T²], B_z,B_H [L_phys²/T²], c_* bezdimenzijski. Ograda ne dokazuje da se premise ostvaruju tijekom cijele proizvoljne putanje.

Na monotonom running-max kvantilu k_*(t), H≤h, ℳP+ dℳA/dt =ℳI−ℳd−k_*' A_k. Ako gornji dovoljni uvjet vrijedi kroz [s,t], tada ∫_s^t ℳP ≤ℳA(s)−ℳA(t)≤41h/4. To je potpisani, kumulativni budžet za proizvoljan broj ciklusa u uvjetnom režimu, bez resetiranja zalihe; ne ograničava ukupni pozitivni impuls iz svih zasebnih izleta bez kontrole ponovnog punjenja na međuprostorima. Ne slijedi kontrola k_*, niti uniformna ograda preostalog J_a+J_c. Ako ℓ veći od praga, test može biti neodlučan. Nije dokaz univerzalnog gašenja.

## 5. Stvarno izvršene lokalne provjere
Python Fraction check.py: 4001 racionalna radijalna kontrola, 1000 determinističkih sintetičkih spektralnih mjera (12 radijusa po mjeri, seed4303), 6000 usporedbi novih nejednakosti prolaze. Ovo provjerava radijalne i algebarske premise, ne punu R³ Soboljevljevu procjenu na NS putanji.
Zaseban initial_rhs.py: T³ 2π normaliziran prostorni prosjek. 48 početnih evaluacija punog advektivnog Fourierova operatora s Lerayem: izvorno shear polje i −u, ν=.001/.016, k=1,2,4,8,16,24 (24 kombinacije), te 24 perturbacije polarizacije/faze s istim osloncem seed4303 pri k=2,ν=.001. Neovisne formule J_H=−<Lu,g> i J(b)−J(c); integracija K analitičkim antiderivacijama između događaja K=4r i K=5r/18, double precision, bez mrežne K kvadrature. Uparivanja zahtijevaju samo izlaze na testnoj potpori, svi ulazni konvolucijski parovi zadržani. Maksimalni defekt integriranih bilanci 3.425e−12. 13/48 neto obnova >1e−10. Na istom izvornom polju pri ν=.001,k=2: ℳI−ℳd=+73.5700911915 uz ℳP=−3.06157345158; kod −u ista energija, H i ℓ, neto obnova −236.812836883. Pri ν=.016 izvorni k2 daje −1150.75050150. Posebno je važno da negativan ℳP može koegzistirati s pozitivnom obnovom. Uzorci nisu vremenske integracije, nisu neovisni statistički pokusi niti R³ realizacije; float početni znak nije intervalna certifikacija. Novi dovoljni R³ prag ne provjerava se prenošenjem periodičkih konstanti.

## 6. Svježi CI i provenance
LOCAL-DONOR02 run 49164207968 pri pregledu 4/6 success: 96³,128³,128fine i 192³ sign−. Novi 192−, job 151239850505, ν=.002,T=.08: na K6 0 pozitivnih uzoraka, peak P=−.0519048360562, signed_work=−.145793851049, pozitivna obnova 0; na K4 pozitivni impuls .0002425568570, pozitivna obnova .001491815882. Druga faza nije matched prostorno rafiniranje sign+; tailB .780245, tailQ .838936, screen false. 192+ i 256 u tijeku pri pregledu. UNIFIED01 8/8 + smoke, već auditiran u CORE-AUDIT-BRIDGE11. Nema nove DNS, rerun, native dispatch ili promjene postojećih kampanja.
Izvori: MOVING-DONOR02 prethodni blob 5fda58e469a9eeeef47814250fe754cc4ada597e (ispravljen), CORE-AUDIT-BRIDGE11, BRIDGE10, COMPOSITION01. HEAD pri početku 58ccfaf7aa522c41c4bff50d2288c507f4e984a0. Lokalna reprodukcija: check.py SHA256 1cfa05ad45a3f6acef29e6dcff1bd9c83f67427eb80faee64e6ae989e7836a1e; result.json 2f601269f3e32123734bef6ec41103154f33ccc58f2d30c31d582b02528f3eec; initial_rhs.py fcfaf0e2946426dc6bb28fa7975daad7e81b6ace8a882fbeeb51f8dd5d3ec628; initial_rhs.json 8ada8578e7a2cf58fc0af779c0c2bb806e9f3d6b56e75525a60fa6cd86f4b864. Izbor k/8, pragova, faza i seeda samostalan. Sljedeće: zadržati stvarne potpise komutatora umjesto velike c_* ograde, utvrditi je li novi uvjet ikad praktično ostvaren, kontrolirati vrijeme izvan dovoljnog režima i preostali J_a+J_c. R³ OPEN.

### Naknadni CI presjek u istom ciklusu
LOCAL-DONOR02 sada 5/6 SUCCESS; završio matched sign+ na 192³, job 151239850487, dt=.000625, T=.08. K6 nema pozitivnih uzoraka, peak P=−.0523797189123, positive_work=0, positive_renewal=0, signed_work=−.139792734570. K4 positive_work=.000260880543018, positive_renewal=.00208288423182. TailB=.7742173991, tailQ=.8345381803, screen false. Usporedba 96→128→192 sign+ pokazuje nestanak uzorkovanog pozitivnog K6 impulsa, ne kontinuumski dokaz. 256³ još radi. Lokalni ZIP s reprodukcijom ovog izvoda ima provjeren manifest i CRC.
