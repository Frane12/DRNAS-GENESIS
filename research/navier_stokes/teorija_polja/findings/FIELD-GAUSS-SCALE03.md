# FIELD-GAUSS-SCALE03 — lokalna anizotropija i potpisani rad
13.12.2026. · Nastavak FIELD-GAUSS-SCALE01–02. Analitičke nejednakosti za glatke nestlačive tokove na R³/T³; devet lokalno izvršenih periodičkih Fourier–Galerkin/RK4 integracija. R³ OPEN; bez intervalnog certifikata, native Core ili CI izvršenja.

## 1. Matrična ograda iz Gaussove kovarijance
Za σ>0, Hσ=exp(σΔ/2), v=Hσu, Σ=Hσ(u⊗u)−v⊗v, A=∇v(∇v)^T, S=sym∇v. Za Y~N(0,σI), W=u(x+Y)−v(x), E[W]=0, E[WW^T]=Σ. Na T³ koristiti periodičko proširenje i neograničenu Gaussovu varijablu.
Gaussova integracija po dijelovima daje E[WY^T]=σ∇v. Kovariancijska matrica para (W,Y) je PSD; Schurov komplement ili E[(W−∇v Y)(W−∇v Y)^T] daje Σ−σA≽0. Identitet je točan i kad je Σ degenerirana, bez inverzije Σ.

## 2. Ograda lokalnog prijenosa
Neka a_i≥0 i e_i budu svojstvene vrijednosti i ortonormirani svojstveni vektori Σ. Iz prethodne ograde |e_i^T S e_i|≤sqrt(a_i/σ), a Σ_i e_i^T S e_i=0. Za svako c∈R slijedi
|Π|=|−Σ:S|≤σ^(−1/2) Σ_i |a_i−c|sqrt(a_i).
Minimum Cσ(x) po c postiže se na ponderiranom medijanu a_i s težinama sqrt(a_i); dovoljno je provjeriti tri kandidata c=a_i. Za Σ=αI, Π=0 bez obzira na α. Ne slijedi da izotropija ostaje očuvana ili da koherencija nužno pada.
To je optimalna linearna ograda u relaksaciji koja koristi samo ograničenja tri dijagonalna elementa i nulti trag (dualnost LP), ne nužno optimalna u stvarnoj NS dinamici.
Druga lokalna ograda je Π≤trΣ·(−λ_min(S)). Definiraj Bσ(t)=∫min(Cσ,trΣ·(−λ_min(S)))dx. Tada J=∫Π≤Bσ≤2F sup(−λ_min(S)), uz F=E−||v||²/2. F' = J−D, D=ν(||∇u||²−||∇v||²). Za svaki prozor [s,t], F(t)−F(s)≤∫(Bσ−D). Negativan integral dovoljan je za pad; nije apriorna kontrola jer Bσ i D ovise o putanji. Za F>0 egzaktno J=2F ℓ_eff, ℓ_eff=∫Π/(∫trΣ); ℓ_eff može biti negativan. Ne dijeliti na F=0.

## 3. Izvršena numerika
Python audit.py uz NumPy. T³, volumni prosjek, ν=.04, σ=.12, T=.2. N16 dt=.01/.005 i N24 dt=.005; strogi komponentni rez |k_j|<N/4. Tri početna stanja (FIELD-3-0, njegov negativ, deterministički devet valnih vektora seed 20261213, E=.5). Isti početni Fourierovi modovi na mrežama. Devet integracija, 309 vremenskih snimki; nisu neovisni uzorci. Trapezna kvadratura.
N24, dt=.005:

| slučaj | F(0) | F(T) | ∫J | ∫D | ∫Cσ | ∫ lokalne kompresije | ∫Bσ | ∫ stare globalne ograde |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| base | .08868042646 | .08697230006 | .000556278 | .002264419 | .017885142 | .020682443 | .017021915 | .038487293 |
| reverse | .08868042646 | .08698306044 | .000567734 | .002265115 | .017886220 | .020691856 | .017025136 | .038516405 |
| random | .20101301091 | .18207481133 | -.001014011 | .017924284 | .052609040 | .058750022 | .049278367 | .109268746 |

Maksimalni defekt F'=J−D 5.56e−17; trag Σ 5.28e−16; najmanja uzorkovana svojstvena vrijednost Σ−σA 6.02398e−5; najveći uzorkovani |Π|−Cσ = −.00137132 (bez kršenja). N16 pri polovljenju dt: defekt integralne bilance base 5.8991e−8→1.4748e−8, reverse 5.9013e−8→1.4753e−8, random 2.1979e−7→5.4945e−8. N24 random F(T) razlikuje se oko .122% od N16 pri istom dt; ∫J se mijenja od −.001317052 do −.001014011, relativno oko 23% prema N16. Ne tvrditi prostornu konvergenciju rada. N24 ∫Bσ je ~55–56% manje od stare globalne ograde, ali je u sva tri slučaja iznad ∫D: nova dovoljna ograda ne certificira opaženi pad. Stvarni potpisani J i pozitivni lokalni dio nisu isto; ∫∫[Π]+ na N24 je .003053067, .003059011, .004351303. Zadržati poništavanje predznaka i kontrolirati rezidual.
Nema novog arhivskog 96³–384³ računa. Ovaj test nije kontinuumski certifikat i ne dokazuje univerzalnu kontrakciju. Sljedeće: potpisana prostorna i vremenska korelacija, ne samo anizotropija; provjeriti višeskalnu uniformnost i negativne kontrole. Glavni PDF neizmijenjen.
