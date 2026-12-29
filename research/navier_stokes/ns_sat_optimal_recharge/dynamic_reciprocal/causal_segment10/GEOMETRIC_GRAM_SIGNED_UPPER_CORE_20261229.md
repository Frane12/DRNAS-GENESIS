# DRNAS – CORE / GENESIS audit cjelovitog geometrijsko–Gram zahtjeva

29. 12. 2026. **PARCIJALNO DOKAZANO, GLOBALNA REGULARNOST OTVORENA.** Neforsirani glatki NS na R³, ν>0. Svi izračuni u ovoj bilješci izražavaju isti izvorni NS operator, bez nove alokacije ¾D₃. Privatni radni PDF-ovi i sirova polja nisu objavljeni. Stare račune i FAIL povijesti ne mijenjamo.

## 1. Potpisani srednjopojasni rad – neovisni CORE

U ranijim [srednjopojasnim rezultatima](../../../teorija_polja/sustavi_4_0/activation_audit/phase_feedback/MIDDLE_BAND_STRONG_CUT_CORE.md), na dovoljno kasnim strogim rekordima trajanja u pretpostavljenim repovima e_j≍1/j ili 1/log j, u jedinicama j vrijedi

    H=h_j, D=4h_{j−1}, δ=e_j+e_{j−1}/2, 1/4≤H/D≤1+o(1).
    W_M = 2(z̄_+−z̄_-)+o(1) ≥ b₀−o(1),
    b₀ = [8(2^{1/4}−1)−1]/log 2 = 0.741050291233704...

Pojas M se fiksira na paru [-D,H]. Prethodni dokaz donjeg praga vrijedi na kasnim strogim rekordima sa zadanim repovima; nije se oslanjao na novi gornji moment. Puni izvor ostaje N(v)=−Pdiv(v⊗v); r=v_σ−Lv=N−2Lv. Ako P predstavlja ortogonalnu projekciju na dio M,

    Y_P=−⟨r,Pv⟩,
    Y_P′=−2[∫ Sym∇(Pv):G+⟨(Sym∇(Pv))v,r⟩]−||Pr||²,
    W_P=Ȳ_{P,+}−Ȳ_{P,-}+∫ψ||Pr||².                              (1)

ψ šator 0,1,0. G_ab=Σ_k∂_kv_a∂_kv_b, ne konvektivno polje G(u). Zbroj se čuva prije apsolutnih procjena. Pojasevi su ortogonalni; vremenski parovi iste parnosti disjunktni, frekvencije ne moraju biti.

Uzmimo q=(δ/H³)^{1/5}, Λ_j=k_j q, k_j=Z_j/ν², i

    x_j=√(δ/H) q^{-1}||∇P_{≤q}v(0)||, y_j=√(δ/H)||P_{>q}v(0)||,
    X_j²=x_j²+y_j²=(δ/w_j) D_{Λ_j}(u(t_j))²,
    D_B(f)²=∫min(1,|ξ|²/B²)|f̂|².

w_j=ν Z_jΔ_j je kinetička cijena ovdje, ne I2-ponder. Iz ∫(||v_σ||²+||Lv||²)=3/2+δ i D≤4H, na paru x(σ)≤x=x_j+d_j, y(σ)≤y=y_j+d_j, d_j=√[5δ(3/2+δ)]→0. Visoki dio iz (1) i jedne zajedničke vremenske Cauchy daje

    |W_{M P_{>q}}|≤√(1+H/D)y+δ.                                  (2)

Niski dio: m=||∇P_{≤q}v||, S=Sym∇M P_{≤q}v. Za n jediničan, Fourierov faktor nᵀSn ima sferni kvadratni prosjek t²(1−t²)=2/15, t=n·ξ/|ξ|, zbog solenoidalnosti. Unitarna Fourierova konstanta i radijalni volumen daju

    ||S||_{∞,op}≤ b q^{3/2}m, b=1/(π√45).                         (3)

Ne zamjenjivati operatorsku normu Frobeniusovom. U L² prostorno Frobeniusovo ||S||₂≤m/√2, dok ||P_{≤q}v||∞≤q^{1/2}m/(π√3). Rastav Sv na niske i visoke faktore daje ||Sv||₂≤a q^{1/2}m²+b q^{3/2}m||P_{>q}v||, a=1/(π√6). Uz pozitivnu semidefinitnost G i ∫tr G=z, ∫ψz≤D/2+H, ∫ψ²=(H+D)/3, q^{5/2}H^{3/2}/√δ=1 slijedi

    |W_M|≤√(1+H/D)y+δ+6 b x+c(a x²+bxy),                         (4)
    c=2√(5/3).

**Ispravak zapisa zadatka:** c NIJE 2√5/3. Kvadrat ||Pr||² knjiži se samo u (2); donja ograda b₀ također ima cijeli brojnik podijeljen s log2.

Ako limsup avg X_j²≤1/4 na neograničenom nizu prihvatljivih parova, d_j→0 i Cauchy daju na podnizu A²=lim avg x², B²=lim avg y², A²+B²≤1/4. Gornja ograda je √2 B+6b A+c(a A²+bAB). Koristimo B≤√(1/4−A²)≤1/2−A² u linearnom članu te B≤1/2 u miješanom:

    avg |W_M| ≤ 1/√2+(6b+cb/2)A−(√2−ca)A².
    max≤1/√2+(6b+cb/2)²/[4(√2−ca)] = 0.734846780830559...

Neovisni CORE racionalni intervali: gornja [0.7348467808305590,0.7348467808305591), donja [0.7410502912337043,0.7410502912337044). Stroga kontradikcija je 0.0062035104..., ne procjena jedne faze. Ako bi liminf X_j²≤1/4, biramo beskonačan podniz s X_j²≤1/4+o(1), po potrebi jednu parnost; njegova sredina zadovoljava uvjet. Stoga liminf X_j²>1/4 na tim zapisima. Dodatna CORE provjera općenite parabole za r=√R daje gornju √2r+(6b+cbr)²/[4(√2/(2r)−ca)]; R=0.254 daje <0.74085085431638, pa je moguće blago pooštriti na >0.254. Nijedan od ovih testova ne dokazuje automatsku malenkost X.

Povijest do t_{j−m}, optimalni cijeli m najbliži log₂(1/((1+√2)λ)), λ=q√H, daje X_j²≤(C₀+o(1))(Hδ⁸)^{1/10}, C₀=(1+√2)(2^{1/4}+2^{-1/4})²=5+7√2/2=9.9497474683...<10. Stoga liminf Hδ⁸≥(4C₀)^{-10}>10^{-16}, uz navedene repove. Ovo nije uvjet koji se pretpostavlja u prethodnom donjem dokazu.

## 2. Terminalni prag – tablica i rubovi

Neka g=limsup log₂h_j/j<1, γ=1−g, E_*(Q)=||P_{>Q}u_*||². Geometrijski budući odabir strogih rekorda daje ||u(t_j)−u_*||≤C_s√w_j, pa X_j≤√(δ/w_j)D_{Λ_j}(u_*)+O_s(√δ). Iz E_*(Q)=O(Q^{-p}), 0<p<2, layer cake:
D_B²=2B^{-2}∫_0^B Q E_*(Q)dQ=O(B^{-p}). Dobiva se

    X_j²≤C_s[δ^{1−p/5} Z_j^{1−p} H^{3p/5−1}+δ].

Biramo p<5/3 ako je potrebno slabiti jaču pretpostavku; na odabranim rekordima H≥2^{(g−ε)j}. Strogo negativan eksponent proizlazi iz p>5γ/(2+3γ). Za g=0, p=1 prvi član δ^{4/5}H^{-2/5}→0. Tada X→0 i (4) proturječi donjem b₀. Automatski dostupan eksponent je svaki p<2γ/(1+γ), ne njegov rub.

| g | automatska granica (strogo ispod) | stari 3γ/(1+2γ) | stari 5γ/(2+γ) | novi 5γ/(2+3γ) | razmak |
|---:|---:|---:|---:|---:|---:|
|0|1|1|1.666667|1|0 (rub)|
|1/4|.857143|.900000|1.363636|.882353|.025210|
|1/2|.666667|.750000|1.000000|.714286|.047619|
|3/4|.400000|.500000|.555556|.454545|.054545|
|9/10|.181818|.250000|.238095|.217391|.035573|

Točan razmak γ(1−γ)/[(2+3γ)(1+γ)] pozitivan je za 0<γ<1. Za g=0 dovoljan je i E_*=o(Q^{-1}L(Q)^4), L=log Q za 1/j, L=log log Q za 1/log j (uz fiksnu dimenzijsku skalu); H≥cδ^{-8} i log Λ_j∼j log2 daju X²=o(δ⁴L^4)+O(δ)=o(1). Ta terminalna ograda još nije dokazana. CORE potvrdio sve eksponente i zajedničke pragove.

## 3. Harmonijska indukcija – audit i NOVI prijenos na I2

Neka e_j označava obrnuti toplinski akcijski višak, ne kinetički integral. Uz limsup j e_j≤1 na cijelom kasnom repu, a_j=ν∫_{I_j}Z, w_j=νZ_jΔ_j, (1−e_j/2)w_j≤a_j≤2w_j. Jedan fiksan visoki P=P_{>Q} na cijelom prozoru, Q=Q_*2^{2j/5}/j, m=floor(4j/5−20log₂j), F(t)=||Pu||². Na t_m, F≤CZ_m/Q²=O(j^{-18}). Na I_j, ||Nhat|| se ne odvaja od stvarnog R=N−2νLu: niski potpisani ⟨R,(1−P)u⟩=o(νZ_j) iz Lerayeve konvolucije i Q² U. Zato (2−o(1))a_j≤−∫_{I_j}⟨R,Pu⟩≤√(e_jw_j)(√F(t_j)+√((1+e_j)w_j)). Odatle F(t_j)≥(4−o(1))j a_j.

Egzaktno F′=2ν||∇Pu||²+2⟨Pu,R⟩≤(8/3)νZ+(3/2)τ′F uz τ′=||R||²/(νZ). ∫stage τ′≤e_i/(1−e_i/2), pa uniformno i≥m prirast do t_j≤log(j/i)+o(1). Integrirajući faktor daje F(t_j)≤Cj^{-18}+(8/3+o(1))Σ_{i=m}^{j−1}(j/i)^{3/2}a_i. Slijedi

    a_j≤Cj^{-19}+(2/3+o(1))/j Σ_{i=m}^{j−1}(j/i)^{3/2}a_i.

B_i=i^p a_i, p=53/4, koeficijent maksimuma konvergira u κ=(2/3)∫_{4/5}^1 x^{-p-3/2}dx=(8/165)((5/4)^{55/4}−1)=0.9941175547...<1 (racionalni test 5^55·8^4<4^55·173^4). Uvećanje početne konstante daje ograničen B, m→∞ i limsup B≤κ′limsup B za κ′<1 daju B→0. Dakle w_j=o(j^{-53/4}), Σj^12 w_j<∞, Σ_{i≥j}a_i=o(j^{-49/4}). Akcija brzinske derivacije daje jaki terminalni u_* s ||u(t)−u_*||=o(j^{-45/8}) za t≥t_j.

Na Q=Q_*2^j iz F′, B=sup_{t≥t_j}√F, B²≤Z_j/Q²+2Σa_i+2BΣ√(e_iw_i)=o(j^{-49/4})+B o(j^{-49/8}), E_*(Q)=o((log Q)^{-49/4}). τ′≥4νZ/U i harmonijski prozor od početka daju U(t_j)≥Cε j^{-1/2−ε}; energetski gubitak do T iznosi 2Σa_i=o(j^{-49/4}), pa U*>0. Nema širenja na 1/log j. Logaritamski pad sam ne kontrolira δ D_{Λ_j}²/w_j.

**Novi spoj s izvorom I2.** Za originalni rastući rekordni skup R_j stavimo E_j^R=∫_{R_j}Zdt≤a_j/ν. Ovo nije e_j. Hölder:

    log2=∫_{R_j}Y/M dt≤(∫_{R_j}Y³/M⁵ dt)^{1/3}(E_j^R)^{2/3}.

S potpisanom jezgrom k_T iz zasebne I2 bilance (c_I2=ν⁶/Z₀²), 0≤k_T≤2w/3, P(T)=Λ(T)+∫k_T D dt+O_data(1), D≥0, P≤(2/3)I2, Λ=c_I2∫_R Y³/M⁵. Obje pozitivne razlike I2−3P/2 zadržane. Za harmonijski podrežim:

    Λ_j≥c_I2 ν²(log2)^3 /a_j².
    ε_J=sup_{i≥floor(J/2)} i^{53/4} a_i→0,
    P(t_J)+C_data≥c' ε_J^{-2} J^{55/2}.
    P(t_J)/J^{55/2}→+∞, I2(t_J)/J^{55/2}→+∞.

Dakle za isključenje **samo te klase** dovoljan bi bio i neovisan O(J^{55/2}) upper za P na neograničenom podnizu. Nije dobiven upper. Opći I2/P upper O(J³) na neograničenom podnizu ostaje otvoren, kao i slabiji log-cilj koji traži puni dyadički red. Nije ponovno naplaćena kinetička energija ili D3; isti a_j daje jaču nužnu donju cijenu. Neovisni CORE potvrdio indukciju i ovaj prijenos, uključujući faktor ν⁸/Z₀².

## 4. Geometrijski most – točan potpis i toplinski opstanak

Univerzalno bez dijeljenja s N vrijedi −⟨N_t,u⟩=||u_t||²+ν Z′/2, pa na potpunom udvostručenju ∫−⟨N_t,u⟩≥νM_j/2. Na Z′>0 f=||N||>ν√A i ∫_{I_j∩{Z′>0}}||(I−n⊗n)N_t||≥νM_j/(2√U_j). To je zbroj na cijeloj uniji, ne cijena pojedinog kratkog uspona. Pri N=0 nema dijeljenja; identitet vrijedi.

Izvorni sektori ostaju B_j, izvorni niski P_L, χ_o/χ_f, i Q*=O_e O_l, e=u/√U,l=u_L/√U_L. Ako je U_L=0, O_l=Id. Na B disjunktnom od P_L imamo

    P_B Q*N=P_B N + h_L u_B, h_L=⟨N,u_L⟩/U;
    P_B Q*N_t=P_B N_t−C_t P_B e,
    C_t=⟨N_t,e⟩−⟨N_t,l⟩⟨l,e⟩;
    P_B (Q*)'N=h_L' u_B+h_L u_{B,t}+ C_t P_B e.

Zadnji C_t termin je vraćena skrivena komponenta, nije plaćeni N-dio. U zbroju dva zadnja izraza C_t se poništava egzaktno i ostaje stvarna derivacija visokog N i derivacija niskog orbitnog popravka; u Gramovoj normi to samo po sebi nije gornja ograda. Kada se niski rez miče, F_L' sadrži ∂P_L; zadržati ga i rubove. N bez derivacije nije ponovno naplaćen.

**Novi potpisani skalarnotangentni most.** Na istom normaliziranom paru i fiksnom srednjem M, x=Mv,y=MN, r_M=Mr, z_M=||∇x||², a_M=||Lx||²; F_M=⟨y,x⟩=2z_M+⟨r_M,x⟩. Iz pravila produkta:

    −⟨y',x⟩=||x'||²+z_M'/2−F_M'
            =−z_M'/2−a_M+||r_M||²−(⟨r_M,x⟩)'.

Tent integracija (ψ rubovi nula) daje egzaktno

    I_M := −∫ψ⟨y',x⟩ = W_M−(z̄_{M,+}−z̄_{M,-})/2−∫ψ a_M.

Na ranijem srednjem pojasu q_+=λ/√H, z_M≤Cλ, ∫a_M≤Cλ³. Stoga I_M=W_M+o(1)≥b₀−o(1). Fizikalni I_M=(νZ_j)^{-1}∫ψ[-⟨Mphys N_t,Mphys u⟩]dt. To je ugrađena stvarna reakcija sile, a ne samostalni normirani n' ili već relativni Gramov kvadrat.

**Toplinski gubitak na istom pojasu.** H_s=e^{−(H−s)L}, E_s=H_s−I, I_H=−∫ψ⟨H_s y',x⟩. Egzaktno integracijom po dijelovima

    I_H−I_M=∫ψ'⟨E_s y,x⟩+∫ψ⟨LH_s y,x⟩+∫ψ⟨E_s y,x'⟩.

||E_s||≤5λ², ||E_s x||≤C√H λ^{3/2}, ||Lx||_{L²time}≤Cλ^{3/2}, ||y||_{L²time}+||x'||_{L²time}≤C(λ^{3/2}+√δ). Stoga razlika O(λ³+λ^{3/2}√δ+λ²(λ³+δ))=o(1). Isti zaključak vrijedi za −∫ψ⟨(H_s y)',x⟩ jer je dopunski toplinski derivat o(1). Na cijelom paru je stvarna toplinska starost u pojasu ≤5λ², pa je stvarni pozitivni fresh age prag za kasni par neaktivan (χ_f=1 na tom pojasu). Uz U*>0 i g<3/4, donji rez A_j≥k_jH^{-2/3} je iznad oba izvorna fizička B-donja reza reda √M_j; uz propisani B-gornji rez √(4Abar(2M_j)/M_j) reda k_j (Abar=C M³), K_j=o(k_j) leži ispod. Tada srednji pojas ulazi i u stvarni primateljski B. Za g≥3/4 ne tvrdimo to uključivanje. Ovo je dvo-rekordna kontrakcija, ne identificira se sa stvarnim unutar-etapnim dvo-vremenskim kvadratom.

Preostala evazija je precizna: B izvan M, međurekordna memorija koja nije unutar-etapni par, Pdot kontrakcija prema drugim adjungiranim vektorima, i povratna rotacija unutar toplinsko-lag prozora. Arc nije donja ograda chord-a. Stare/svježe projekcije i mask migracija ostaju u istoj bilanci.

## 5. NOVO: kumulativno zatvoren skalarni dio stvarnog pomičnog projektora

Ovo jača raniju .4 ogradu za derivirani niski izvor na originalni squared-frequency cutoff Λ_L≤C_data(M_j/U_j)^{3/5}, ako je unutar cijele etape fiksan (i disjunktan od B). Pretpostavimo e_j≤1 na kasnom repu. Iz akcije i energetske jednakosti:

    ∫_{I_j}||u_t||dt ≤ √((1+e_j)w_j),  ∫_{I_j}|Z′|dt≤(1+e_j)M_j,
    w_j≤U_j,  U(t)≥exp[−e_j/(2(1−e_j/2))]U_j.

Vrijedi i bez pozitivnog terminalnog U; posljednja relativna kontrola dolazi iz τ′≥−2(log U)′. Fourierova konvolucija N_t=−Pdiv(u_t⊗u+u⊗u_t) daje ||P_LN_t||≤CΛ_L^{5/4}√U||u_t||. Stoga

    (1/M_j)∫|⟨N_t,u_L⟩|dt ≤ C M_j^{-1/4} U_j^{1/4}√w_j,

apsolutno zbrojivo po etapama (ν i referentne dimenzijske skale u C_data). To je nova ograda za N_t, NE ponovna naplata prethodno plaćenog N.

Za fiksan P_L, |h_L|≤CΛ_L^{5/4}√U, |h_L′|≤CΛ_L^{5/4}||u_t||+2νZ|h_L|/U. Pri bilo kojem toplinskom i fresh množitelju H_sχ_s (pozitivna kontrakcija), kontrahiranje h_L′u_B+h_Lu_{B,t} s H_sχ_s u_B daje normaliziranu cijenu

    ≤ C M_j^{-1/4} (U_j^{1/4}√w_j + U_j^{-1/4}w_j)
    ≤ C M_j^{-1/4}U_j^{3/4}.

Dakle i to je apsolutno zbrojivo. Na nulama u_L koristimo izravno kontinuirano proširenje P_B Q*: P_B Q*=P_B−P_Be⊗e+P_Be⊗u_L/√U, pa ne zahtijevamo diferencijabilnost pune Q* kroz nulu. Ako P_L mijenja prag unutar etape, ovaj dokaz ne uključuje (P_L)' i skokove; treba ih posebno zadržati. Operator se ne može obrnuti.

Preostali C_t P_Be iz §4 se u stvarnoj toplinski ponderiranoj skalarnoj kontrakciji s u_B svako vrijeme razlaže:

    C_t= (⟨N_t,u⟩−⟨N_t,u_L⟩)/√U,
    |⟨H_sχ_s C_tP_Be,u_B⟩|≤(U_B/U)(|⟨N_t,u⟩|+|⟨N_t,u_L⟩|).

Niski dio je već ograđen gornjim NOVIM računom. Globalni dio: ∫|⟨N_t,u⟩|≤CνM_j prema univerzalnom potpisanom identitetu i ukupnoj varijaciji Z. Na harmonijskoj klasi limsup j e_j≤1 §3 daje U*>0 i

    sup_{I_j}||u(t)−u_*||²=o(j^{-45/4}),
    E_*(Q)=o((log Q)^{-49/4}).

Budući da stvarni B ima donju fizičku frekvenciju ≥c_data2^{j/2} (U≤U0), sup_{I_j}(U_B/U)=o(j^{-45/4}). Prema tome

    Σ_j (1/M_j)∫_{I_j}|⟨H_sχ_s P_B (Q*)'N,u_B⟩|dt <∞

na toj klasi, za navedeni fiksni izvorni niski rez, uz stvarne toplinske faktore i χ_s. Isto vrijedi za stari ili svježi maskirani skalarni test jer su kontrakcije. Ovo je stvarno **kumulativno zatvoren skalarni geometrijski komutator** u u_B kontrakciji, uključujući nule i povratke. NIJE ograda operatorske norme, vektorskih tangenti u svim smjerovima, relativnih Gramovih kvadrata na izvornom lag-području ili (P_L)' pri pomičnom unutaretapnom rezu. Upravo ti smjerovi i lagovi ostaju otvoreni. Ne troši ¾D₃.

Neovisni CORE provjerio svaki faktor, znake, skaliranje, fiksni redoslijed Q*, toplinski gubitak i zbrojivost. Prijelazi vrijede samo uz eksplicitne hipoteze. Globalna regularnost OTVORENA.

## 6. Visoki samoizvor i izvorna I2 bilanca – ne povezivati neovisne funkcionalke bez dokaza

CORE provjerio [JOINT_INTERBAND_MATERIAL_HEAT_TAIL_CLOSURE](extreme_regeneration/JOINT_INTERBAND_MATERIAL_HEAT_TAIL_CLOSURE.md) §§1,4,5 i [ispravak prvotnog smjera A_v](https://github.com/Frane12/DRNAS-GENESIS/commit/91a4cf60ec4134e663c69c692157e91fdb011b70). G=(u·∇)u je stvarna neprojicirana materijalna konvekcija, N=−ΠG druga veličina. Visoki samoizvor povezan je s pravim dyadičkim toplinskim repom. Fnew=F_*(K/K0)(1+Z/Z0), K=K0 X^s, s=2/5, na rekordima Z=M daje fizikalni prag reda M^{7/5} na |G(x)|, ne Fourierovoj frekvenciji. Kombinirani F također ima Fold. Radijalna cijena Dr,F=ν∫_{|G|>F}|∇|G||²/(|G|+b) ima potrebnu donju ∫Dr,F≥cν² log X−C_data; kritični w=(1+log X)^{-1} daje ponderiranu nužnost log(1+log X) i istu nužnost zajedničkog potpisanog J_F. To je DONJA potrebna cijena, bez nove D3 alokacije; nije osigurana gornja cijena, niti usporedba s I2/P. Smjer pogrešne A_v ograde već je ispravljen u starom commitu; §§3–5 ne koriste staru donju ogradu.

Izvorni I2 je zasebna jednačina treće derivacije enstrofije s S=Q5+νR4+ν²R3−4ν³A4(v), pozitivni dio uzet nakon zajedničkog trenutnog zbroja. Drugi funkcional P=∫k_T S, k_T je povijesna nenegativna jezgra, ne izbacuje se negativni S na padovima. Točno P=Λ+∫k_T D+O(1) uz D≥0, i I2=(3/2)P+∫(w−(3/2)k_T)S_++(3/2)∫k_T S_−. Oba dodatka ostaju. CORE potvrdio jezgru, no N_t/Gram i materijalna G-cijena nisu dokazani kao gornja ograda I2. Opći cilj I2(t_J)≤C(1+J³) nije zatvoren.

## 7. NEMESIS – odvojeni gateovi (stvarni originalni t=0)

[Izvorni matched zapis](NEMESIS_REFINED_FIRST_DOUBLING_STRICT_MATCHED.md), [run 52281715495](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52281715495), source c6b96b5ba1580446b41af94f04036beb281aafec: N320 h=3.5e−5, N320 dt/2=1.75e−5, N352 h=3.5e−5. Originalni t0 U0=100.010016,Z0=1348.250064,ν=10^-8, točne četiri konjugirane mode-pair konfiguracije, invariantna rešetka Γ=3Z×4Z×2Z, bez resetiranja. 1740/3479/1740 SHA replay zapisa, selfgate=true, gate=true. H² temporal 6.716859999483622e−13, spatial 3.010881515517339e−7 (<10^-6). Signed summary relativni temporal 5.6281654e−8, spatial 1.00959585e−14; moments 4.14450153e−13 i 8.95914728e−15. Source quadrature J defect ispod originalnog gatea. Ovo je stvarni numerički **PASS prvog originalnog record matchera**, na periodičkom Galerkinovom modelu. N224 raniji H² 4.058e−4 >1e−6 ostaje FAIL, nije anuliran. Ovo ne znači prihvaćanje nove G-cijene ili I2 integrala, niti drugi rekord.

Neovisni NEMESIS ponovno je preuzeo tri pune javne izvorne ZIP arhive (bez nove evolucije, reprodukcijski kod [audit_terminal_high_20261229.py](audit_terminal_high_20261229.py)) i provjerio byte SHA. Na svakom stvarnom terminalnom Fourierovu polju ponovno je izračunao puni G=(u·∇)u i v=sharp high-pass u, K=K0 X^.4, Pv=−⟨Lv,(v·∇)v⟩, Prec=−⟨Lv,(u·∇)u⟩, Dv=ν||Lv||². Sve su volumne sredine periodičkog polja, puna enstrofija ima ∂Zhigh=2(Prec−Dv). Dealiased rešetka (108,80,160)/(120,88,176) >3cut; fizički K na terminalu [5.2780316433841,10.5560632867682,21.1121265735364,42.2242531470728].

| K0 | primary Pv−Dv | primary Prec−Dv | dt/2 Pv−Dv | dt/2 Prec−Dv | N352 Pv−Dv | N352 Prec−Dv |
|---:|---:|---:|---:|---:|---:|---:|
|4|−106.8553339750518|30985.96550655872|−106.85533397511938|30985.965506566998|−106.85533397505232|30985.96550655876|
|8|−.21305832727631208|15574.80022723264|−.21305832727489793|15574.80022724303|−.21305832727669619|15574.800227232674|
|16|−.000245145132826381|1432.4053845604492|−.00024514513283175324|1432.4053845613903|−.00024514513288454646|1432.4053845604813|
|32|−1.8457564595e−7|1.726069368643681|−1.8457564595452877e−7|1.7260693686412516|−1.8457565652783278e−7|1.7260693686755|

**Potvrđeno:** visoki sektor ima pozitivan stvarni neto rast i negativan visoki samoizvor na sva četiri terminalna reza u sve tri lane. Dakle miješani/lower donors mogu financirati stvarni rast. Ovo je jedna terminalna provjera (12 parova predznaka), ne uniformna tvrdnja ili cijeli integral. Potpiši stare/visoke članove zajedno; iz toga ne slijedi upper.

- N320 ZIP SHA256 0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06; terminal SHA 41e3d1897b08c4e1ef0f8736c7dede19d0412d2fb554c42063a940369245d4ba.
- dt/2 ZIP SHA 880b7dd0be2a23fc135222a8d24ea85ebbe991f794ea0cc956d83fc7085fa31d; terminal SHA 03048de87f97b35cfe3969cbea5fede6c816c10cef8721879e36abe2587007a2.
- N352 ZIP SHA 74260996bd7ef00491fcb5689001322aee621be390e6e3af6a55bb944eadec05; terminal SHA cd1c250f8677812227efec2043894126590644514414a73a0ba085dd8e8ead61.
- Matcher ZIP SHA 3c1e5a980ae02f2b7aaadc693f3996ed755fac15833352d4b9d2f7ba6b89ca70.

Prijašnjih 15 primarnih i 6 kontrolnih stanja (4a1b0a7) daju uzorkovani cijeli high-self račun; trapezoid full log action .692524870011 prema log2 .693147180699, defekt −.00062231. To nije certifikat novog kontinuiranog integrala G-cijene. Dodatna 45-field G bilanca (workflow52352219260, artifact 18073777894 ZIP SHA32f2ffa42466d4cf9ae6efe80c66dac00b493ecc6c9d083b86cf990b586bbf03) koristila je neograničenu ψ log entropiju, ne verificirani F∼M^{7/5} prag. Njezin J Simpson 2.086294136 vs endpoint+radial2.086255584, defekt 3.855e−5; ne zaključavati kao novi lokalizirani PASS.

**Odvojeni S_G = Galerkinov Z''' +4ν³A4(u_G)** iz I2 probnog testa nije konvektivni G. 24³/32³ vrijednosti ∫X^{-3}[S_G]_+ 2.00033/2.55957 su za drugi originalni seed16, ν=.04, U0=1, 0<|k|²≤4, T=2, na torusu, ne za ekstremni N320 original. Stoga je prostorna provjera tog funkcionala FAIL/nepotvrđena. N48 broj −2.144043 u radnom PDF-u je drugi, potpisani pokretno-pojasni S, ne pozitivni S_G integral. Za provjeru 3.4 treba ponoviti isti seed16, isti S_G, isti vremenski rez i kontrolu h; N320 match ekstremne putanje ne može ispraviti to nepodudaranje. Ne povećavati toleranciju ni prepisivati druge brojke. 

## 8. Ukupni status

- PASS: egzaktna orijentacijska akcija kroz sve povratke; uvjetni skalarni geometrijski komutator na harmonijskoj grani s fiksnim izvornim niskim rezom; oštriji W upper i nužni X, hδ⁸ prag, terminalni eksponenti, harmonijska indukcija; veća nužna donja cijena P/J^(55/2) na toj grani; nužna lokalizirana G cijena; numerički izvorni matcher i novi terminalni sign test.
- OTVORENO: opća I2 kubna gornja, kumulativni komutator u punom vektorskom Gramovom testu i u svim režimima, stvarna unutar-etapna srednja relativna interferencija; g>0 terminalni jaz, g=1 rubni hrapavi trag, 1/log j harmonijska indukcija; kontinuirano certificiranje nove G-cijene kroz sve rekorde. S_G rezolucijski test nije prošao.
- Ne postoji prihvaćen drugi potpuni rekord ili univerzalna asimptotska numerička sekvenca. X_j²,w_j,e_j i W_M na disjunktnih SLOW parovima nisu dostupni iz jednog prihvaćenog udvostručenja; umjesto izmišljenih brojeva UNKNOWN/NOT APPLICABLE. Rezerva ¾D₃ netaknuta. **Most nije zatvoren. Globalna regularnost OTVORENA.**
