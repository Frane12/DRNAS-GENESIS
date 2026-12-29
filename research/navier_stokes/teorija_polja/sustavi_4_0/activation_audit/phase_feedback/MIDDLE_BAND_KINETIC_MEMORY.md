# DRNAS • suženje srednjeg pojasa i kinetička memorija donora

**Analitički nastavak**, neforsirani 3DNS na R³, ν>0. Svi rezultati u nastavku uvjetni su na hipotetskom nizu dovršenih rekorda s e_j ≍ 1/j ili 1/log j na cijelom dovoljno kasnom repu. Ne dokazuju postojanje takve putanje. 3/4 D3 netaknuto.

## 1. Isti par, isti fizički operator

Z=||∇u||², U=||u||², Z_j=2^j Z₀, I_j=[t_j,t_{j+1}], Δ_j=|I_j|. N=-P div(u⊗u), R=u_t-νLu, L=-Δ. Na svakoj etapi e_j=(ν Z_j)^(-1)∫||R||². Iz ∥N∥²−∥R∥²=2νZ′ slijede Z≥(1−e_j/2)Z_j i νZ_jΔ_j≤U(t_j)−U(t_{j+1}) kad e_j≤1. Ni jedan od tih identiteta ne zadovoljava sam po sebi gornji budžet Σe_j.

Na rastućim rekordima niza h_j=Z_j² Δ_j/ν³, koji teže beskonačnosti prema polinomnoj donjoj ogradi stvarne cijene, koristimo normalizaciju k_j=Z_j/ν², u=νk_j v(k_j x,σ), σ=νk_j²(t−t_j). H=h_j, D=4h_{j−1}, δ=e_j+e_{j−1}/2. Na cijelom paru [-D,H] vrijedi z=||∇v||²<=2 i ∫||r||²=δ, r=v_σ−Lv=N(v)−2Lv. Koristimo stvarnu povijest do t_{j+1}, ne restart.

Podsjetimo na već izvedenu usporedbu s obrnutom toplinom: ζ(σ)=||∇e^{−(H−σ)L}v(H)||² je rastuća i log-konveksna, |z−ζ|<=2sqrt(δ). U tri ruba z=1/2,1,2. Zato H<=(1+o(1))D. Budući da H je rekord trajanja h_j, D<=4H. Na dovoljno kasnim rekordima H/2<=D<=4H. Teleskop i z>=1−e_j/2 daju 2(z̄_+−z̄_−)>=1/2−o(1), pri čemu su crte sredine na [0,H] i [-D,0].

Za fiksnu niskopropusnu Fourierovu projekciju P_q, ℓ=P_q v, S_ℓ=sim∇ℓ i G_ij=Σ_k ∂_k v_i ∂_k v_j, definiramo

    Y(q)=2||∇ℓ||²−<N(v),ℓ>=−<r,ℓ>=2z+<r,(1−P_q)v>,
    W(q)=Ȳ_+−Ȳ_−+∫ψ||P_q r||²,

gdje je ψ šator s vrijednostima 0,1,0 na −D,0,H. Izravno diferenciranje F_q=<N,ℓ>=∫S_ℓ:(v⊗v), uz v_σ=Lv+r, daje

    Y′(q)=−2∫ S_ℓ:G − 2<S_ℓ v,r>−||P_q r||²,
    W(q)=−2∫ψ[∫ S_ℓ:G + <S_ℓ v,r>].

Sve je potpisano, tlak u N i r dolazi iz punog Lerayeva operatora; S_ℓ nije cijeli G. Na ortogonalnom pojasu nastalom razlikom dva reza oba prikaza W su aditivna. Nije dopušteno zbrojiti W(q_+) i W(q_+)−W(q_−) kao dvije cijene.

## 2. Adaptivno oštriji VANJSKI rez

Ne moramo zadržati prvotni λ=δ^{1/4}. Koristimo cijelu povijest istog fluida iz energije derivacije, ne samo z<=2. Ako je H kasni rekord h_j, tada h_{j-i}<=H za i<=j, a (1+e_{j-i})h_{j-i}<=2H za dovoljno kasne rekordne H (konačni početak pokriva rast H). Iz

    ∫_{I_{j-i}} ||v_σ||² dσ <= 2^{-i}(1+e_{j-i}),
    |I_{j-i}| u jedinicama j = 4^i h_{j-i}

slijedi za σ u [-D,H], 1<=m<=j,

    ||v(σ)−v(σ_{j-m})|| <= sqrt(2H) Σ_{i=0}^m 2^{i/2}
                           <= sqrt(2H) 2^{m/2}/(1−2^{-1/2}).

Ako λ=q sqrt H<1 i m=floor(log₂(1/λ))∈[1,j], korištenjem stare enstrofije 2^{-m}, s univerzalnim C=7,

    max(||∇P_qv||, q||(1−P_q)v||) <= C sqrt λ.

Dokaz: svaki izraz je najviše 2^{-m/2}+q||v−v_old||, što je <=sqrt(2λ)+sqrt(2λ)/(1−2^{-1/2})<7 sqrtλ. Ni u jednom zbroju se ista etapa ne broji dvaput.

Sada uzmimo

    λ_j = δ_j L_j,    L_j→∞,    δ_j L_j→0,
    q_+ = λ_j/sqrt H,    K_j^new = k_j q_+ = λ_j/sqrt(νΔ_j).

Primjer L_j=δ_j^{-1/4} daje λ_j=δ_j^{3/4}; približnije rubu može se uzeti L_j=1+log(1/δ_j). Za dvije razmatrane stope m<=j za dovoljno velike j. Koristeći D>=H/2 i ∫||r||²=δ,

    |overline(<r,(1−P_q)v>)_+ − overline(<r,(1−P_q)v>)_-|
       <= (1+sqrt2) C sqrt(δ/λ) -> 0.

Nenegativna korekcija ∫ψ||P_q r||² ne smanjuje donju ogradu. Dakle

    W(q_+) >= 1/2−o(1).

Novi fizički vanjski rez je δ L_j /sqrt(νΔ_j), umjesto δ^{1/4}/sqrt(νΔ_j). Na fiksnom L_j=δ^{-1/4} vanjski rub smanjuje se faktorom δ^{1/2} uz očuvanje istog vodećeg donjeg koeficijenta. Gornja ograda W(q_+) nije dokazana.

## 3. Unutarnji rub; nema skrivene dodatne rezerve

Postavimo Q*=min{(νZ₀/U₀^{3/2})^{2/5}, sqrt(Z₀/U₀)} i Q_j=Q* 2^{2j/5}; q_−=Q_j/k_j. Za svaki fizički rez Q imamo (unitarni Fourier)

    ||P_Q N(u)||² <= Q^5 U₀²/(10π²),
    ||P_Q Lu||² <= Q⁴ U₀.

To daje kumulativno plaćeni niski dio od e_j; uz Z>=Z_j/2 dobivamo Σ e_j^low <=9. Na cijelom paru u jedinicama j, za ℓ=P_{q_−}v,

    2||∇ℓ||² <= 2·2^{-j/5},
    |<N(v),ℓ>| <= 1/(sqrt(10)π),
    ∫ψ||P_{q_−}r||² <= δ.

Stoga W(q_−)<=2/(sqrt(10)π)+o(1). Za jači unutarnji saldo smijemo birati q_-^small=q_-/(1+log(j+1)); tada W(q_-^small)=o(1), a fizički donji rub još uvijek raste eksponencijalno. Iz Δ_j<=U₀/(ν Z_j) i δ>=c/j slijedi q_−/q_+->0 za oba odabira. S originalnim Q_j za srednji pojas M=1_{q_−<|ξ|<=q_+} dobivamo

    W_M = W(q_+)−W(q_−) >= c_*−o(1),
    c_* = 1/2−2/(sqrt(10)π) ≈ 0.2986831515.

S manjim unutarnjim rezom koeficijent je 1/2−o(1), ali tada pojas uključuje nešto više donorskih frekvencija. To su dva testa ISTOG potpisanog rada, ne dvije cijene.

## 4. Donorska kinetička memorija u središnjem rezu

Označimo v_M=Mv, r_M=Mr, U_M=||v_M||², z_M=||∇v_M||², E_M=∫_{−D}^H||r_M||²<=δ. Iz aditivnosti,

    W_M = −<r_M,v_M>̄_+ + <r_M,v_M>̄_− + ∫ψ||r_M||².

Prava potreba nije samo veliki rezidual, već njegovo uparivanje s ISTIM donorskim poljem. Cauchy–Schwarz za oba intervala zajedno daje

    |<r_M,v_M>̄_+−<r_M,v_M>̄_−|
      <= sqrt(E_M) sqrt(H^{-2}∫_+U_M + D^{-2}∫_-U_M)
      <= sqrt(3 E_M max U_M/H).

Dakle za kasni par s W_M>=c_*/2>0 (E_M>0 nužno),

    max U_M >= (c_*/2−δ)_+² H/(3 E_M).

Sada je q_+ sqrt H=λ_j, a §2 daje sup z_M<=C²λ_j. Iz v_{M,σ}=Lv_M+r_M,

    ||v_{M,σ}||_{L²([-D,H];L²)}
        <= sqrt(δ)+sqrt(5) C λ_j^{3/2}.

Odaberemo li λ_j=δ^{3/4} ili δ(1+log(1/δ)), onda je λ_j^{3/2}=o(sqrtδ). Stoga

    sup_σ ||v_M(σ)−v_M(0)|| = O(sqrt(H δ)).

Rastav oko SREDIŠNJEG presjeka daje bez pretpostavljanja faze

    W_M = -<r̄_{M,+}−r̄_{M,-}, v_M(0)> + O(δ).

Ostatak nastaje iz produkta O(sqrt(Hδ)) i O(sqrt(δ/H)); ∫ψ||r_M||² je također O(δ). Iz W_M>=c_*−o(1) stoga slijedi stroga nužna cijena u samom početnom donorskom polju

    sqrt(3 E_M/H) ||v_M(0)|| >= c_*−o(1),
    U_M(0) >= (c_*−o(1))² H/(3 E_M)
           >= (c_*−o(1))² H/(3δ).

U fizičkim jedinicama, U_{(Q_j,K_j^new)}(t_j) = ν⁴ U_M(0)/Z_j, tj.

    U_{(Q_j,K_j^new)}(t_j) >= (c_*−o(1))² ν Z_j Δ_j/(3δ_j).

Ovo je stvarna kinetička masa u točno izdvojenom pojasu, na istom rezu. U relativnom L² smislu polje v_M preko cijelog para odstupa od središnjeg donora najviše O(δ). Nije dopuštena pretpostavka da gubi orijentaciju; zapravo mala cijena prisiljava jaku vremensku memoriju u tom pojasu.

## 5. Kinetička zakrivljenost kao isti potpisani rad

Egzaktno iz v_{M,σ}=Lv_M+r_M slijedi

    -<r_M,v_M> = z_M − (1/2) U_M′.

Stoga

    W_M = z̄_{M,+}−z̄_{M,-}
        + (1/2)[(U_M(0)−U_M(−D))/D−(U_M(H)−U_M(0))/H]
        + ∫ψ||r_M||².

Budući da sup z_M<=C²λ_j→0 i E_M<=δ→0, zahtjev W_M>=c_*−o(1) nalaže

    (U_M(0)−U_M(−D))/D−(U_M(H)−U_M(0))/H >= 2c_*−o(1).

Isto je pozitivan odstup središnje kinetičke norme od spojnice krajeva:

    U_M(0) − [H U_M(−D)+D U_M(H)]/(D+H)
       >= (2c_*−o(1)) HD/(H+D).

Fizička razlika srednjih nagiba kinetičke norme tog ISTOG pojasa mora biti barem (2c_*−o(1)) νZ_j. To je konkretna preostala potpisana reakcija; nije dodatni disipacijski član. Ako neko rješenje zadovoljava da je U_M(t_j)=o(νZ_jΔ_j/δ_j) na takvim kasnim rekordima, ili da razlika srednjih nagiba podijeljena s νZ_j ima limsup strogo manji od 2c_*, to isključuje razmatrane stope na cijelom repu.

## 6. Što se ovdje NE može zatvoriti

Obična energija ograđuje Σ νZ_jΔ_j, ne Σ νZ_jΔ_j/δ_j ni signed W_M po paru. Za δ_j≍1/j i h_j reda j⁸, potrebna fizikalna masa može i dalje biti reda j⁹ 2^{-j}; za δ_j≍1/log j odgovarajući red može biti (log j)^9 2^{-j}. To su samo kompatibilni redovi potrebnih cijena, ne stvarne NS putanje niti dokazi moguće singularnosti. Različiti parovi nemaju nužno disjunktne frekvencijske pojaseve. Biranje parnosti daje disjunktna vremena, ne automatsku jedinstvenu uporabu donora.

Zato ostaje napasti upravo potpisanu promjenu srednjih kinetičkih nagiba ili zajedničku povijest stvarne mase u svim tim rastućim fizičkim pojasevima. Ovo su uži testovi iz iste NS bilance, ne dokazana kumulativna gornja ograda. 3/4 D3 netaknuto. Globalna regularnost OTVORENA.
