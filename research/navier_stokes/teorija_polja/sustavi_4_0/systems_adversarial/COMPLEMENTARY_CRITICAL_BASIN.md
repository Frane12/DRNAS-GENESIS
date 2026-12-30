# DRNAS — dva komplementarna sigurna bazena, jedan energetski sat
30.12.2026. **Egzaktne dovoljne klase na R³. Opće preživljavanje izvan njihove unije OTVORENO.**
Nastavak ENLARGED_SIGNED_SAFE_BASIN.md. U=||u||₂², Z=||∇u||₂², A=||Lu||₂², Q=UZ, Λ=L^(1/2), ν>0. Puni izvor N=−Π[(u·∇)u]. Q_c=16ν⁴/K⁴, K=C_S^(3/2), iz prethodnog dokaza.

## 1. Dodatna klasa koja nije ograničena nikakvim fiksnim Q pragom
C=||Λ^(1/2)u||₂², D=||Λ^(3/2)u||₂².
Homogena Sobolevljeva nejednakost ||f||₃≤c||Λ^(1/2)f||₂ ima npr. valjanu konstantu c=(2π²)^(−1/6), iz opće formule za d=3,s=1/2 (vidi König, formula 1.2, https://arxiv.org/abs/2210.08482). Vektorske/tensorske verzije slijede iz trokuta u L^(3/2) za sumu kvadrata komponenti; ista konstanta. Klasična regularnost malih kritičnih podataka nije nova, vidi Fujita–Kato, https://doi.org/10.1007/BF00276188.

Puna kritična bilanca:
C′/2+νD=⟨Λu,N⟩.
Budući da Λu je solenoidalno, Leray se uklanja samo u sparivanju, a
|⟨Λu,N⟩|≤||Λu||₃||u||₃||∇u||₃≤c³√C D.
Neka C_c=(ν/c³)². Strogi bazen C<C_c je forward invariant. Na glatkom prefiksu poslije ulaska C₀<C_c vrijedi
C′/2+(ν−c³√C₀)D≤0,
pa ∫D≤C₀/[2(ν−c³√C₀)].
Za nastavak:
P=⟨Lu,N⟩≤||Lu||₂||u||₆||∇u||₃≤C_S c√(A Z D).
Young daje Z′≤(C_S c)² D Z/ν, pa je Z na svim konačnim prefiksima omeđen i vrijedi standardni H¹ nastavak. D nije dodatno raspoloživa energetska rezerva; isti operativni zakon dokazuje drugi dovoljni ulaz. Nije iznesena rubna tvrdnja za C=C_c.

Za nenulto polje η=C/√Q∈(0,1] po spektralnom Cauchyju. U prethodnom bezdimenzijskom R=Q^(1/4)/ν opisu novi ulaz je
R√η<1/c³.
Nije dovoljno gledati samo R, jer η ovisi o stvarnoj raspodjeli frekvencija.

**Analitička neograničena familija:** f nenulto solenoidalno Schwartzovo polje Fourierova nosača u fiksnom kompaktnom annulu, skalirano tako da C(f)<C_c. g_n solenoidalno realno Schwartzovo polje s ||g_n||₂=1 i kompaktnim Fourierovim nosačem n≤|k|≤2n (n dovoljno velik da su nosači disjunktni). Može se uzeti skaliranje jednog realnog solenoidalnog paketa iz annula 1 do 2. Za p∈(1/2,1) uzmi u_n=f+n^(−p)g_n. Disjunktnost daje egzaktno U(u_n)=U(f)+n^(−2p), Z(u_n)≥Z(f)+n^(2−2p)→∞, C(u_n)≤C(f)+2n^(1−2p)→C(f)<C_c. Za sve dovoljno velike n, u_n je globalno regularan i ima Q(u_n)→∞ pri istoj ν. Stoga unija bazena nije omeđena nijednim konačnim pragom UZ. Ne tvrdi se da svi veliki Q imaju mali C.

## 2. Egzaktni zajednički sat i sektor cijepanja frekvencija
V=Q−C²≥0. Ako μ(dk)=|û(k)|²dk/U u Plancherelovoj normalizaciji, tada
V=U² Var_μ(|k|)=(1/2)∫∫(|k|−|p|)² |û(k)|² |û(p)|² dk dp.
Bilo koja jednakost ili procjena ovdje zadržava Q=C²+V kao jedan te isti proizvod, ne zbraja dva energetska budžeta.
(U²)′=−4ν(C²+V).

Unija dokazanih dovoljnih ulaza
B={Q≤Q_c}∪{C<C_c}
pokriva sve prethodno dokazane (proširene) produktne i ove kritične klase. Dok stvarni glatki prefiks ostaje izvan oba ulaza, Q>Q_c i C≥C_c. Postavi M=max(Q_c,C_c²).
Tada Q≥max(Q_c,C_c²+V)=M+(C_c²+V−M)_+.
Integracijom iste fizičke energije:
**U(t)²+4ν M t+4ν∫₀ᵗ(C_c²+V−M)_+ ds≤U₀².**
Dakle dokazano preživljavanje do vremena većeg od U₀²/(4νM), ili do vremena kad verificirani integral i M t zajedno potroše U₀²/(4ν), prisiljava ulazak u barem jedan bazen. Ako taj zbroj na glatkom rezu postigne granicu, tada U=0 ako nije bilo ulaska, pa je nulto stanje također u bazenu. Višak iz spektralne varijance skraćuje stvarni dovoljan horizont samo kad je integral certificiran na stvarnom prefiksu. Nije dokazana njegova donja ograda u budućnosti.

S oštrim skalarnim Sobolevljevim konstantama C_S=2^(2/3)/(√3 π^(2/3)), c=(2π²)^(-1/6), dobiva se Q_c=27π⁴ν⁴ i C_c²=4π⁴ν⁴, pa M=Q_c. Kritični bazen daje neograničeno širenje klase i mogući dodatni stvarni kredit V; ne tvrdimo da je najgori konstantni horizont još kraći od prethodnog Q_c rezultata.

## 3. Zajednička centrirana sila: uski spektar nije automatski trajno stanje
Koristimo istu ortogonalnost ⟨N,u⟩=0:
⟨Λu,N⟩=⟨(Λ−C/U)u,N⟩,
||(Λ−C/U)u||₂²=V/U=Z(1−η²).
Iz ||N||₂≤C_S c√(ZD) i Z²≤CD slijedi
|⟨Λu,N⟩|≤C_S c √C√(1−η²) D.
U stvarnoj bilanci uzima se manji od te i ranije c³√C D ograde. Time uskopojasni spektar može dati jaču trenutnu kontrolu čak kad C≥C_c. To nije dokaz da η ostaje povoljan tijekom vremena. Cjelovita zajednička dinamika η, Q i potpisanih projekcija N ostaje meta. 

Zadržavamo fazne certifikate na cijeloj povijesti, bez resetiranja; u terminalnom testu dovoljno je strogo ući u bilo koji od dva bazena. Globalna regularnost svih konfiguracija OTVORENA. ¾D₃ netaknuto.
