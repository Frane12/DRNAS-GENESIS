# Kumulativni troosni geometrijski manjak i zajednički tlačni tok

2027-01-01. Nastavak bace69129, f398110, 7ad79c5 i eaa58d0; neovisno o maloj periodičkoj Picard klasi na 7c25ac67. **GLOBAL REGULARITY OPEN. ¾D₃ netaknuto.** Dvije egzaktne dekompozicije, stroža globalna brzina rasta, i prirodna uvjetna meta za sve grane. Numerika je puna periodička Galerkin evolucija, ne R³ dokaz.

## 1. Geometrijski manjak bez odvajanja osi

Na glatkom neforsiranom inkompresibilnom prefiksu R³ (ili periodičkoj domeni), uz integrabilnost koja opravdava donje salde, A=∇u, A_ij=∂_j u_i, S=sym A, ω=curl u, m=|ω|², r=|A|_F, P=ω·Sω, q=tr A², T=tr A³, H=∇²p, −Δp=q. Z=∫r²/2, D=∫|∇A|², E=∫|u|²/2. U R³ npr. glatki konačni H^s prefiksi s dovoljno s daju potrebnu integrabilnost; u periodičkom slučaju sve granice su periodičke. Puni gradijent zadovoljava L A=−A²−H, L=∂t+u·∇−νΔ.

Neka λ=λ_max(S)≥0, a=1/√6, C=2/(3√6). Iz tracefree svojstvenih vrijednosti S slijedi tr S³=3λ³−(3/2)λ|S|². Iz A=S+Ω, Ω²=(ω⊗ω−mI)/4, slijede T=tr S³+3P/4 i r²=|S|²+m/2. Dakle

P−(2/3)T = P/2−(2/3)tr S³ = λr²−2λ³ − (λm−P)/2.

Polinom C r³−λr²+2λ³=2(λ−ar)²(λ+2ar). EGZAKTNO:

P = C r³ − D_shape − D_align +(2/3) T,        (1)

D_shape=2(λ−ar)²(λ+2ar)≥0,
D_align=(λm−P)/2 = (1/2)Σ_i(λ−λ_i)|ω·e_i|²≥0.

Vrijedi i pri sudaru svojstvenih vrijednosti, bez odabira jedinstvene svojstvene osi ili dijeljenja r/|ω|. Točno su dva manjkova: relativni oblik svih triju deformacijskih osi i poravnanje vrtnje sa stvarnim maksimalnim smjerom rastezanja. Oni nisu nove fizikalne disipacije niti rezerva; to su nenegativne razlike od idealnog algebarskog kapaciteta.

Za tracefree A, T=3det A=div(adj(A) u), gdje adj(A)=cof(A)^T=A²−qI/2. Piola ∂_j(cof A)_ij=0. I q=div(Au), jer ∂_i A_ij=0. Zato ∫q=∫T=0. Na R³ cutoff granice nestaju: Au∈L¹ i adj(A)u∈L¹ (A∈L²,u∈L∞). Integriranje (1) daje točan zbroj na CIJELOM FLUIDU:

∫P = C∫r³−∫D_shape−∫D_align.                (2)

To nije pointwise gornja ograda P≤Cr³. Lokalno T ima stvarni potpis i ne smije se izbaciti. Na pojedinačnoj zoni W njegova kontribucija je −(2/3)∫∇W·adj(A)(u−b(t)), za proizvoljan prostorno konstantni b (Piola).

## 2. Još stroža zajednička brzina rasta: dva kompatibilna null toka odjednom

M(t)=||r||∞ na stvarnom glatkom prefiksu. Za sve tracefree A, sve M≥r, d=33/200, c=99/100, χ=6/25 vrijedi

D_M := χ M r²−P+c T+d M q ≥ 0.              (3)

Dokaz potpuno algebarski. Za r>0,M>0, postavi x=λ/r, b=|S|²/r², τ=r/M. Imamo 0≤τ≤1, 0≤x≤√(2/3), (3/2)x²≤b≤min(6x²,1). Posljednja dva ograničenja slijede iz tracefree trojke: za fiksnu maksimalnu λ, druga λ₂∈[−λ/2,λ], treća −λ−λ₂. P≤λm i 1−3c/4>0, pa

(P−cT−dMq)/(Mr²)
≤ τ[(2−3c/2)x−3cx³+(3c−2)xb]+d(1−2b).      (4)

Afino u τ, dosta τ=0 ili 1. Za τ=0, ≤d<χ. Za τ=1 optimiziraj b na rubu stvarnog intervala. Promjena predznaka u x*=33/97, a x*<a=1/√6.

* x≤x*: b=3x²/2. Gornji polinom f₁=.165+.515x−.495x²−1.515x³. Jedini nenegativni vrh rješava .515−.99x−4.545x²=0; egzaktno je u [.244,.245], unutar x*. Ograda preko tih racionalnih krajeva je 374525941/1562500000=0.23969660224<χ.
* x*≤x≤a: b=6x². Polinom f₂=.165+.515x−1.98x²+2.85x³. Derivacija .515−3.96x+8.55x² ima negativnu diskriminantu i pozitivna je. Maksimum je na a.
* x≥a: b=1. f₃=c(3x/2−3x³−1/6), maksimalno na a. Oba posljednja slučaja daju c(a−1/6)<c(.409−1/6)=.23991<χ.

Racionalne decimalne vrijednosti u dokazu su EGZAKTNE. Na r=0 izvorni (3) vrijedi bez dijeljenja. Ove dvije null forme su kompatibilne iz istog gradijenta; ne zbrajaju dva neovisna maksimuma. Konstanta χ nije tvrdnja o optimalnosti.

Integriranjem (3), uz ∫q=∫T=0, dobivamo

∫P = 2χ M Z−∫D_M,
Z' = (12/25) M Z−∫D_M−νD.                  (5)

Dakle **Z'/Z ≤ 0.48 M−νD/Z**. U odnosu na (2) i r³≤M r² (koeficijent 4/(3√6)≈.544331), ovo je čvršća ograda maksimalnog sata za oko 11.82%. Ne zabranjuje neograničen M. Više informacija ostaje u exact D_M, ne u samoj novoj konstanti.

## 3. Puni lokalni saldo i isti tlak

A:A²=tr S³−P/4=T−P, S:H=div(A∇p). Iz pune jednadžbe:

L(r²/2)=P−T−S:H−ν|∇A|².

Uvrsti (1), odnosno (3):

L(r²/2)=C r³−D_shape−D_align−ν|∇A|²−div(J_1),
J_1=adj(A)(u−b)/3+A∇p,

L(r²/2)=χ M r²−D_M−ν|∇A|²−div(J_2),         (6)
J_2=(1−c)adj(A)(u−b)+A(∇p−dM(u−b)).

b=b(t) je proizvoljna prostorno konstantna baza; oba toka imaju istu divergenciju i pri b=0. Također se može oduzeti konstantni gradijent tlaka iz A∇p (div(A konst)=0). Nema neovisnog namještanja q,H,u, niti tri odvojene tlačne sile. U J_2 ostaje baš zajednički tlak i brzina pod ISTIM A. Puna izvorna viskoznost je samo jednom u (6).

Za glatku vremenski ovisnu težinu W:

d/dt ∫W r²/2 = ∫(∂t W+u·∇W+νΔW)r²/2 + ∫W(χ M r²−D_M−ν|∇A|²)+∫∇W·J_2.    (7)

Za stvarni backward adjungirani W s ∂t W+u·∇W+νΔW=0 prvi kanal nestaje egzaktno; nije pretpostavljen lokalni materijalni maksimum. Ako je Σ W_i=1, tada Σ∇W_i·J_2=0 u zajedničkom računu. Znak pojedinog toka nije univerzalan, i iz (7) se ne može izostaviti dotok u aktivnu zonu. Isto za J_1. To je način pratiti obnavljanje geometrije uz stvarne rubne razmjene punim tlakom.

## 4. Fizička cijena kroz prirodne rekorde: uvjetni all-branch most

Na bilo kojem stvarnom prolazu [s,t] s Z>0, iz (5):

(12/25)∫_s^t M−log[Z(t)/Z(s)] = ∫_s^t (∫D_M+νD)/Z.     (8)

To nije procjena izoliranih maksimuma, nego točan kumulativni manjak istog fluida. Za hipotetski singularni put, R_j=2^jZ0, I_j=[t_j,t_{j+1}] prvi dosezi, X_j=(R_j/ν³)∫_{I_j}Z. Posljednji stvarni prolaz J_j=[s_j,t_{j+1}], s_j posljednji doseg R_j, ima Z≥R_j i |J_j|≤ν³X_j/R_j². Ne smije se ta nejednakost automatski upotrijebiti za cijeli I_j s povratima. Puna prethodna povijest ostaje u u; J_j služi samo nužnom posljednjem prolazu.

Definiraj Λ_j=(12/25)∫_{J_j}M>0, V_j=ν∫_{J_j}D/Z≥0, stvarnu potpisanu učinkovitost
η_j = (∫_{J_j}(∫P)/Z)/Λ_j = (log2+V_j)/Λ_j = 1−(∫_{J_j}(∫D_M)/Z)/Λ_j ∈(0,1].

Prethodna uniformna prirodna ograda M≤K(2R_j)²/ν³ na kasnom I_j dokazana u bace69129 §2 vrijedi za sve X_j. Stoga Λ_j≤(48K/25)X_j, pa X_j≥(25/(48K))(log2+V_j)/η_j. Obična kinetička bilanca Σ X_j/R_j≤E0/(2ν⁴) daje NUŽNO za svaku hipotetsku konačnu singularnost:

Σ_j (log2+V_j)/(R_j η_j) < ∞.                (9)

Posebice ako (a) η_j≤C(1+j)log(2+j)/R_j za sve kasne j ili (b) općenitije Σ1/(R_jη_j)=∞, nespojivo je s beskonačnim rekordima bilo koje grane. A s X_j≤M0 zahtijeva η_j≥c/M0 na SVAKOM kasnom posljednjem prolazu: čak i podniz η_j→0 zatvorio bi tu omeđenu granu. U neomeđenoj B η_j→0 SAMO PO SEBI ni približno nije dovoljno: npr. algebarski η_j=2^(−j/2), X_j=C2^(j/2), V_j=0 zadovoljava obje konvergentne potrebne serije (nije NS put). Uvjet (9) još nije opća regularnost, ali daje fizički cilj za zajednički deficit, jednostavniji od odvojenog skalarnog maksimuma. Ne proglašavamo numerički trend dokazom (a).

## 5. NEMESIS: puni oblique 3D pokusi, isti tlak, osam prostornih zona

Repo solver reproducira stvarnu punu periodičku neforsiranu dinamiku iz 7ad79c5/eaa58d0, u ortonormalnim kosim osima e1=(1,1,1)/√3, e2=(1,−1,0)/√2, e3=(1,1,−2)/√6. Fizičke frekvencije sqrt(3),sqrt(2),sqrt(6); u=(sin Y+εcos Z, ε(sin X+sin Z), sin X), u nastaje projekcijom na solenoidalni prostor. RK4, dealiased Leray. Puni tlak iz Poissona na proširenoj mreži. U lokalnom računu zadržan je stvarni Galerkin projection residual e i njegov A:∇e, ništa mu se ne pripisuje kao fizički izvor. Računa se svih 8 glatkih fiksnih zona W_σ=Π_i(1+σ_i cos X_i)/2, njihove tri derivacijske osi, potpisani advective/diffusive flux i J_1,J_2. (7) provjerena sa statičnim W, ne tvrdimo da su to trajne materijalne zone. M u numerici je SAMPLE MAX na proširenoj mreži (nije certificirani kontinuumski sup). Prvi dosezi su sampled hits; vremenski integral trapez, log koristi stvarni omjer na čvorovima. Nema resetiranja brzine.

Reproduce in three controls:
```
python audit_joint.py
python geometry_joint.py --out joint_primary.json
python geometry_joint.py --dt .01 --out joint_half.json
python geometry_joint.py --N 18 128 18 --dt .02 --out joint_spatial.json
python geometry_joint.py --nu .005 --T 7 --out joint_visc.json
python geometry_joint.py --eps .15 --T 6 --out joint_pert.json
```

Dva postotka u tablici različite su opservable: geometrijski manjak je ∫(D_shape+D_align)/Z podijeljen s idealnim ∫Cr³/Z; η je potpisana proizvodnja podijeljena sa zajedničkim satom iz (8). Oba su računata kroz cijeli sampled record.

| pokus | rekord | t | Z/Z0 | geometrijski manjak (%) | učinkovitost η | log closure |
|--|--:|--:|--:|--:|--:|--:|
| primary | 1 | 1.30 | 2.013717 | 52.87635 | 0.393263 | -4.014e-5 |
| primary | 2 | 2.24 | 4.008671 | 60.98735 | 0.311133 | -4.862e-6 |
| primary | 3 | 3.42 | 8.006648 | 79.12891 | 0.166530 | 1.256e-6 |
| primary | 4 | 5.02 | 16.059433 | 89.36197 | 0.085177 | 1.603e-6 |
| half | 1 | 1.30 | 2.013717 | 52.87374 | 0.393286 | -1.004e-5 |
| half | 2 | 2.24 | 4.008671 | 60.98706 | 0.311135 | -1.217e-6 |
| half | 3 | 3.42 | 8.006648 | 79.12893 | 0.166530 | 3.130e-7 |
| half | 4 | 5.02 | 16.059434 | 89.36198 | 0.085177 | 3.997e-7 |
| spatial | 1 | 1.30 | 2.013718 | 52.87634 | 0.393247 | -4.014e-5 |
| spatial | 2 | 2.24 | 4.008692 | 60.98717 | 0.311089 | -4.862e-6 |
| spatial | 3 | 3.42 | 8.006755 | 79.12876 | 0.166439 | 1.256e-6 |
| spatial | 4 | 5.02 | 16.061385 | 89.36106 | 0.084567 | 1.640e-6 |
| pert | 1 | 1.26 | 2.002087 | 52.72752 | 0.371994 | -4.052e-5 |
| pert | 2 | 2.16 | 4.036275 | 59.90709 | 0.260745 | -5.829e-6 |
| pert | 3 | 3.18 | 8.071886 | 77.25757 | 0.131424 | 5.952e-6 |
| pert | 4 | 4.12 | 16.024338 | 83.20847 | 0.076333 | 6.516e-6 |
| visc | 1 | 1.40 | 2.002877 | 52.49954 | 0.395677 | -4.542e-5 |
| visc | 2 | 3.00 | 4.013969 | 66.44600 | 0.271539 | -5.604e-6 |
| visc | 3 nedovršen | 7.00 | 1.358357 | 81.82680 | 0.149852 | 1.522e-5 |

Maksimalne relativne pogreške algebra/instantaneous cijele serije (uključuju sve vremenske čvorove u get):

```json
{
  "pointwise_cubic": 3.368876236241608e-15,
  "negative_deficit": 0,
  "betchov_null": 7.511962059332509e-18,
  "trace3": 2.7402177248944587e-16,
  "poisson": 1.3051248838707686e-15,
  "full_gradient_PDE": 2.6726646720488776e-14,
  "zone_balance": 7.938157386962823e-16,
  "partition_flux_zero": 9.481071337051341e-17,
  "zone_betchov_flux": 1.306198479544393e-16,
  "negative_joint_clock_defect": 0,
  "joint_clock_zone_balance": 7.502492045385799e-16,
  "joint_flux_partition": 4.2873396398370055e-17,
  "global_enstrophy": 7.289498912346756e-14,
  "gradient_storage": 7.469105360838397e-16
}
```

Na baznom polju od prvog do četvrtog rekorda geometrijski manjak poraste 52.876%→89.362%, uglavnom komponenta poravnanja (50.086%→83.729% idealnog kapaciteta); η opadne 0.39326→0.08518. Pola koraka i gušća mreža potvrđuju isti trend, ali η na četvrtom prostornom kontrolnom čvoru 0.08457 nije identičan. Četvrta kontrola ima isti sampled t=5.02, Z/Z0 16.061385 vs 16.059433. Jača neosnosimetrična perturbacija ε=.15 daje također pad η, ali drugačije geometrijske postotke; nikakva neovisnost o početnom polju nije pretpostavljena. Viša ν daje samo dva kompletna rekorda u izmjerenom prozoru, nakon čega Z/Z0 padne na 1.35836. Posljednji red nije rekord i η u njemu samo dijagnostički omjer, ne veličina iz dokaza (9).

Na četvrtom baznom rekordu integrirani potpisani pressure flux J_1 među 8 zona ide od −0.0341209 do +0.0348106 (jedinice stvarnoga r²/2 integrala), zajednički J_2 od −0.102439 do +0.106091. Zbroj fiksnih zona poništava tok po konstrukciji, te je provjeren numerički; nije pretpostavljena lokalna negativnost. Trenutna lokalna bilanca zatvara do oko 8e−16 relativno, i puni gradijentni PDE do oko 3e−14 relativno. Vremenski log closure nije roundoff: trapez na prvom rekordu oko 4e−5, dt/2 oko 1e−5. Kontinuumske prirodne mikroskale nisu razriješene, SAMPLE MAX nije strogi supremum, a podudaranje tih opservabli nije dokaz globalnosti.

Racionalni audit: f₁ upper 374525941/1562500000 <6/25, f₃ upper 23991/100000 <6/25. 100000 reproducibilnih random tracefree matrica i dvije izravne skoro optimalne geometrije; realizirani skorovi skoro optimalnih matrica 0.23918286617755907 i 0.2391658075592244. Random je kontrola formule, ne dokaz univerzalnosti (nju daje algebra §2).

## 6. Sljedeća precizna fizička karika: tko smanjuje manjak poravnanja?

Dodatni egzaktni analitički korak, odvojen od prethodnog numeričkog testa. Da izbjegnemo izbor eigenvektora na sudarima, za τ>0 f=τ log tr exp(S/τ), ρ=exp(S/τ)/tr exp(S/τ), Fτ=m f−P. Tada 0≤Fτ−2D_align≤mτ log3, ∂τ f=−tr(ρ logρ)∈[0,log3]. Koristi isti τ kroz dva susjedna rekorda ili egzaktno ogradi promjenu τ.

Uz Ω=skew A, B_i=∂_i S, w_i=∂_i ω, iz LS=−S²−Ω²−H, Lω=Sω, Lm=2P−2νΣ|w_i|² i
LP=|Sω|²−ω·Hω−2νΣ[w_i·S w_i+2w_i·B_iω]
slijedi:

LFτ = (2fP−|Sω|²−m ρ:(S²+Ω²))
       + H:(ω⊗ω−mρ)
       −νm Σ D²f[B_i,B_i]−2νΣ w_i·(fI−S)w_i
       +4νΣ w_i·(B_i−(ρ:B_i)I)ω.              (10)

Dvije viskozne komponente nepozitivne su zbog konveksnosti f i fI−S≥0; miješani viskozni kanal nema zadani znak. Tlačni receiver ima točno nulti trag: izotropni Hessian izravno jednako mijenja idealno i stvarno rastezanje, zato ne može sam izravno promijeniti manjak poravnanja. Može mu promijeniti buduću dinamiku kroz ostale veličine. Negativan LFτ ne mora značiti korisnu obnovu, može biti slabljenje ω ili S. Zato uz Fτ pratiti P,m,mf.

Na materijalnoj zoni integriraj (10) s rubnim ν∂_n Fτ; kod migrirajućeg selektora s brzinom granice b dodati ∮Fτ(b−u)·n. Tako regrutacija drugih čestica ne može biti pogrešno knjižena kao lokalni tlačni repair. Za particiju donorskih maski χ_l, Σχ_l=1, isti Poisson daje H_l=∇²(−Δ)^−1(χ_l q), ΣH_l=H (periodički nulti mod se ukloni iz svakog izvora). Kontrakcija svakog H_l s ISTIM receiverom razdvaja potpisane donorske tlakove bez mijenjanja fluida. To je precizna sljedeća numerička meta; (10) izveden analitički, nije numerički reproduciran u ovom pokusu.

PASS egzaktna (1)–(8), potrebna serija (9) koristeći prethodno dokazanu prirodnu ogradu, te finite periodički lokalni potpisani saldi. REFINE kontinualni maksimum, prirodna jezgra, materijalna uzročna provjera (10), i svegranska ograda η. OPEN beskonačna regeneracija u općoj punoj 3DNS. ¾D₃ netaknuto.
