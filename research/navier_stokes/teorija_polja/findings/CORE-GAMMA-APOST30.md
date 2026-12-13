# GAMMA-APOST30 — simetrična deformacija, komplementarni rad i dva nova certificirana prozora
13.12.2026. Nastavak CONT28/APOST29. Glatko neforsirano srednje-nulto periodičko NS na [0,2π]³, normalizirane norme; isti TURN24 podatak, ν=307194167423129/40651259904000000, K=2 i V=I. R³ OPEN. Main pregledan prije upisa: 973d9c9b0c750af4ad44ed0d4fa1d0958ef03a49. Odvojeno od paralelnih SHARP28 i SINTEZA27B.

## 1. Dinamička H¹ ograda iz simetrične deformacije
Za e=u−p, X=||e||H¹, a=||e||₂, b=||∇e||₂, Y²=b²+||Δe||², neka s≥sup_x max(0,−λ_min(S_p)), S_p=sym∇p, te H≥sup_x||∇²p||F. U L² bilanci linearni doprinos e·∇p jest −∫eᵀS_p e. U gradijentnoj bilanci oba člana prvog reda u derivacijama e (iz p·∇e i e·∇p) daju kontrakcije sa S_p. Antisimetrični dio gradijenta ne doprinosi tim kvadratnim radovima. Hessijan ostaje kao miješani član. Gornja ograda linearnog rada zato je s a²+2s b²+Hab. Najveća svojstvena vrijednost pripadne simetrične 2×2 matrice je
λ=(3s+√(s²+H²))/2.
Uz APOST29 ogradu samointerakcije pogreške i Poincaré (Y²≥X²), slijedi
X' ≤ (λ−ν/2)X + [27·13⁴/(32ν³)]X⁵ + ||R||H¹.
Ovo je dovoljna a posteriori majoranta, nije fizički zakon da se sve pogreške gase. Za s koristimo Σ_k |k|₂|p̂_k|₂/2 po polinomskim koeficijentima: za ovaj realni neparni podatak Fourierovi koeficijenti su čisto imaginarni, solenoidalni, a pripadni simetrični gradijent ima realne koeficijente s vlastitim vrijednostima ±|k||p̂_k|/2,0. Za H koristi se Σ_k |k|²|p̂_k|. Kvadratni korijeni racionalno se zaokružuju prema gore. To su geometrijski utemeljene gornje ograde, ne točno mjereni supremumi stvarne deformacije. Nisu automatski prenosive na R³.

Za strop ε=10^-6, A=λ−ν/2+[27·13⁴/(32ν³)]ε⁴ i A_+=max(A,0), strogi prozorski bound
E_window=(1−h A_+/16)^(-16) [E_initial+Σ_i ||R_i||H¹ h^(i+1)/(i+1)] < ε
certificira bootstrap i omogućuje nastavak H¹ rješenja uz glatku referencu. Na spoju se dodaje H¹ norma skoka. Nema resetiranja pogreške ni pretpostavljanja pozitivnog analitičkog radijusa.

## 2. Kontrola q' bez ||u||∞ nepoznatog rješenja
Za B=E=||u||²/2, F=<u,Wu>/2 i q=F/B, komplement C=I−W ima potporu |k|<4. Zbog globalnog poništavanja nelinearne energije,
J(u)=<Wu,N(u)>=−<Cu,N(u)>=−∫(u⊗u):∇Cu.
Ovdje je N(u)=−P_Leray div(u⊗u). Uz ||u||₂≤U iz početne energije, ||p||₂≤P, ||∇Cp||∞,F≤g_c, i D_c=(Σ |k|² C(k)²)^(1/2), slijedi
|J(u)−J(p)| ≤ [g_c(U+P)+D_c U²]||e||₂.
Dokaz: proširi razliku tenzora u⊗u−p⊗p i član ∇Ce; potonji je omeđen Fourierovim Cauchyjem. U ovoj periodičkoj normalizaciji D_c≤23.833624706844. Nema ||u||∞. Viskozna razlika brojnikā omeđena je ν[(||∇u||+||∇p||)X+|q(u)−q(p)| ||∇u||²]; ||∇u||≤P1+X, P1≥||p||H¹. Ako d_B=(U+P)X/2, B(p)≥b_p i b=b_p−d_B>0, tada |q(u)−q(p)|≤d_B/b. Razlika nazivnika q' uključena je preko |q'_NS(p)|d_B/b. Razlika između q'_NS(p) i derivacije q(p(t)) omeđena je P||R||₂/b_p. Polinom F'_p B_p−F_p B'_p ograđen je na cijelom prozoru. Na prvom prozoru E_initial=0 pa se čuva vremenski faktor u rezidualnoj i stanjskoj pogrešci. Dinamički koeficijent i prag nisu zamrznuti.

## 3. Izvršeni egzaktni audit
Pet prozora h=.001, strop ε=10^-6, prag rijedenja 10^-10. Prva tri: rekonstruirane referentne polinomske putanje i potvrđene točne q_end, skokovi, broj modova te stara Fourierova majoranta. Izvorni CONT28 JSON hash provjeren; rezidual prvog prozora ponovno izračunan i točno jednak arhivu. Reziduali drugog i trećeg preuzeti iz arhiva, nisu neovisno ponovno konvoluirani. Četvrti i peti imaju nov puni neodrezani rezidual. Jednoprolazna egzaktna cjelobrojna konvolucija i predmemorija ponovljenih parova ubrzavaju račun; početni RHS provjeren protiv roditeljske implementacije. Sve odluke racionalne.
| kraj | A (približno) | prenesena H¹ ograda | donja ograda q' | status |
|---:|---:|---:|---:|---|
| .001 |21.332834|2.617238392e-9|2.978112641e-7|PASS|
| .002 |21.414562|9.261106026e-9|.001493680305|PASS|
| .003 |21.496723|1.617216566e-8|.003001160697|PASS|
| .004 |21.579318|2.395242784e-8|.004507728580|PASS|
| .005 |21.662350|3.253393101e-8|.006013675242|PASS|

Na t=.003 nova gornja pogreška 23.49% manja od CONT28, 17.79% manja od APOST29. A na trećem prozoru je 83.61% manji od APOST29; ne znači toliko manju stvarnu PDE pogrešku. Završno q referentne putanje ≈.08685370692761209, |q−q_ref|≤3.378e-8, B≥1.8587091 na petom prozoru. Pet prozora istog početnog podatka, ne pet neovisnih pokusa. Puni periodički lokalni rast, ne R³, ne dokaz budućeg obrata ili globalne regularnosti.

## 4. Reprodukcija i otvorena obveza
Skripta evidence/CORE-GAMMA-APOST30/apost30.py, Git blob e8935c398135b809f7c130f4cc48268f00a35981, SHA256 eb755ce80d65dccc8f63ab661dd4177e5a6cb0d73a811201fab018dc716b45d5. Koristi sibling CONT28, FULL27, PROP25, INTERVAL23, TURN24 candidate.json. Pokrenuti python apost30.py --steps 5 --archive /put/do/cont28_results.json. Arhiv CONT28 SHA256 a4526ea0d9f70c356c3f3ab672529de61a36ec2fbeaeb5ddd442f98b72279605 (regenerabilan iz cont28.py --steps 3); novi JSON SHA256 0b967d4e60e566f227e812b763a6005cb833daddf453babdce13153a97b010d7. Nema novog native Corea, DNS holdouta ili PDF izmjene. Sljedeće: sačuvati racionalno stanje za stvarni restart bez ponavljanja prefiksa, oštriti prostorne S_p/H majorante, uvoditi adaptivni korak i rezidualni budžet te ograditi q'' i prvi obrat na duljem punom periodičkom intervalu. R³ zahtijeva zasebne kontinuumske norme i lokalnu egzistencijsku/rezidualnu provjeru.
