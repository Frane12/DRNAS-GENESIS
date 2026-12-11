# FT30-GND01 — geometrija, mreža i materijalna dinamika
11.12.2026. | Znanstvena sinteza uz 2.8-A3, ne novi puni PDF. R³ UNKNOWN.

## Izvori i provjera
- #348, head 88177c9dcd618d0fb1945de19772374daf3b6a35, [CI 48630816258](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48630816258): posao geometry SUCCESS; pregledani izvor field_geometry.py, workflow i log PASS. Workflow zahtijeva dvije dokazane ograde, dva opovrgnuta bezuvjetna predznaka i dvije otvorene analitičke obveze.
- #347, head dc793e2e2c43fc64c6dfc868f56fa099bb15bfeb, [CI 48630117177](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48630117177): continue SUCCESS; log izričito potvrđuje 3/3 neovisna algebraička unittest testa za očuvanje, rez, protuprimjere i opseg ulaza. Dodatni opći CI 48630117117 SUCCESS. VAŽNO: workflow #347 dopušta UNKNOWN Core čvorove, pa iz zelenog CI ne zaključujemo da su svi pojedinačni Core certifikati dobiveni. Izlazni JSON nije preuzet u ovom ciklusu.
- #357, head aaede437c2fca47cd200bc6373472d05c464757c, [CI 48761142057](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/48761142057): oba posla projection i core SUCCESS; workflow izričito zahtijeva upper/lower PROVED, omit_x/omit_y REFUTED, uniform_remainder OPEN_ANALYTIC i R³ UNKNOWN. Pregledani nalaz FT29-A01 i workflow. Prethodnih 7 arhiva, 3752 uzorka, 7000 prognoza, 153 uzorkovane promjene predznaka, ne neovisni događaji; u ranom TG48 izostavljanje tlaka povećava MAE 6.89x, u slučajnom polju nema univerzalne dominacije tlaka. Prostorna konvergencija nije zatvorena.
- Sva tri PR-a bila su otvorena pri čitanju. Ovaj zapis ne spaja njihove runtime/workflow izmjene, ne mijenja ih i ne tvrdi da su spojeni. Ne ponavlja skupe DNS niti izdaje umjetni novi PDF. Ovo je dodatak indeksu znanja uz postojeću kanonsku mapu; sve izvore identificira head SHA.

## 1. Tri razine iste PDE, tri različite bilance
Za glatki neforsirani nestlačivi NS, E_i=integral_{V_i} |u|²/2. Na materijalnom volumenu V_i(t):
E_i' = integral_boundary u·(-pI+2νS)n - 2ν integral_{V_i} |S|².
Uz potpunu materijalnu particiju, zajednički rubovi imaju suprotne normale i rad se poništava. Za potpunu periodičku domenu ili opravdano opadanje na R³, E'=-2ν integral |S|². Za nematerijalne granice treba dodati transport. Tlak može prenositi energiju među područjima iako njegov ukupni rad nestaje. Integrirani skalarni model #347 ograničava neto ulaz preko reza mreže, ali ne ograničava pojedinačni kružni tok: q01=q12=L, q02=-L, sve energije konstantne, svi vanjski izvori i disipacije nula; dopušteno za proizvoljan L u algebraičkom modelu. To nije tvrdnja o ostvarivosti u NS.

Za nenegativan translacijski invarijantan normaliziran prostorni filtar, v=bar u, T=bar(u⊗u)-v⊗v PSD, S_v=sym grad v, pi=-S_v:T.
-lambda_max(S_v) tr T <= pi <= -lambda_min(S_v) tr T.
Filtrirana brzinska jednadžba sadrži -div T; razlučena energetska bilanca sadrži -pi kao lokalni prijenos prema nepojmljenim skalama. Pi nije isto što i rad kroz prostornu granicu V_i. Oba predznaka pi dopuštena su lokalnom algebrom.

Za omega=curl u, q=|omega|>0, xi=omega/q, beta=D_t log q:
beta=xi^T S xi + ν xi·Delta omega/q.
Za puni glatki tok D_t beta=N+P+νM iz FT29. U Galerkinovu toku beta uključuje g=curl f; korekcija D_t beta uključuje C=(grad f)omega+A g+νDelta g+D_t g. Granice pogreške su iz #357; to nije nova fizikalna sila ni apriorna kontrola kontinuuma.

## 2. Novi egzaktni most orijentacije
Neka S bude isti simetrični tenzor u oba izraza, τ PSD, m=tr τ>0, U=τ/m, |ξ|=1, s=ξ^T S ξ, a=ξ^T U ξ, Δ=λmax(S)-λmin(S), π=-S:τ.
Tada
|π/m + s| <= Δ sqrt(1-a),  0<=a<=1.
Dokaz: U=sum_j w_j v_j v_j^T spektralnim razlaganjem, w_j>=0, sum w_j=1, |v_j|=1. Za dva jedinična vektora x,y matrica xx^T-yy^T ima nenulte svojstvene vrijednosti ±sqrt(1-(x·y)^2). Uz oduzimanje sredine spektra od S, norma operatora je Δ/2; dualnost operator/nuklearna norma daje |x^T S x-y^T S y|<=Δ sqrt(1-(x·y)^2). Zbroj s težinama i konkavnost sqrt daju navedenu ogradu. Vrijedi za svaki simetrični S; nestlačivost nije potrebna za ovaj korak.
Ako s>Δ sqrt(1-a), tada π<0; ako s<-Δ sqrt(1-a), tada π>0. To je uvjetna veza predznaka, ne univerzalni zakon. Za a=1 vrijedi π=-ms. Konstanta Δ oštra je: S=diag(-1,0,1), ξ=e3, U=e1e1^T, a=0, razlika=2=Δ. Sve jedinice: m L²/T², s i Δ 1/T, pi L²/T³.
Primjena na filtrirani tok: uz S=S_v i ξ=curl(v)/|curl(v)|, s je razlučeno istezanje; beta razlučene vrtložnosti dodatno sadrži ν xi·Delta(curl v)/|curl v| i -xi·curl div T/|curl v|. Ne smije se poistovjetiti s nefiltriranom beta bez zasebne kontrole razlike S_v-S i smjerova. Ako se uzme pravi nefiltrirani ξ i S_v, dodaje se greška <=||S_v-S||op u usporedbi s pravim istezanjem. Zbog toga predznak pi ne određuje predznak beta ni njegova obrata.

## 3. Egzaktne nove algebraičke kontrole
U ovom ciklusu lokalna JavaScript BigInt provjera, bez plivajuće aritmetike: 4056/4056 nejednakosti prošlo, 204 jednakosti, 156 slučajeva a=1. To nisu DNS niti dokaz umjesto gornjeg izvoda. Reprodukcija ekvivalentnim Python kodom (cijeli brojevi):
```python
from itertools import product
V=[v for v in product(range(-1,2),repeat=3) if any(v)]
strains=[([[-2,0,0],[0,-1,0],[0,0,3]],-2,3),
         ([[0,1,0],[1,0,0],[0,0,0]],-1,1),
         ([[-4,0,0],[0,2,0],[0,0,2]],-4,2)]
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def mv(A,x): return [dot(row,x) for row in A]
count=sharp=zero=0
for S,lo,hi in strains:
    for x,v,w in product(V,V,[None,(1,2,-1)]):
        T=[[v[i]*v[j]+(2*w[i]*w[j] if w else 0) for j in range(3)] for i in range(3)]
        m=sum(T[i][i] for i in range(3)); q=dot(x,x); den=q*m
        st=sum(dot(S[i],T[i]) for i in range(3))
        diff=dot(x,mv(S,x))*m-q*st
        dis=den-dot(x,mv(T,x))
        rhs=(hi-lo)**2*dis*den
        assert dis>=0 and diff**2<=rhs
        count+=1; sharp+=diff**2==rhs; zero+=dis==0
assert (count,sharp,zero)==(4056,204,156)
```
Negativna fizikalna kontrola: egzaktno periodičko viskozno smicanje u=(A exp(-νk²t) sin(ky),0,0) za cijeli k>0. Za konvolucijski filtar τ ima samo xx komponentu, S_v,xx=0, pa pi=0, dok je beta=-νk² gdje q>0. Stoga nulti prijenos među skalama ne znači nultu stopu vrtložnosti. Nije R³ konačnoenergetska kontrola.

## 4. Sljedeća obveza
Na istim punim 3D putanjama i istim filtrima istodobno mjeriti m, a, Δ, s, pi i materijalni beta, izravne rubne radove i rezidual g,C; provjeriti uvjetne predznake i razlikovati lokalni od integriranog prijenosa. FT29 arhive sadrže tragove bez punih Fourierovih checkpointa; za ovu novu dijagnostiku prvo potražiti starije spremljene pune mreže, pa tek onda opravdano provesti novu DNS. Uvesti zasebne konvergencijske i predikcijske kontrole. Ograda nije uniformna u skali/vremenu, ne zatvara globalnu regularnost. Nije provedena nova DNS ni native Core kampanja u ovom ciklusu; izvodi i egzaktni cijelobrojni testovi ne zamjenjuju tu verifikaciju.
