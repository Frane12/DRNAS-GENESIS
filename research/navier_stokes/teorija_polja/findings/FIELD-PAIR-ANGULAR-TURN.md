# FIELD-PAIR-ANGULAR-TURN — radijalni obrat i relativni kutni moment
11.12.2026. Nastavak FIELD-PAIR-RENEWAL. Novi analitički identiteti i nova analiza pet arhivskih simulacija, ne novi DNS. R³ UNKNOWN.

## Egzaktni izvod
Za r=x₂−x₁, v=u₂−u₁, a=−δ∇p+νδΔu, ℓ=|r|>0, n=r/ℓ, e=|v|²/2, q=e/ℓ², σ=(r·v)/ℓ²:
ℓ'=σℓ; n'=(v−(n·v)n)/ℓ; |n'|²=2q−σ²≥0.
ℓ''=|v_perp|²/ℓ+n·a=ℓ(2q−σ²+P_σ+V_σ), gdje P_σ=−r·δ∇p/ℓ², V_σ=νr·δΔu/ℓ².
σ'=2q−2σ²+P_σ+V_σ. Na σ=0 oba geometrijska izraza jednaka su 2q, ali izvan nule drugi nema fiksan predznak. Za neizrođeni lokalni minimum ℓ, 2q+P_σ+V_σ>0; za neizrođeni maksimum <0. Kod degeneriranog ekstrema jednakost je moguća. Ovo je kriterij trenutačnog obrata, ne unaprijed garantirani obrat.
L=r×v [m²/s] je relativni specifični kutni moment para (nije integralni kutni moment cijelog fluida). L'=r×a [m²/s²]. J=|L|²=ℓ⁴(2q−σ²) [m⁴/s²].
J'=2[(r×v)·(r×a)]=2ℓ⁴[P_q−σP_σ+V_q−σV_σ] [m⁴/s³], P_q=−v·δ∇p/ℓ², V_q=νv·δΔu/ℓ². Pozitivni geometrijski radijalni član je J/ℓ³ [m/s²]. Ako e>0, ℓ≥|L|/sqrt(2e) [m]. Uvjetna geometrijska barijera zahtijeva donju ogradu |L| i gornju e; ne postoji pretpostavljena uniformna donja ograda za proizvoljne parove (kolinearni par ima L=0; L također može opadati pod tlačnim/viskoznim momentom). Pri malim razmacima J prirodno skalira kao ℓ⁴ za glatko u. Nije nova fizička sila, niti dokaz globalne regularnosti.
P_σ=−∫₀¹ nᵀ Hess p(x₁+sr)n ds. Poissonova jednadžba −Δp=tr((∇u)²) određuje trag, ne znak usmjerene Hessove forme. Sljedeća meta: kontrola usmjerenog Hessova člana i relativnog kutnog momenta u sprezi s viskoznim momentom; bez pretpostavke središnje sile ili očuvanja L.

## Arhivska analiza
Ulaz: lokalni DRNAS_pair_renewal_T4.zip (SHA256 bb3c7215c8689d516a013ac7b6b4043bba7c5ba7bb5c604be6803d1e47623d0e), 5 NPZ, ν=.03, T=4, 288 parova, razmak uzorka .05, periodička kocka 2π. Uzorkovani prijelazi σ_i<0≤σ_{i+1} (stiskanje→širenje) i σ_i>0≥σ_{i+1} (širenje→stiskanje). Integrirani G,P,V = B[i+1,j,5:8]−B[i,j,5:8] (RK4 stadiji). Dominantni pozitivni/negativni član = argmax/argmin integriranih članova. Nije intervencijska uzročnost ni certificiranje svih nula (uzorci mogu propustiti obrate). G=2q−2σ², ne nenegativni poprečni član izvan σ=0.
|ulaz|N|dt|↑ broj|↑ G/P/V dominantni|↓ broj|↓ G/P/V dominantni negativni|↓ P<0|↑ normirani defekt|
|---|---:|---:|---:|---|---:|---|---:|---:|
|random|32|.0125|185|149/32/4|102|0/101/1|102|.0167941049|
|random|32|.025|185|149/32/4|102|0/101/1|102|.0167942910|
|random|48|.025|185|148/32/5|102|0/101/1|102|.00163870864|
|TG|32|.025|224|168/50/6|140|0/139/1|140|.0371639276|
|TG|48|.025|225|168/50/7|142|0/140/2|142|.00880654820|
Defekt = ||Δσ−sum(G,P,V)||₂ / ||sum(abs(G,P,V))||₂ u uzorkovanim bracketima ↑. Na dvije N48 putanje: ↑ G dominantan 316/410 (77.07%), G jedini pozitivan 79/410; ↓ P negativan 244/244, dominantan negativni 241/244. G integrirano pozitivan na svih ↑ i ↓. U TG N32 jedan ↑ bracket ima kriv predznak ukupnog integriranog doprinosa; TG N32 i N48 po jedan ↓ bracket s krivim predznakom. Rezultati nisu potpuna prostorna konvergencija; dva početna polja, korelirani parovi, nisu statistički neovisni događaji.

## Relativni kutni moment — kontrola iz uzoraka
J rekonstruiran iz ℓ,q,σ; J'_P=2ℓ⁴(qp−σsp), J'_V=2ℓ⁴(qv−σsv). Kumulativna Simpsonova kvadratura na uzorcima .05, ne RK4 integracija ovog novog člana. L² normirani defekt ||J−J₀−IP−IV||₂/||||IP|+|IV|||₂: random N32 .0125=.0103325984, N32 .025=.0103325159, N48=.0008104594; TG N32=.0157503659, N48=.0025525571. Najveći pojedinačni završni apsolutni defekt N48 random .0229248, TG .0889717. Ne tvrditi uniformnu točnost.
Random N48 par 158 između vrhova q pri 2.30 i 3.95: |L| .07912661→.05438404, J .0062610201→.0029576235, ΔJ=−.0033033965; Simpson ∫P=−.0024559838, ∫V=−.0008549394, rezidual +.0000075267.
TG N48 par 180 na t=0,1.65,3.8 (početak i dva vrha q, ne nužno radijalni obrati): |L|=.10012875,.05868647,.02057649; J=.01002577,.00344410,.0004233918. U drugom intervalu ΔJ=−.0030207096, ∫P=−.0016921298, ∫V=−.0012917988, rezidual −.0000367810. Dakle pozitivni radijalni geometrijski član sam ne garantira trajnu zaštitu: oba momenta mogu smanjiti J tijekom obnove. Neovisni proof/novelty review nije proveden. Nema novog DNS, native Core, ni promjene runtimea.

## Reprodukcija audita
Iz direktorija s izvornim NPZ, NumPy/SciPy:
```python
import glob, numpy as np
from scipy.integrate import cumulative_simpson, simpson
for f in sorted(glob.glob('renewal_*.npz')):
    a=np.load(f); s=a['sig']; B=a['B']; t=a['t']; q=a['q']; l=a['l']
    for up in (True,False):
        i,j=np.where((s[:-1]<0)&(s[1:]>=0) if up else (s[:-1]>0)&(s[1:]<=0))
        d=B[i+1,j,5:8]-B[i,j,5:8]
        err=s[i+1,j]-s[i,j]-d.sum(1)
        dom=np.argmax(d,1) if up else np.argmin(d,1)
        print(f,up,len(i),np.bincount(dom,minlength=3),(d>0).sum(0),(d<0).sum(0),np.linalg.norm(err)/np.linalg.norm(abs(d).sum(1)))
    J=l**4*(2*q-s*s)
    jp=2*l**4*(a['qp']-s*a['sp'])
    jv=2*l**4*(a['qv']-s*a['sv'])
    ip=cumulative_simpson(jp,x=t,axis=0,initial=0)
    iv=cumulative_simpson(jv,x=t,axis=0,initial=0)
    print('J defect',np.linalg.norm(J-J[0]-ip-iv)/np.linalg.norm(abs(ip)+abs(iv)))
```
Sljedeće: spremati vektore r,v,a i Hess p, J-budžet na RK4 stadijima, locirati nule σ s finijim uzorcima, N64/96 uz dt/interpolacijsku kontrolu i više ulaza/ν, testirati prognostičku vrijednost prije obrata; proučiti usmjerenu Hessovu formu u cijelom R³ s odgovarajućim rezidualom. Cilj je apriorna kontrola kritičnih koncentracija, ne potvrda pretpostavke da svaki paket mora obrnuti. 
