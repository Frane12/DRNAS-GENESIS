# FIELD-PAIR-RENEWAL — kumulativni geometrijski budžet obnova
11.12.2026. Nastavak [FIELD-PAIR-DEFORMATION](FIELD-PAIR-DEFORMATION.md). Egzaktne relacije na glatkim NS putanjama i novi periodički numerički pokusi. Opći R³ UNKNOWN.

## 1. Izvod i fizikalne jedinice
Za dvije različite materijalne čestice r=x₂−x₁, v=u₂−u₁, ℓ=|r|, e=|v|²/2, q=e/ℓ², σ=r·v/ℓ². Iz ℓ'=σℓ, e' = −v·δ∇p + νv·δΔu, q'=P_q+V_q−2σq slijedi:
log[q(b)/q(a)] = log[e(b)/e(a)] − 2∫_a^b σ dt = log[e(b)/e(a)] − 2log[ℓ(b)/ℓ(a)].
Vrijedi za pozitivne krajnje energije i ℓ>0; diferencijalni logaritamski račun za e>0 na intervalu. Svi logaritmi su bezdimenzionalni, σ [s⁻¹], q [s⁻²], e [m²/s²]. e je relativna specifična energija, nije ukupna energija fluida.
Ako ℓ(b)=ℓ(a), geometrijski neto doprinos cijelog ciklusa je nula. To ne ograničava privremene vrhove ni ukupnu pozitivnu varijaciju stiskanja.

Definiraj C₊(T)=2∫₀ᵀ max(−σ,0)dt, C₋(T)=2∫₀ᵀ max(σ,0)dt. C₊−C₋=−2log[ℓ(T)/ℓ(0)], C₊+C₋=2∫|σ|dt.
Za n disjunktnih (mogu dijeliti krajeve) intervala [a_i,b_i], s q(b_i)/q(a_i)≥γ>1 i 0<e(b_i)≤e(a_i):
n log γ + Σ_i log[e(a_i)/e(b_i)] ≤ Σ_i (−2log[ℓ(b_i)/ℓ(a_i)]) ≤ C₊(T).
Dokaz: egzaktna logaritamska jednakost na krajevima i integral pozitivnog dijela −2σ preko disjunktnih intervala. Za proizvoljne obnove s e>0 na putanji, n log γ≤∫[(e'/e)−2σ]₊dt≤∫(e'/e)₊dt+C₊. Ograda ne zahtijeva nikakav pretpostavljeni predznak tlaka ili lokalne viskoznosti. Diskretna pozitivna varijacija log ℓ ili log q na uzorcima daje analogan čisto algebarski račun.
Ne tvrditi da neto deformacija kontrolira C₊: uzastopna stiskanja/širenja mogu se poništiti u potpisanoj bilanci. Ograda je uvjetna, ne daje apriornu konačnost C₊ do potencijalne singularnosti.
Za glatko u, σ=nᵀ(∫₀¹ S(x₁+sr)ds)n, n=r/ℓ, S=sym∇u; C₊ ≤ 2∫||S||∞,op dt. Na R³ sup svih različitih parova √(2q)=||∇u||∞,op (integracija gradijenta po segmentu daje ≤, limit kratkog para u maksimalnom smjeru daje ≥). Ako se prati samo konačan uzorak parova, dobiva se donja dijagnostika, ne ograda supremuma. Uniformni vremenski integral te veličine je standardni Lipschitz kriterij nastavka; kontrolirati ga iz početnih podataka ostaje otvoreno. Globalna L² energetska bilanca ne daje takvu kontrolu. Ovo je novi način organizacije istraživačkih dijagnostika, ne tvrdnja novosti klasičnih identiteta.

## 2. Pet novih izvršenih punih nelinearnih periodičkih proračuna
Isti Fourier-Galerkin 2/3, RK4, kubična periodička interpolacija i random seed 413/čestice seed 1415 kao prethodni nalaz; T=4, ν=.03, 288 materijalnih parova, početne separacije .12/.35/.8 (96 po skupini), E0=.5. Dva početna polja: široko Fourierovo random i perturbirani Taylor–Green (TG). 81 uzorak po putanji, razmak .05; integrirani doprinosi na RK4 stadijima. Dva diskretizacijska parametra: N32/48 i dt=.025/.0125 (vremenska kontrola random N32). Periodička kocka 2π; svi brojevi bezdimenzionalni. Nije R³ niti intervalni certifikat.
Detekcija obnove: prati prethodni uzorkovani maksimum; nakon pada za faktor barem γ=1.2 prati minimum; na prvom uzorku rasta q/q_min≥1.2 registrira obnovu i ponovno prati maksimum. Odvojeno uspoređuje prethodni maksimum s idućim maksimumom poslije registracije; zadnji maksimum traži do kraja promatranja (može biti desno cenzuriran), prvi referentni maksimum može biti početna vrijednost. Stoga obnova na pragu nije isto što i usporedba vrhova.
Defekti q i log q = L² norm razlike između promjene i zbroja integriranih članova / L² norm zbroja apsolutnih integriranih članova, preko svih 81×288 zapisa. U log-bilanci P/e, V/e, −2σ; mali e može pojačati pogreške. Fourier-Galerkin i spline ostatak nisu egzaktno zatvoreni.
|ulaz|N|dt|E(T)|q defekt|log q defekt|obnove|parova s ≥1|parova s ≥2|vrh→vrh rast ≥1.2|od toga e pad|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|random|32|.025|.260459586114|.01194711|.01867210|190|177|13|52|5|
|random|32|.0125|.260459583740|.01194716|.01855388|190|177|13|52|5|
|random|48|.025|.260460764430|.001222696|.001732889|190|177|13|52|5|
|TG|32|.025|.166652813432|.02027958|.04069929|248|202|44|54|8|
|TG|48|.025|.166657039368|.003442467|.009289213|247|203|43|53|7|
Na oba random N i oba dt dvije obnove praga s e padom na paru 94 i 160 (ne dvije na istom paru). TG N32 2, N48 3; 67 i 167 na obje mreže, dodatni 285 na N48. Za rast vrhova ≥1.2 na svim registriranim obnovama kod parova s ≥2 obnove random ima 2 para, TG 5 na obje mreže. Za oba uzastopna rasta vrhova s padom e random 0, TG 1 (par 180) na obje mreže. Ne tvrditi da e opada monotono između uzoraka vrhova.
Max globalni energetski defekt <7.20e-9, div RMS <3.05e-16 kroz svih pet. Max fiksni spektralni rep |k|≥6 random N48 .00235304, TG N48 .00771851 (ne stvarna ograda nerazlučenog repa). Max apsolutni defekt C₊−C₋ nasuprot −2log(ℓ/ℓ₀) random N48 1.403e-7, TG N48 1.024e-7. Max apsolutni završni log q defekt pojedinog para .09577 random N48, .56182 TG N48: agregatne male pogreške ne znače uniforme. Min numerička rezerva C₊−Σ(−2log ℓ_b/ℓ_a) na parovima s geometrijskim obnovama praga >.3749 kroz svih pet (min diskretna rezerva .374888); kontrola identiteta, ne apriorni dokaz. Svi diskretni brojni budžeti zadovoljeni.
Promjena praga γ=1.1/1.2/1.3/1.5: random N48 obnove 216/190/169/141, TG N48 277/247/228/201. Statistike ovise o definiciji obnove; ponovljena pojava nije ovisna samo o jednom pragu.

## 3. Konkretni parovi, indeks od 0
Random par 158, N48: početak t=0 q=.123886508030, e=.015176097234, ℓ=.35. Prvi vrh t=2.30 q=.339377106367, e=.033002919221, ℓ=.311842215314. Drugi vrh t=3.95 q=.553181251135, e=.028767885233, ℓ=.228044836206. q₂/q₁=1.62998988664, e₂/e₁=.87167698835, ℓ₂/ℓ₁=.731282760984. Između vrhova integrirani P_q=.15968429, V_q=−.15981287, geometrija=.21411484; izmjereni Δq=.21380414. N32 oba dt q₂/q₁≈1.56599, e₂/e₁≈.84820, ℓ₂/ℓ₁≈.73596. Globalno E opada ~47.91% do T=4.
TG par 180, N48:
|t|q|e|ℓ|
|---:|---:|---:|---:|
|0|.35405576|.04337183|.35000000|
|1.65|.51477080|.03058597|.24375536|
|3.80|.68768847|.01222961|.13335534|
Omjeri po ciklusima q 1.45392579/1.33591197; e .70520356/.39984375; ℓ .69644388/.54708680. Početno stanje i dva lokalna vrha unutar intervala; q na kraju .61127579. Integrirani q članovi P,V,G: prvi −.03958220,+.00286916,+.19689051, defekt +.00053758; drugi −.11088574,−.16888104,+.45556022, defekt −.00287576. C₊(4)=2.02483182. N32: prvi t=1.65, drugi t=3.75, omjeri q 1.46139649/1.34762259, e .70483403/.43319780, ℓ .69447945/.56696857; drugi q defekt .10893824, stoga ne koristiti grubu mrežu kao precizan mehanistički budžet. Podudaranje kvalitativnog učinka, ne dokaz potpune prostorne/vremenske konvergencije.
**Zaključak:** lokalni vrhovi mogu jačati uz opadanje relativne energije između vrhova i ukupne energije. Ovo opovrgava automatsko slabljenje svake obnove; ne dokazuje beskonačne obnove niti singularnost. Relativna energija dviju čestica nije zasebni energetski rezervoar.

## 4. Daljnja meta i reprodukcija
C₊ i relativni energetski pozitivni budžet pratiti za sve separacije; usporediti maksimalni q s ||∇u||∞ i s enstrofijom; odvojiti stvarnu kompresiju od uzorkovanja i spektralne/interpolacijske pogreške. Prioritetna N64/96 i TG dt-halving, dulji horizont, više ν i neovisnih sjemenki; osobito fini par 180 i signali blizu e=0. Tražiti apriornu PDE ogradu kumulativne kompresije, ne samo post-hoc identitet. Nema native Core izvršavanja, runtime/raspored netaknut. [Reprodukcija](../evidence/FIELD-PAIR-RENEWAL/README.md). Arhiva DRNAS_pair_renewal_T4.zip lokalno, SHA256 bb3c7215c8689d516a013ac7b6b4043bba7c5ba7bb5c604be6803d1e47623d0e. R³ UNKNOWN.
