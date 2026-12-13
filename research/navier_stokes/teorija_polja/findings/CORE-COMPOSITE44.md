# CORE-COMPOSITE44 — vremenska koherencija, viskozna rezerva i potpisani impuls
13.12.2026. Nastavak [COMPOSITE43](CORE-COMPOSITE43.md), [NEAR11](CORE-NEAR11.md), [SCHUR21](CORE-SCHUR21.md). Egzaktne analitičke relacije uz pretpostavke COMPOSITE43. R³ OPEN. Novi lokalni audit prethodno spremljenih periodičkih rezultata, bez nove DNS integracije, native CORE NOT_RUN i bez admissiona.

## 1. Dovršenje kvadrata na cijelom vremenskom prozoru
Neka je I=[s,t] unutar pozitivne ekskurzije Z_K, duljine najviše τ=1/(νK²), w(v)=exp(−λ_K(t−v)), λ_K=19νK²/8. Kao u COMPOSITE43, J_b=<X,Y>, R=||X||², H²=||Y||². Definiraj j=∫_I w J_b, r=∫_I w R, h=∫_I w H², D=νr. Za r=0, j=0. Za r>0, egzaktno:
j−D = j_+²/(4D) − (sqrt(D)−j_+/(2sqrt(D)))² − j_-,
gdje j_-=max(−j,0). Stoga [j−D]_+ ≤ j_+²/(4D) ≤ ∫_I w (J_b)_+²/(4νR) ≤ h/(4ν). Kod R=0, J_b=0. Srednja nejednakost slijedi iz j_+≤∫w(J_b)_+ i ponderirane Cauchyjeve nejednakosti. Ovo je uža ili jednaka ograda od točkaste pozitivne kapacitetske ograde; nije nužno strogo uža.
Neka j_p=∫w(J_b)_+, m=j_p/r. Točno razlaganje uštede:
∫w(J_b)_+²/R − j_+²/r = ∫w R((J_b)_+/R−m)² + (j_p²−j_+²)/r.
Prvi član je vremenska neujednačenost rada prema rezervi, drugi je povrat/negativni rad. Oba su nenegativna. Konstanta povoljnog pada nije univerzalna: ako J_b/R ima fiksni pozitivni omjer u cijelom prozoru, ušteda je nula.

## 2. Egzaktna zona pozitivne obnove
Za r,h>0 uvedi vremensku koherenciju χ=j_+²/(rh)∈[0,1] iz Cauchyja u ponderiranom prostoru L²(I,w;L²_x), i viskozni omjer v=4ν²r/h. Tada
[j−νr]_+ = (h/(4ν))[2 sqrt(χ v)−v]_+.
Vrijedi i za j≤0 jer obje strane tada nestaju; r=0 ili h=0 odvojeno daju nulu. Ovo je potpuna prozorska faktorizacija pozitivne obnove. Za χ>0 obnova je pozitivna ako i samo ako 0<v<4χ; maksimalna po v pri v=χ iznosi χ h/(4ν). Ako certifikat daje χ≤χbar i v≥4χbar, nema pozitivne obnove na tom prozoru. Mjerenje χ i v iz stvarne putanje nije apriorni certifikat.
U rekurziji COMPOSITE43 smije se uzeti A_K=(K/ν²)sup_I [j−νr]_+ ili bilo koja uniformna gornja ograda. Uvjet limsup A_K<40.6473552076176 u R³ normalizaciji i ostale premise COMPOSITE43/TAIL-POOL09 daju nastavak. Uvjet relativnog impulsa ostaje .170059783273. Ne zamijeniti uzorkovanim sup.

## 3. Veza s donorskom disipacijom
Iz NEAR11 h≤(4/9)∫w||b||₄⁴. Na R³ interpolacija L³/L⁶ i homogeni Sobolev ||b||₆≤C_S||∇b||₂ daju ||b||₄⁴≤C_S²||b||₃²||∇b||₂². Za T³ treba nulta sredina i domenska konstanta. Definiraj D_b^I=ν∫w||∇b||₂² i L_b²=(∫w||b||₃²||∇b||₂²)/(∫w||∇b||₂²) kad nazivnik>0. Tada
(K/ν²)[j−νr]_+ ≤ (C_S²/9) χ (K D_b^I/ν²)(L_b²/ν²).
Ovo povezuje stvarno vremensko usmjerenje napajanja, nepovratnu potrošnju energije visokog donora i njegovu kritičnu L³ normu. Tri faktora nisu neovisni i nije dokazano da njihov produkt ima dovoljno mali uniformni limsup. Posebno ∫ν||∇u||²≤E0 samo po sebi ne kontrolira K D_b^I/ν². Ograda se može kombinirati minimumom s prozorskom rezervom iz odjeljka 2 i valjanim SCHUR21 apsorpcijskim ogradama istog izvora; ne zbrajati istu disipaciju više puta.

## 4. Izvršeni replay, bez nove DNS
Izravno pročitana dva lokalna JSON izlaza COMPOSITE43, 7 putanja, 654 stanja, K4/8, 14 serija, od kojih 10 s aktivnim prozorima. 9964 kandidatska pozitivna prozora, 36 preklapajućih završetaka punih viskoznih prozora. Interpolirane nule Z, uzorkovani završeci i uzorkovani/odrezani počeci; egzaktna eksponencijalna kvadratura komadno-linearnog interpolanta u plivajućoj aritmetici. Za j,r,h i prethodni cap interpoliraju se zasebne dijagnostike; konveksnost perspektive J_+²/R daje valjanu usporedbu na interpolantu, osim numeričkog zaokruživanja. Ne radi se o kontinuumskoj supremalnoj ogradi. Svi 9964 kandidata zadovoljavaju redoslijed net≤temporal≤pointwise≤unsigned i ponderirani Cauchy unutar provjere, bez opaženog negativnog slaka. 541 kandidata ima pozitivni neto impuls, 4880 ima negativan kumulativni nelinearni rad; ti brojevi nisu neovisni pokusi. Lokalna dodatna egzaktna Fraction provjera 10000 racionalnih četveročlanih skupova potvrdila razlaganje uštede i redoslijed; nije dokaz PDE premisa.
Relativni uzorkovani maksimumi (podijeljeni B*, ρ=1/16):
| N | seed | ν | K | dt | stvarni neto | prozorska ograda | točkasta ograda | nepotpisana |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|24|27|.005|4|.01|.01986874|.11008305|.11032229|.52396146|
|32|27|.005|4|.01|.01994338|.09863562|.09897258|.51616224|
|24|3|.025|4|.02|.05958123|.06280205|.06469509|.48334860|
|32|3|.025|4|.02|.05552446|.05681933|.05873715|.46929818|
|32|119|.05|8|.01|0|.00079027|.00081304|.01768902|
|40|119|.05|8|.01|.00492106|.00583055|.00613388|.03285648|
|32|119|.05|8|.005|0|.00079372|.00081399|.01767106|
Prefilled K4 na sva tri rafiniranja: neto i prozorska ograda 0, točkasta ograda ≤3.603e−9; sva 4880 kandidata imaju negativan j. To nije dokaz odsustva pozitivnog rada između snimaka. Na najnepovoljnijem seed27 N32 K4 suženje prozorske naspram već potpisane točkaste ograde samo .340%; naspram nepotpisane oko 80.89%. Neto je oko 20.22% prozorske ograde, dakle stvarni kvadratni viskozni ostatak je još važniji. Prefilled N40 K8 prozorska ograda sužena 4.945% prema točkastoj, apsolutni uzorkovani maksimum 18.2121 (stvarni 15.3713, nepotpisani 102.6295); N32 dt=.01 i .005 daju 2.4685 i 2.4792 za prozorsku ogradu, stvarni neto nula. Prostorna konvergencija K8 nije zatvorena. Seed27 N32 apsolutna prozorska ograda 4763.908, stvarni neto 963.227; nema potvrde apsolutnog R³ praga niti asymptotskog limsup. Max χ preko svih kandidata .3057796 (prefilled N40 K8); nije univerzalna ograda.
Provenijencija: lokalni near44_temporal.py SHA256 0497796841c1396791507551fbd49a5be3e0f59f14c2a18aa590c333fc91b472; near44_temporal.json 2e6851cd24eccfed07d7e28fbb0a6f52dc688030cca18e21bc58c5f01912bff3. Ulazi near43_composite.json 4317849a883623771ff0cbe206d59423b3db4ec8164986b2cf874f44c2ac1925 i near43_prefill.json 39bd7cd69a8f328d0bc364c88ea6063c5a8e7513d01f8948e8f24d460638f8cd. Ovdje tekst i sažetak, ne binarni upload.

## 5. Sljedeća obveza
Prioritet nije pretpostavljeni nestanak koherencije. Kontrolirati stvarni prozorski produkt χ(K D_b^I/ν²)(L_b²/ν²), ili izvesti donju granicu v u odnosu na χ, preko potpisane međuskalske sprege i apsorpcije visokih modova. Povezati SCHUR21 s punim prozorima i odvojiti stvarnu nisku viskoznost od Galerkinova reza. Potom intervalna provjera na konkretnim glatkim referencama i R³ prijelaz. Nema novog globalnog certifikata, izmjene glavnog PDF-a, native runtimea ili proof memory.

