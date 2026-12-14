# DOUBLE-LEDGER01 — prostorni pragovi i spektralne ljuske: jedna dinamika

14.12.2026. Main 2a49fa3df4f0f032a7f0bf9c402dce29520d8fad. Izvori RAW-SHELL-NS03–07, VORTEX-DECAY03, ENERGY, GEOMETRY, TAIL-POOL09. EGZAKTNO identiteti uz glatkoću, uvjetni nastavak ostaje UVJETNO. R³ OPEN. Nema tvrdnje bibliografske novosti.

## 1. Dvostruki teleskop

Za glatko neforsirano solenoidalno NS polje na T³ (dosljedni prostorni prosjeci ili fizički integrali) ili fizičkom R³ uz dovoljan pad, ν>0, E=||u||²/2, ω=curl u, ρ=|ω|, Z=||ω||²/2, S=sym grad u. Na kompaktnom glatkom prefiksu E'=-2νZ. Neka K=2^j K0 i h=2^i h0, i,j∈Z, K0>0,h0>0.
W_K(x)=clip((x/K²-1)/3,0,1), x=|ξ|², A_K=||sqrt(W_K)u||²/2.
K² W_K=[(x-K²)_+-(x-4K²)_+]/3, pa Σ_K K²W_K=x/3.
VORTEX-DECAY03 definira Φ_h(r)=[(r-h)_+²-(r-2h)_+²]/(2h), M_h=∫Φ_h(ρ).
hΦ_h teleskopira u ρ²/2. Po Tonelliju i Plancherelu:
**Σ_h hM_h=Z=3Σ_K K² A_K.**
Za konačne panele spektralni rubovi u zbroju 3K²W_K su min(x,k_min²), (x-4k_max²)_+; fizički rubovi su [ρ²-(ρ-h_min)_+²]/2 i (ρ-2h_max)_+²/2. Oba su nenegativna. Nema zanemarivanja repova.
**2ν Σ_h h∫_s^t M_h=ΔE=6νΣ_K K²∫_s^t A_K.**
Na dopuštenom Leray–Hopf intervalu nejednakost ≤ prema ΔE; na glatkom jednakost.

## 2. Zasebno proizvodnja i gubitak

U fizičkoj grani g_h=Φ'_h=min((ρ-h)_+,h)/h; α=ξ·Sξ, ξ=ω/ρ na ρ>0; P_h=∫g_h ρ α, L_h=ν∫g_hρ|grad ξ|²+(ν/h)∫|grad min((ρ-h)_+,h)|². M_h'=P_h-L_h.
Σ_h h g_h(ρ)=ρ. Po disjunktnim amplitudnim intervalima Σ_h h Φ''_h(ρ)=1 gotovo svuda izvan pragova. Na skupu pozitivne mjere gdje je ρ jednaka pragu grad ρ je nula a.e.; na nulama ω je grad ω nula a.e. Smjer u nuli nije definiran, koristiti |grad ω|²=|grad ρ|²+ρ²|grad ξ|² na ρ>0.
Stoga Σ_h h P_h=∫ω·Sω, Σ_h h L_h=ν||grad ω||², uključujući odvojene sume gubitaka smjera i iznosa.
U spektralnoj grani J_K=<W_K u,N(u)>, V_K=ν<grad u,W_K grad u>; A_K'=J_K-V_K. Σ_K 3K² J_K=<−Δu,N(u)>=∫ω·Sω, Σ_K 3K² V_K=ν||Δu||². Radovi imaju oba znaka, apsolutno sumabilni na kompaktnom glatkom prefiksu: fizički je majorant |S|ρ², spektralni ∫x|û||Nhat|. Gubitak se sumira Tonellijem; integrirani identiteti opravdavaju zbroj derivacija.
**Z'=Σ_h h(P_h-L_h)=3Σ_K K²(J_K-V_K).**
Ovo eliminira dvostruke nezavisne interpretacije istog globalnog rada. Ne tvrdi se da su pojedinačni h i K u bijekciji ili da njihovi radovi imaju jednak znak.

## 3. Zajednička pozitivna knjiga s korekcijom

Neka R_K=sqrt(3K²W_K/x) na x>0, 0 na nultom modu, s odgovarajućim rubnim filtrima ako panel konačan. ΣR_K²=1 na nenultim modovima. Za fizičke slojeve θ_h=2hΦ_h(ρ)/ρ² za ρ>0, sa sumom 1 (na ρ=0 proizvoljna pozitivna particija), definiramo C_hK=ν∫θ_h|R_K ω|²≥0. Spektralni stupci Σ_h C_hK=6νK² A_K, ukupno −E'. Fizički redovi zahtijevaju korekciju:
Σ_K C_hK−2ν hM_h=νΣ_K <R_Kω,[θ_h,R_K]ω>, [θ,R]=θR−Rθ.
Cauchy u zbroju po K opravdava konvergenciju (Σ||R_Kω||² i Σ||R_K(θ_h ω)||² konačni); korekcije se poništavaju pri zbroju fizičkih slojeva. U periodičkom slučaju ω ima nultu sredinu pa nulti mod θω u unutarnjem produktu ne smeta. C je alokacija globalnog gubitka prema vrtložnosti; nije fizička lokalna gustoća 2ν|S|². Za tu gustoću primijeniti iste filtre na S i uzeti koeficijent 2ν, uz zasebnu korekciju. Nema dodatnog zbrajanja dviju alokacija.

## 4. Kritični energetski trošak, uključujući fizikalnu skalu

Iz NS03: B=A_(K/2)≥A=A_K≥C=A_(2K)≥0, c=ν²/(16K), P_K=AC/[(B+c)(A+c/2)]. A=0 znači P_K=0. Za A>0, C≥P_K[A+3c/2+c²/(2A)]≥γ c P_K, γ=3/2+sqrt(2). Zato
**ν³Σ_K K∫ P_K≤2ΔE/(3γ).**
Neka m_h=√h M_h/ν^(3/2) iz VORTEX-DECAY03 i h_K=νK². Dvije parnosti amplitudnog niza h_K i 2h_K čine cijeli dijadički h niz. Točno
**2ν³Σ_K K∫ [m_(νK²)+sqrt(2)m_(2νK²)]=ΔE.**
Ovo je zajednički scale-invariantni oblik cijene fizičkog zauzeća, usporediv sa spektralnim budžetom. Ne dokazuje lokalno podudaranje amplitudnog praga i Fourierove frekvencije. Obje nejednakosti/identitet troše isti ΔE, ne zbrajaju se kao nezavisni troškovi. Za K≥k0 spektralni rep budžeta je ograničen s (2ν/(3γ))∫_s^t∫(x−4k0²)_+|û|²; fizički rep je 2ν∫_s^t Σ_(h≥h0) hM_h. Oba teže nuli na fiksnom konačnom glatkom prefiksu iz integrabilne enstrofije. Ni jedan ne daje uniforman maksimum u vremenu.
Na kritičnom trajanju 1/(νK²) obnova s P≥p0 ima cijenu najmanje 3γp0ν²/(2K). Zbroj 1/K po rastućim dijadičkim skalama je konačan. Negativna skalarna kontrola jediničnog zauzeća na svim skalama kompatibilna je s ponderiranim budžetom; nije singularna NS putanja.
Fizičke dimenzije E=L⁵/t², Z=L³/t², M_h=L³/t, A_K=L⁵/t², ν=L²/t, h=1/t, K=1/L, P,m bezdimenzijski.

## 5. Veza s nastavkom, bez spajanja neekvivalentnih premisa

VORTEX-DECAY03 pokazuje da na R³ limsup_(h→∞) sup_t m_h<0.37509566... (točan izraz u izvornom nalazu) dovoljan za nastavak. NS03/05/07 daju drugi dovoljan uvjet: uniformna kontrola potpisanog rada pri P_K prolazima. Ovdje dokazani dvostruki teleskop nije ekvivalencija tih uvjeta.
Na konačnoj periodičkoj domeni s fizičkim integralima volumen V, H_a=||ω1_(ρ>a)||_(3/2), dualna Soboljeva konstanta C_V: iz Plancherela, |û|=|ωhat|/|ξ| na nenultim modovima, W_k≤1_(|ξ|≥k), razdvajanja na ρ≤a i ρ>a:
sqrt(2k A_k)≤a sqrt(V/k)+C_V H_a.
Kad P_K≥p0, odabir a_K=ν sqrt(γ p0 K/(8V)) i k=2K daje H_(a_K)≥ν sqrt(γ p0)/(4C_V). To je jednosmjeran most fizičkog kritičnog repa, ne obrat. Konačni volumen ne prenosi se na R³.
Uniformno iščezavanje H_a pri a→∞ dovoljno je i za izravnu enstrofijsku apsorpciju na T³ ili R³: P=∫ω·Sω≤a||ω||²/√2+C_S² H_a||grad ω||²/√2 uz odgovarajuću homogenu Soboljevu konstantu. Energija daje samo ∫ H_a^(3/2) dt≤a^(-1/2)ΔE/ν. Univerzalna uniformna ograda ostaje OTVORENA.
Zatvoreni neforsirani periodički fluid nakon oduzimanja srednje brzine ima E(t)≤E(0)exp(-2νλ1t). Leray–Hopf eventualna regularnost nije isključenje ranijeg singularnog trenutka. Na no-slip stijenki vrijedi energetska/Poincaréova procjena, ali Fourierove jednadžbe ovdje ne prenositi na proizvoljnu domenu. TORUS26 penalizacijska disipacija ostaje dodatni član.

## 6. Reproducibilne provjere i odluka

Lokalno check01.py stvarno izvršen. 27007 Fraction kontrola (6000 spectral,12000 physical,9000 price,7 negative), bez kršenja. Tri eksplicitna solenoidalna triadna polja (uključuju pozitivnu i negativnu proizvodnju), dva prikaza N24/32, ν=.01. Max identitetski defekt 1.7763568394002505e-15, neovisni rotacijski/advektivni operator 1.873846166709408e-15, max matrica/komutator 5.551115123125783e-17. Max razlika prostornog reda prije korekcije .003266175141811767. Nulta korekcija uzorkovanih nul-točaka u svim šest stanja. Ovo su trenutne sintetičke T3 dijagnostike, ne nove DNS evolucije. Diskretna fizička nelinearna kvadratura ne certificira svaki kontinuumski sloj.
Lokalni source SHA256 bfa7e5bee7cd1637bdc93a520d1a78441e356331694b30c65c499474008bec62, git blob da5bdeba1c8c8c015e4fba9fb7245969151e086d, lokalni JSON SHA256 92e6240db1cc3fd7ffbfb5e9f2c7e93427eeeed067bd9a7918b110c1805887bc.
CI registriran za ponavljanje scalar/synthetic i tri arhivska FT31-J polja t=9.1 s izvornim ZIP hashovima; bez nove integracije. NS07 već SUCCESS (zapis u mainu), ne ponavljati. Paralelni NS07 i VORTEX-DECAY03 očuvani. Nova sinteza zatvara redundanciju globalnih bilanci, ne univerzalnu prepreku. Sljedeće treba tražiti ogradu istog preostalog nelinearnog rada u kritičnim prolazima ili uniformni fizički kritični rep. Bez novog PDF-a, native CORE dispatcha i proof admissiona. H12, EXIT_R3, FT31-I, GLOBAL_R3 OPEN.


## 7. Završni CI audit
[Run 49386537214](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49386537214), job 151999003593 SUCCESS. [Artefakt 16804889285](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49386537214/artifacts/16804889285), 26860 bytes; neovisno preuzeti ZIP SHA256 92b6382f54cf224d0a7122e56e0ae656bb494fcb8219e6a0d92f705f2aa82718 odgovara Actions digestu, CRC svih članova PASS. local01.json SHA256 identičan ranijem lokalnom zapisu 92e6240db1cc3fd7ffbfb5e9f2c7e93427eeeed067bd9a7918b110c1805887bc. archive01.json SHA256 1a4a78029b86afccc41d05d3987c892f4f4ecb9f693799fbf1263bfe744dcceb. Reproducirano 27007 racionalnih kontrola, nula kršenja; šest sintetičkih stanja i tri spremljena FT31-J polja, ν=.003, t=9.1. Maksimalni arhivski defekt identiteta 1.0658141036401503e-14, operatora 1.5121477039187754e-15; sintetička matrica 5.551115123125783e-17. Isti provjerivač nije neovisna formalna recenzija.

| tag | Z | stretching | viscous loss | net Z' |
|---|---:|---:|---:|---:|
| n96 | 18.81447429 | 31.81827600 | 31.66552458 | 0.15275142 |
| n96fine | 18.81453015 | 31.81789597 | 31.66620319 | 0.15169278 |
| n128fine | 18.78889030 | 33.95991843 | 33.91998070 | 0.03993773 |

Sve tri neto stope su pozitivne na tom uzorku, energija istodobno pada. N96 coarse→fine dt: neto −0.69305%; N96fine→N128fine: neto −73.67196%, stretching +6.73213%, viscous loss +7.11730%. Gotovo poništenje velikih članova čini rezidual osjetljivim na prostornu mrežu. Egzaktne bilance potvrđene, prostorna konvergencija neto stope NOT_ESTABLISHED. Nema nove DNS, univerzalnog dokaza, PDF-a ni proof admissiona. Očuvani konkurentni VORTEX-DECAY04 i ostali radovi; ovaj audit ne ocjenjuje noviji NS08. Za dalje treba kvalificirati potpisani neto rad, ne samo identitete ili velike pojedinačne članove.
