# RAW-SHELL-NS07 — egzaktni viskozni kvadrat potpisanog rada

14.12.2026. | EGZAKTNO pod pretpostavkama NS03–05, numerički pilot T³, uniformna R³ ograda OTVORENA. Izvori [NS03](RAW-SHELL-NS03.md), [NS04](RAW-SHELL-NS04.md), [NS05](RAW-SHELL-NS05.md), [NS06](RAW-SHELL-NS06.md). Polazni HEAD 0c50b4c96401ded9d8e3dfc89037e9836a7bc380, koji uključuje paralelni VORTEX-DECAY03. Nije tvrdnja bibliografske novosti.

## 1. Koercivnost stvarnog množitelja

U fizičkom R³, za fiksnu glatku solenoidalnu putanju, unitarni Fourier i oznake NS03, pišemo x=|ξ|², y=x/K², M=B+c, c=ν²/(16K), w=A/(A+c/2), s=C/(A+c/2), d=s(1-w), P=(A/M)s. G=wW_(2K)+dW_K−PW_(K/2). Definiramo m=(x−qK²)G≥0, R=∫m|û|² i D0=2νqK²P(c/M+1−w). Iz NS03 točno P'=J_G/M−νR/M−D0. Ovdje q=1 za P=0, 1+3P/d za 0<P≤d, 4+12(P−d)/w inače.

Budući da 0≤C≤A≤B, s≤w≤1, d≤w(1−w)≤1/4. Neka γ=max(w,4d)≤1. G(q)=0 (argument y); na y≥1 nagibi su d/3 i w/12 ili nula, pa |G|≤γ|y−q|/12. Na y≤1, |G|≤P=|G(1)|≤γ(q−1)/12≤γ(q−y)/12. Ako P=0, ista tvrdnja vrijedi jer d=0 (ili A=C=0). Na 0≤y≤16 izravno slijedi yG²≤(4γ/3)(y−q)G. Za y≥16 je G=G∞≥0; y/(y−q) je nerastuća, pa ista ograda slijedi s y=16. Degeneracija q=16 daje G∞=0; na m=0 je G=0. Dakle

    G² ≤ γ m/(12K²),   xG² ≤ (4γ/3)m.

Ne dijeliti nulom; omjeri s m=0 definirani kao nula. Ograde ne zahtijevaju diferenciranje G, q ili γ.

## 2. Egzaktna kompozicija nelinearnosti i viskoznosti

Zadržimo ℓ=P_[Q,Λ)u iz NS05, Q=K0^(3/5)K^(2/5), Λ=4K+K0^(−3/4)K^(7/4), i trenutni G,M punog polja. N(ℓ)=−Πdiv(ℓ⊗ℓ). U Fourierovom prostoru definiramo

    V=√m ℓ̂, F=1_[Q,Λ) (G/√m) N̂(ℓ),
    R_out=∫_{izvan prstena} m |û|² ≥0,
    e_K=(J_G−J_ℓ)/M.

Tada J_ℓ=Re<V,F>, R=||V||²+R_out. Potpuni kvadrat daje **egzaktno**

    P' = e_K + [||F||²/(4ν) − ν||V−F/(2ν)||² − νR_out]/M − D0.

NS05 dokazuje ∫|e_K|→0 duž fiksne glatke putanje na cijelom konačnom vremenskom intervalu, ne uniformno po svim podacima. Kvadrat nije nova dinamika ni novi neovisni uvjet. Čuva predznak i negativnu korelaciju, a R_out čuva punu viskoznu rezervu. Odbacivanje kvadrata samo daje dovoljnu gornju ogradu, ne ekvivalenciju. Dimenzije R: L³/t², V norma L^(3/2)/t, F norma L^(7/2)/t², ν=L²/t, M=L⁵/t²; svi članovi P' su 1/t.

## 3. Dvije jednostrane ograde istog izvora

Iz prve skalarne ograde ||F||²≤γ/(12K²)||P_[Q,Λ)N(ℓ)||². Dodatno za simetrični tenzor T=ℓ⊗ℓ−|ℓ|² I/3, Lerayeva projekcija uklanja trag, a u ortonormiranoj bazi s prvom osi ξ/|ξ| vrijedi |Π_ξ T̂ ξ|²≤|ξ|²||T̂||_F²/2, jer se dvije izvan-dijagonalne komponente broje dvaput. Plancherel i ||T||²_F=(2/3)|ℓ|⁴ daju

    ||F||²≤(4γ/9)||ℓ||_4⁴,
    J_ℓ/M−νR/M−D0≤γ||ℓ||_4⁴/(9νM)−D0.

Stresna ograda je konzervativna, nije zatvoren globalni zakon. Dovoljan (jači, ne ekvivalentan) NS05 kriterij jest limsup po dijadičkim K sup_{I} [∫_I (||F||²/(4νM)−D0)dt]_+ < 1/10, gdje su I isti prolazi 1/10<P<1/5. Odbacuje oba nenegativna gubitka. Bolji kandidat koristi puni kvadrat, R_out i D0 zajedno. Integrabilnost ||∇u||² sama ne kontrolira taj normalizirani izvor; iz ovoga ne slijedi uniformna viskozna dominacija. VORTEX-DECAY03 prostorni kapacitet i ovaj spektralni kvadrat nisu dokazano ekvivalentni. Ne mijenjati H12, EXIT ni FT31-I statuse.

## 4. Lokalna provjera (izvedeno)

30.000 egzaktnih Fraction kontrola, uključujući nultu energiju, nulti P, korijen, rubove rampi i y=1000. Dva nova deterministička početna polja s ovisnošću o z; ν=.02 i .007. Puni projektirani rotacijski operator, strogi 2/3 rez, RK4, periodički prostorni prosjeci; N=32,48, dt=.005 i .0025 na N32, T=.1. Pet uzoraka po evoluciji, K=2,3,4, Q=K/4, Λ=5K. Šest evolucija, 90 dijagnostika, max apsolutni defekt kvadrata 1.2828280104848488e−15, puni P' defekt 1.2741543931049648e−15, max relativni 3.9962041049819914e−16. Izvor/kapacitet stresa max .1067891626; izvor/ograda nelinearne sile max .9656990302. Neto rad pozitivan u 74/90, max P=.0873614334, pa nema potpunog prolaza 0.1→0.2. Nije test zatvaranja kriterija. Max odvojene vremenske razlike P,net,izvor 2.26e−11,1.61e−10,9.89e−10; prostorne 2.02e−6,6.64e−5,5.76e−4. Ove razlike nisu certificirane kontinuumske pogreške. [Sažetak](../evidence/RAW-SHELL-NS07/local_summary.json), [reprodukcija](../evidence/RAW-SHELL-NS07/check07.py). Novi cilj ne duplicira NS06: provjerava puni kvadrat i stvarni omjer izvora i rezerve, ne rastav UV predznaka.

## 5. CI i daljnji rad

Registriran novi read-only Actions worker na zamrznutim FT31-J N96/128 arhivima (izvorni hashovi provjeravaju se preko postojećeg NS06 loadera); nema ponovne integracije arhivske putanje. K=4,6,8; 16 stanja ×3=48 novih dijagnostika. Izlaz i stvarni run treba očitati, uspjeh se ne pretpostavlja. Prioritet: izravno procijeniti potpisani kvadrat tijekom kritičnog prolaza na provjerenom ulazu, uz prostornu i vremensku kontrolu; tražiti uniformnu R³ ogradu bez zamjene potpisanog rada velikom apsolutnom ogradom. Native CORE SAT/MATH/NHC NOT_RUN; nije neovisna stručna recenzija. H12, EXIT, UNIFORM_SCALE, GLOBAL_R3 otvoreno.


## Završni CI audit
[Run 49385156899](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49385156899) SUCCESS, job 151994109043. 16 originalnih FT31-J polja 96³/128³, t=8.8–9.5, 48 novih dijagnostika; 30.000 racionalnih kontrola ponovno izvedeno (ne novi nezavisni dokaz). Max defekt kvadrata 1.8557204384261894e−15, puni P' 1.8882465036007545e−15. Max omjer izvora prema stresnoj ogradi .0246692426, prema ogradi nelinearne sile .7739500257. Neto stopa pozitivna 42/48, max P=.1172144611, bez dokazanog prolaza do .2. Izvorni ZIP hashovi provjereni u CI-u; izlazni artefakt 16806826593, digest iz metapodataka nije neovisno ponovno hashiran. [Audit](../evidence/RAW-SHELL-NS07/log_review07.json). Ne zaključivati prostornu konvergenciju iz identiteta. Lokalni PDF 6.12R dodaje dvije NS07 stranice, ne mijenja ranije stranice; [manifest](../SHELL_NS07_PDF_MANIFEST.json), binarni prijenos nije izveden. Sljedeće ciljati potpisani kvadrat na postojećem overlap ulazu s potpunim prolazom; tražiti apriornu ogradu kroz sve visoke skale. R³ OPEN.
