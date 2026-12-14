# RAW-FIELD-PERTURB43 — neto snaga koncentracije, centralni momenti i fazne perturbacije

14.12.2026. | RESEARCH_ONLY | R³ OPEN | native CORE NOT_RUN za ovaj novi lokalni panel.
Nastavak [RELATIONS37](../evidence/RAW-RELATIONS37/EQUATIONS.md), [UNIFIED38](RAW-UNIFIED-RELATIONS38.md), [LOCAL38](CORE-STRAIN-LOCAL35-38.md). Bez izmjene solvera ili dokazne memorije. Sačuvati frozen HOLDOUT33 2/12, ciljano 6/12. Posebne H12 grane nisu ovim zapisom spojene.

## 1. Jedinstvena bilanca

Za glatko solenoidalno neforsirano polje na T³ (prostorni prosjek), odnosno na R³ uz dovoljan pad i konačnost svih normi, neka A=−Δ, N=Π(u×curl u), u'=N−νAu, m=2E=||u||²>0, Z=<u,Au>/2, J=||Au||², P=<Au,N>, ρ=Z/E, B=A−ρI, R=Bu. B komutira s A, <R,u>=0.

E'=-2νZ; Z'=P−νJ; Dρ=ν||R||²=ν(J−2Z²/E)≥0; F=P−Dρ; Eρ'=F.

Dρ'=2ν<B²u,N>−2ν²||∇R||². Izvod: R'=B u'−ρ'u, a posljednji član nestaje u <R,R'>. Ne treba zanemarivati nelinearni predznak.

P'=||Sω||²−∫ωᵀ(Hess p)ω+DP(u)[−νAu], S=sym∇u, ω=curl u; DP(u)[h]=<Ah,N>+<Au,DN(u)[h]>; DN(u)[h]=Π(h×curl u+u×curl h). U Galerkinu dodati DP(u)[(Q−I)N]; rezidual izvan reza nije nestao. F'=P'−Dρ'; ρ''=F'/E+2νρF/E. Na F=0 vrijedi ρ''=F'/E. Strogo F'>0 daje lokalni prijelaz iz pada u rast ako F=0, obratno za F'<0. Nema univerzalnog predznaka tlaka.

Tri režima: P<Dρ oba Z i ρ padaju; Dρ<P<νJ, Z pada a ρ raste; P>νJ oba rastu. Energija opada u sva tri za Z>0. Degeneracije na jednakosti ostaju zasebne. ρ je spektralna sredina, ne dokaz prostorne koncentracije ili singularnosti.

## 2. Egzaktna rekurzija centralnih spektralnih momenata

M_q=<u,B^q u>/m, q cijeli ≥0, M0=1, M1=0, M2=W≥0. Za q≥1:
M_q'=(2/m)<B^q u,N>−2ν M_(q+1)−qρ'M_(q−1).
Derivacija: B'=−ρ'I, m'=-2νρm; članovi s ρM_q u viskoznom dijelu i derivaciji nazivnika se ponište. Posebno W'=2<B²u,N>/m−2νM3.
M3 može biti negativan. To ne proturječi nepozitivnom viskoznom članu za Dρ, jer Dρ=νmW i m opada. Ovo je hijerarhija, ne skalarno zatvaranje.

Normalizirana toplinska perturbacija v_s=√m exp(−sA)u/||exp(−sA)u||, za s≥0 (na konačnom spektru i s oko nule), daje v_s'|0=−R, ∂sρ=−2W, ∂sW=−2M3 i ∂sF=−DP(u)[R]+2νmM3 pri s=0. Perturbacija nije stvarna NS putanja. Negativni M3 znači da ova normalizirana toplinska operacija povećava W iako smanjuje ρ.

## 3. Fazna perturbacija čuva sve modalne energije

Na T³ uzmi realni neparni Fourierov multiplikator θ(−k)=−θ(k), T=iθ, |θ|≤1; u_s=exp(sT)u. T je antisamoadjungiran, komutira s A i curl. E,Z,J,helicnost,ρ,W i Dρ ostaju nepromijenjeni za svaki s. Iz toga:
∂sF|0=DP(u)[Tu]=<Au,DN(u)[Tu]−T N(u)>.
Zajednička translacija θ=k·a ima nultu derivaciju zbog translacijske ekvivarijantnosti. Opća modalna faza ne mora.

Betchovljev identitet P=−(4/3)∫tr(S³) daje DP[h]=−4∫tr(S² S_h)=<G,h>, G=4Π div(S²). Za realan periodički Fourierov par g_k=Re(conj(G_k)·i u_k) je neparan. U dopuštenoj klasi |θ_k|≤1 prvi red se maksimalizira θ_k=sign(g_k); maksimum Σ|g_k|. To je lokalno optimiranje derivacije, ne globalni maksimum P, ne kontrola spontano nastalih faza. Na R³ analogna tvrdnja zahtijeva prikladnu mjerljivost, regularnost i integrabilnost; nema novog R³ testa.

Amplitudna perturbacija v=a u za a>0: F(v)=a²(aP−Dρ); pri P>0 i Dρ>0 trenutni prag a*=Dρ/P. Pri fiksnom u i ||R||>0 viskozni prag ν*=P/||R||² ako P>0. Ovi su trenutni pragovi, a ne jamstvo predznaka na cijeloj evoluciji. Degeneracija R=0 daje P=0.

## 4. Numerička provjera (lokalno izvršena)

Prethodni threshold panel: 10 konfiguracija, 186 stanja; max apsolutni defekt tlačne bilance uz Galerkin korekciju 4.618527782440651e−14. Seed 141241, ν=.02, amplitude RMS 1.3, N28 K6 dt=.00125: F od −.249448 do +.458475 oko T=.04; uzorkovani obrat (.0125,.015), Z(T)−Z(0)=−.0471256241541. Na N20 K4 obrat kasni; to nije kontinuirana ograda. [Kod](../evidence/RAW-FIELD-PERTURB43/drnas_threshold_audit.py).

Novi panel [kod](../evidence/RAW-FIELD-PERTURB43/drnas_phase_moments41.py): 3 prethodno korištena seeda, 2 prostorna reza (N24 K5 i N32 K7), dt=.0025, T=.03; 12 stanja (0 i T), nisu 12 nezavisnih seedova. Fazni s=±.1, centralne razlike ε=1e−5 za fazu, toplinu i RHS. U tablici N32 K7 t=0:
| seed | ν | F− | F0 | F+ | M3 |
|---|---:|---:|---:|---:|---:|
|141241|.02|−.491511294|−.249448133|−.006894640|−6.345652693|
|141242|.005|−.235918705|−.033321486|.172841726|−2.911779406|
|141243|.005|−.319324982|−.107031960|.095827286|−2.452659176|

Max razlika gradijent/DP 8.88e−16; komutator 2.22e−15; m,ρ,W invarijante 8.88e−15; fazna centralna razlika 3.37e−10; toplinska ρ 7.91e−9, W 1.34e−7, F 4.55e−8; vremenska centralna razlika W' 4.84e−9, F' 5.33e−10. N32 završni izvanrezni ||(I−Q)N|| maksimum .003009; N24 .041336. To nisu apriorne ograde ili formalni intervali. F(t=.03) je pozitivan u sva tri seeda na oba reza; nijedna fazna perturbacija nije zasebno vremenski evoluirana u novom panelu. M3 je negativan u svih 12 stanja. Korisno razdvojiti F i Dρ od W. [Sažetak](../evidence/RAW-FIELD-PERTURB43/summary.json).

## 5. H12 i nova prioritizacija

Arhivski H12 na 5 mreža/koraka: 1029 uzoraka; F<0 u svima. N96 maksimalni P/Dρ=.455834658969, uzorkovana rezerva ≥54.4165%; numerički kriterij, ne kontinuirana ograda. [DISSIPATION40](https://github.com/Frane12/DRNAS-GENESIS/blob/core/h12-window39/research/navier_stokes/teorija_polja/evidence/RAW-H12-DISSIPATION40/README.md).
[TRANSFER41 i SELF42](https://github.com/Frane12/DRNAS-GENESIS/blob/core/h12-window39/research/navier_stokes/teorija_polja/evidence/RAW-H12-TRANSFER41/README.md) prijavljuju Z'<0 kroz 36/128 ćelija do 25/16, uvjetno na kontinuiranu usporedbu. Nije nova potvrda globalnog F<0. Prvi otvoreni podkorak ima samointerakcijsku ogradu oko .115914. Uporaba zajedničkih faza i lokalizacije smanjila je prenesenu ogradu gradijenta na 24. kraju za 36.36%; ciljati rezidual u ćelijama 21–24, zatim novu intervalnu ogradu F iz P i W (ne samo Z'). Ne mijenjati postojeće H12 workflow grane niti duplicirati aktivne kampanje.

Sljedeća provjera: neovisni frozen seedovi, evolucija parova s istim modalnim energijama i različitim fazama, pozitivni/negativni M3, odvojeni dt i prostorni rez, izračun punog reziduala i intervalnih ograda za F. Za globalnu kontrolu ρ treba apriorna kontrola ∫F₊/E dt; to samo po sebi nije kriterij regularnosti. Uniformni kritični kriterij i prijelaz T³→R³ ostaju otvoreni. Native CORE i CI ovog novog panela NOT_RUN; rezultati čekaju neovisnu stručnu provjeru.
