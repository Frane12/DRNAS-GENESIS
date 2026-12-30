# Što znači „sve konfiguracije” i „globalno”: potpuni prostor, stvarni razvoj, konačan horizont

30.12.2026. **GLOBAL REGULARITY — OPEN.** Sjedinjuje prethodne STATE_GRAPH_SAFE_BASIN, NORMALIZED_RESPONSE_PREDICTION, EXHAUSTIVE_CERTIFICATE_COVER, potpisane skale, lokalni tlak i rekordnu geometriju. Ne uvodi pomoćnu fiziku, ne tvrdi da je problem riješen.

## 1. Matematička definicija svih fizički dopuštenih početaka

Model: cijeli prostor R³, ν>0 fiksan, neforsiran, nestlačiv, konačna kinetička energija. Neka s≥4 bude fiksan. Definiramo

    X = H^s_σ(R³) = {u₀∈H^s(R³;R³): div u₀=0}.

Za klasične glatke, brzo opadajuće podatke originalne R³ tvrdnje posebno X_S=Schwartz_σ ⊂ X. Službeni opis: [Fefferman, Clay Mathematics Institute](https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf). Ni jedan dopušteni u₀ ne može se odbaciti zato što njegova geometrija ne nalikuje već testiranim vrtlozima. Točka, singularna mjera i nesolenoidalni ulaz nisu ista početna klasa.

Stvarna evolucija je maksimalni jaki tok Sν(t)u₀, definirana samo dok postoji glatki/strong nastavak:
    Gν = {(u₀,t,u): u=Sν(t)u₀, 0≤t<T_max(u₀)}.
Pritisak p je vezan uz svaki u preko p=(−Δ)^−1 ∂_i∂_j(u_i u_j) (prostorna konstanta je gauge). U svakom trenutku puna dinamika određuje tangent Fν(u)=−νLu−Π[(u·∇)u]. Ponovljeni rez iste putanje mora nastaviti isto polje i isti puni tlak; nema resetiranja.

**Globalna tvrdnja:** ∀u₀∈X, T_max(u₀)=∞ (ili ograničiti kvantifikator na službenu klasu X_S). To je različito od uniformnog zajedničkog numeričkog C za sve u₀. Dovoljno je dokazati za svakoga podatkovno/ vremenski ovisne konačne ograde na svakom konačnom vremenu. Cijeli prostor istodobno znači da se puni nelokalni tlak ne može birati samo u jednoj zoni.

## 2. Egzaktni početni rječnik koji stvarno pokriva cijelu X

Za nenulto u₀, U₀=||u₀||₂²,Z₀=||∇u₀||₂², ℓ=√(U₀/Z₀)>0, a=√U₀/ℓ^(3/2), f(y)=u₀(ℓ y)/a, R=aℓ/ν=(U₀Z₀)^(1/4)/ν. Tada f∈X, ||f||₂=||∇f||₂=1. Za svaki nenulti dopušteni početak postoji točno takav trojac:

    (ℓ,R,f) ∈ (0,∞)×(0,∞)×F, F={f∈X: ||f||₂=||∇f||₂=1}.
    u₀(x)=(νR/ℓ) f(x/ℓ).

Obratno, svaki takav trojac daje legalno u₀. Nulto polje zaseban je dokazivo globalni slučaj. Ovo je bijekcija bez zamjene stvarnog f skalarima. Cijeli bezdimenzijski razvoj određen je parom (R,f), s=νt/ℓ²,
    v_s=−Lv+R N(v), div v=0, v(0)=f,
    u(t,x)=(νR/ℓ)v(s,x/ℓ).
U jediničnoj viskoznosti w=Rv je standardni NS s početkom Rf. Fizičko skaliranje je ovdje egzaktnu promjenu koordinata i amplitude istog zakona, a ne proizvoljan postulat o neovisnom tlaku. Na svakom lokalnom pomaku i promjeni skale vrijede točne kompatibilnosti MOVING_PEAK_PRESSURE_COMPATIBILITY.

U f je sadržana sva prostorna faza, orijentacija, geometrija i intenzitet po relativnim skalama. R označava omjer globalnog intenziteta i difuzije. ℓ pretvara rezultat u fizičku duljinu i vrijeme. Raniji kontraprimjeri dokazuju da U,Z,C ili cijeli energetski spektar ne zamjenjuju f. Time "sve konfiguracije" više nije neiscrpan popis tipova vrtloga nego matematički precizna cijela familija.

## 3. Globalnost se egzaktno svodi na konačan horizont za svaki R

Neka q_* >0 bude validirani dovoljni produktni prag za globalan nastavak u jediničnoj viskoznosti; konzervativno možemo uzeti već dokazani 27π⁴, a prema internom trijadno-radijalnom auditu
    q_sig=(1009/1000)(2²⁸ π²/243)≈11.000.806,27.
Za standardni w=Rv u sigurni bazen ulaz znači Q_w=||w||₂²||∇w||₂²≤q_* (prag s rubom; za prag sa strogom nejednakošću uzeti bilo koji strogo manji q_*). Točno Q_w=R⁴ Q_v, Q_v=U_vZ_v. Po običnoj energiji iste normalizirane putanje
    U_v′=−2Z_v,   (U_v²)′=−4Q_v,   U_v(0)=Z_v(0)=1.
Ako još nije ušao u sigurni bazen, Q_v>q_*/R⁴. Ne može ostati izvan bazena na glatkom intervalu duljine s_H=R⁴/(4q_*), inače U_v(s_H)²<0 (stroga nejednakost na cijelom promatranom intervalu). Ako je u početku siguran, već je gotov.

**Egzaktna redukcija bez pretpostavke globalnosti:**

    T_max(R,f)=∞
       ⇔ stvarno rješenje v(R,f) glatko preživi [0,s_H(R)]
       ⇔ stvarno rješenje uđe u validirani sigurni bazen u nekom konačnom glatkom vremenu.

Prvi i zadnji smjer koriste poznati kriterij nastavka; srednji smjer koristi identitet energije. U fizičkom vremenu T_H=ℓ²s_H/ν=U₀²/(4ν·ν⁴ q_*). U bezdimenzijskom prikazu horizont ovisi SAMO o R, ne o geometrijskom f. Za cijeli interval R∈[R_-,R_+] dovoljan je zajednički horizont s_H(R_+). **Ovo skraćuje cilj, ne dokazuje da se taj horizont može preživjeti za sve f.** Nije dopušteno pretpostaviti glatko rješenje do s_H, pa iz toga proglasiti globalnost.

## 4. Kako uvesti matematički konačne alate za neiscrpne familije

U prethodnom radu dokazano: valjani puni residual certificate daje otvorenu H¹ okolinu početnog polja (uz interval R) koja glatko preživi do T i dosegne sigurni bazen; svaka globalno regularna konfiguracija ima takvu konačnu referencu s proizvoljno malim punim rezidualom. To je matematički teorem obuhvatnosti, ne računalni algoritam odlučivosti za proizvoljne realne funkcije.

Sada definiramo eksplicitne **kompaktne klase za prostorno lokalizirane podatke**. Za n=1,2,... neka
    K_n={(R,f): 1/n≤R≤n, f∈F, ||f||_{H^s}≤n, ||(1+|x|) f||₂≤n}.
K_n je kompaktan u standardnoj topologiji R×H¹; neke prve klase mogu biti prazne. Dokaz: iz ograničenog H^s, s>1, lokalna Rellichova teorema daje jak H¹ podniz na svakoj fiksnoj kugli. Prostorni L² rep je ≤n/(1+B) izvan radijusa B. Za glatki cutoff χ_B koji je 1 izvan B i 0 unutar B/2, ||χ_B f||_{H^s} uniformno omeđen s n (derivacije cut-offa kontrolirane za B≥1). Interpolacijom ||χ_B f||_{H¹}≤const ||χ_Bf||₂^(1−1/s)||χ_Bf||_{H^s}^(1/s), pa i H¹-rep uniformno ide u nulu. Lokalno + rep daje jak H¹ podniz. Ograničenja viših normi i težine ostaju u limitu slabom/semi-kontinuitetom i Fatou, U=Z=1 i div=0 jakom H¹ konvergencijom. R interval je kompaktan. Zato limit pripada baš K_n.

Svaki nenulti brzo opadajući glatki početni u₀ (iz X_S) nakon normiranja ima par u nekom K_n. Unija K_n točno obuhvaća normirani H^s class s konačnom prostornom težinom (1+|x|)f∈L², ne sve nelokalizirane H^s podatke. K_n mogu sadržati lokalizirane H^s podatke koji nisu Schwartz. Stoga kompaktno iscrpljenje daje dovoljan dokazni program i za službenu Schwartz klasu, ali ne smije se tvrditi da samo globalnost svih Schwartz polja automatski dokazuje globalnost svih graničnih K_n članova. Za cijeli H^s bez prostorne težine potreban je i drugi argument; ne primjenjivati lažni globalni kompaktni pokrov ili gustoću kao dokaz.

**Pravi alat provjere:** neka {C_i} bude familija valjanih otvorenih punih certifikata u R×H¹, iz NORMALIZED_RESPONSE_PREDICTION i EXHAUSTIVE_CERTIFICATE_COVER. Za bilo koji K_n:
    svi članovi K_n globalno regularni ⇔ postoji konačan validan pokrov K_n ⊂ ∪_{i∈I_n} C_i.
Jedan smjer je zvučnost certifikata, drugi obuhvatnost + kompaktnost. Ako za svaki konačan pokrov iz kompletne familije dokažemo da postoji nepokriven član, svojstvo konačnih presjeka relativno zatvorenih kompaktnih ostataka daje jednog istog singularnog početka u K_n. Nije dopušteno zaključiti singularnost samo zato što trenutna ograničena pretraga nije našla pokrov. Ovo je precizan matematički smisao "sve konfiguracije" i "globalno" na cijeloj lokaliziranoj familiji. Ne tražimo numerički pregled svih konfiguracija, nego dokaz koji pokriva neprebrojive skupove po klasama.

## 5. Rječnik reakcija i zabranjenih povijesti

Za konkretni u₀, pravi matematički objekti: (R,f), graf stanja Gν, puni operator Fν, geometrija vrha (M,ξ,α,d), lokalna pohrana i neto rubni rad K_R,Φ_R, lokalni D_R i skalno kompatibilni puni tlak, spektralni potpis P_φ−ηP₂−ν(A_φ−ηA). Sve su to funkcionali stvarnog istog u; niti jedan sam po sebi nije potpuni state descriptor. Definiramo klase kao skupove f s preciznim predikatima nad cijelom stvarnom poviješću, npr. dokaz glatkoće kroz T, potpis lokalnog rasta i pad na fiksnim presjecima, prijelaz u siguran bazen. Opis klase koji je samo nužan uvjet nije certifikat dopuštene fizikalne evolucije. Jači alati: pune residual ograde na cijeloj klasi, stvarni presjek i kompatibilnost preko preklapanja i sve zakone iste energije.

Alternativna egzaktna karakterizacija singularne klase u maksimalnom jakom toku: ako T*<∞, M(t)=||curl u(t)||∞ mora biti neograničen; inače standardni enstrofijski zakon (Z′≤2M Z) i H¹ nastavak daju kontradikciju. Stoga za neki m0>0 i ista u₀ postoje prvi rekordi t_j s M(t_j)=2^j m0, t_j↑T*. Obratno, takav niz stvarnih rekorda jednog istog prefiksa s konačnim vremenskim limesom ne može imati glatki nastavak preko tog limesa. Svaki presjek je ista putanja, ne novi legalni f s drugim početkom. Ako je M samo supremum, koristiti skoro-maksimalne točke u lokalnim lemama; za glatke opadajuće presjeke nenulti maksimum dosegnut je.

Na svim stvarnim rekordima vrijedi potpisani zakon
    ∫_{t0}^{t_j} (α_active−ν d_active) dt = j log 2,
sa svim padovima, nestriktno monotonim fazama, i promjenama maksimalne grane. Zajedno s novim lokalnim D_j>δ, točnim rubom K_R′+νG_R=Φ_R, normiranom kompatibilnošću tlaka i sumabilnim dalekim doprinosom, to je **nužni sustav jedne hipotetske stvarne singularne povijesti**. Ne proglasiti da svaka algebraička kombinacija ovih nužnih uvjeta jest NS rješenje. Globalni dokaz traži isključenje svih takvih same-history putanja iz pune jednadžbe, ne samo opovrgavanje odabrane skalarne relaksacije.

Primjer univerzalnog dokaznog cilja: za sva početna polja i svaki konačan T dokazati podatkovno ovisnu gornju ogradu stvarne kumulativne akcije
    sup_{0≤t<min(T,T_max)} ∫_0^t (α_active−νd_active) ds ≤ C(u₀,ν,T)<∞.
To bi dalo M(t)≤M0 e^C, H¹ nastavak i globalnost. Ovaj cilj je OTVOREN. Ekvivalentni ciljevi: preživljavanje s_H za sve (R,f), izostanak potpune rekordne same-history povijesti, eksplicitna pokrivenost svih relevantnih K_n. Ekvivalentnost ne stvara novu fiziku ni besplatan dokaz.

## 6. Pravilo rada CORE/NEMESIS/GENESIS

GENESIS: izvod novih univerzalnih potpisanih relacija iz Fν i točnog reachability, s prioritetom kritičnih zona. CORE: logički razlikovati dovoljan uvjet, nužnicu, ekvivalenciju i identitet; provjeriti obuhvatnost klase, uniformnu marginu, i točnost otvorenog/kompaktnog pokrova. NEMESIS: tražiti stvarne ulaze u zadanim K_n ili uvjetnim klasama, provjeravati isti t=0 i puni tlak; ne zamijeniti parametre nezavisnim brojevima, ne prebrojavati konačne testove kao sve konfiguracije. Ako je dokazni cilj neprođen, OPEN, ne "sigurno nema".
 
**NOVI alat:** potpuna parametarska definicija svake konfiguracije, bezdimenzijski konačni horizont neovisan o f za fiksni R, te konkretno kompaktno iscrpljenje lokaliziranih početnih familija koje dopušta konačne certifikate za cijelu klasu. Globalna pokrivenost nije dokazana. ¾D₃ netaknuto.
