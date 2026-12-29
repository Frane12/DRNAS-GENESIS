# DRNAS – prostorne korelacije i egzaktni srednjopojasni rad

29. 12. 2026. Nastavak potpisanog [MIDDLE_BAND_KINETIC_MEMORY](MIDDLE_BAND_KINETIC_MEMORY.md) nakon pregleda korisnikova dodatka o četiri točke. Ovdje je izvod samostalan; ne pohranjuje se korisnikov PDF niti njegova privatna mjerenja. Neforsirani glatki 3DNS na R³, ν>0; u nastavku normalizirane varijable iz prethodnog rada. ¾D₃ netaknuto.

## 1. Što se može dobiti iz punog polja

Na istom dvorekordnom paru [-D,H] neka M bude fiksna ortogonalna projekcija na stvarni srednji pojas, ℓ=Mv, L=−Δ, S=Sym∇ℓ, G_ij=Σ_k∂_k v_i∂_k v_j, N=−P div(v⊗v), r=v_σ−Lv=N−2Lv. P je Lerayeva projekcija, a ψ šator s rubovima 0,1,0.

Prethodni egzaktni rad je

    W_M = −2∫ψ[∫S:G dx + ⟨Sv,r⟩] dσ.

Iz simetrije S i integracije po dijelovima na glatkim poljima:

    ⟨Sv,Lv⟩ = ∫S:G dx + Σ_{ijk}∫∂_k S_ij v_j ∂_k v_i dx
              = ∫S:G dx + (1/2)∫(LS):(v⊗v) dx.

Stoga slijedi istovjetni potpisani zapis, bez promjene ciljnog objekta:

    W_M = 2∫ψ[ C_3 + C_3^L − C_4 ] dσ,
    C_3   = ∫S:G dx,
    C_3^L = ∫(LS):(v⊗v) dx,
    C_4   = ⟨Sv,N⟩.

Korištenjem samoadjungiranosti Lerayeve projekcije i integracije po dijelovima dobiva se

    C_4 = Σ_{ab}∫ ∂_b[P(Sv)]_a v_a v_b dx.

Stvarni tlak, konvekcija i deformacija ostaju u jednoj kontrakciji. Ekvivalentno C_4=−⟨Sv,(v·∇)v+∇p⟩. Tlačni doprinos nije nestao: sadržan je u projekciji P(Sv), s punim Poissonovim odzivom. Projekcija M je fiksna na zadanom paru; pri promjeni para ista konstrukcija se ponavlja s novim stvarnim rezovima. Nema dodatnog člana za trošenje ili pretpostavljene dekorelacije.

## 2. Koje korelacije doista nose preostalu informaciju

Za cijelo polje definiramo necentrirane integrirane prostorne momente

    T_d(r_1,...,r_{d−1}) = ∫ v(x+r_1)⊗...⊗v(x+r_{d−1})⊗v(x) dx,

za d=3,4 i sve odmake. Glatkoća i konačna energija dovoljne su za ovu definiciju na svakom regularnom presjeku. Linearne kontrakcije T_3 s izvedenicama i filtrom M daju C_3,C_3^L; kontrakcija T_4 s M i Lerayevim kernelom daje C_4. Za oštre cutove kernel se razumije kao distribucijska/Fourierova kontrakcija, ne pretpostavlja se njegova apsolutna integrabilnost.

Eksplicitno, sa unitarnim Fourierom c_F=(2π)^(−3/2), m(k)=indikator srednjeg pojasa, P(k)=I−k⊗k/|k|²,

    Ŝ_ij(k) = (i/2) m(k)[k_j v̂_i(k)+k_i v̂_j(k)],
    f_i = Σ_j S_ij v_j,
    f̂_i(k) = c_F Σ_j ∫ Ŝ_ij(p) v̂_j(k−p) dp,
    N̂_i(k) = −i c_F Σ_ab P_ia(k) k_b ∫ v̂_a(q) v̂_b(k−q) dq,
    C_4 = Re ∫ Σ_i conjugate(f̂_i(k)) N̂_i(k) dk.

Ovo je puna četveromodalna kontrakcija s fazama i stvarnim vektorskim polarizacijama. Ne svodi se na energiju modova ni lokalni skalar. Cijeli translacijski moment četvrtog reda na periodičkoj domeni s nultom srednjom brzinom jest povezani kumulant PLUS sva tri produkta parnih momenata. Sam povezani dio nije C_4. Za nenultu sredinu treba i odgovarajuće srednje i nižeredne dijelove. Na R³ koristi se gornji integral, a ne dijeljenje beskonačnim volumenom.

Četiri fiksne točke ili četiri čestice mogu dati vrijedan lokalni dijagnostički signal, ali ne određuju nelokalnu kontrakciju P. Potrebna je cijela prostorna konfiguracija i povijest. Hidrodinamička evolucija T_4 uključuje potpune peteromodalne izvore. Zbroj svih modova sam po sebi ne dokazuje njihovo poništavanje. Nema zatvaranja hijerarhije bez dodatnog dokaza.

## 3. Jedan matematički objekt za GENESIS i NEMESIS

Na stvarnoj putanji, u istim rezovima i s istom normalizacijom, računati:

    DIRECT  = −2[∫S:G + ⟨Sv,r⟩]
    REGROUP = 2[C_3 + C_3^L − C_4]
    LERAY   = Σ_ab∫∂_b[P(Sv)]_a v_a v_b.

Provjeriti DIRECT−REGROUP i C_4−LERAY, uz zasebni rezidual diskretne dinamike, puni de-aliasing (ili certificiranu kvadraturu) svih produkata i istu krajnju kutiju. U periodičkom pokusu sve kontrakcije moraju koristiti istu konvenciju norme i isti Galerkinov operator; nije dopušteno zamijeniti kontinuirani N njegovim numerički odsječenim oblikom bez prijave razlike. Integrirati zajedno s ψ, ne samo na centralnom presjeku. Zasebno izvijestiti potpisane C_3,C_3^L,C_4 i njihov zbroj; ne zbrajati apsolutne cijene.

Nije nužno spremati T_4 na svim odmacima (to je golem objekt). Dovoljno je na punom polju točno izračunati navedene kontrakcije. Na periodičkoj FFT mreži s m ukupnih čvorova i konstantnim faktorom dovoljno širokog paddinga, standardna realizacija ima O(m log m) rada po presjeku i O(m) radne memorije. To ne govori ništa o asimptotskom rastu s brojem n rekordnih etapa. Za taj rast normalizirati W_M prema istom prethodnom radu, i odvojiti stvarne dovršene parove od pilota.

Na kasnim rekordnim parovima razmatrani e_j rep zahtijeva W_M≥c_*−o(1), c_*=1/2−2/(sqrt(10)π). Analitički bi gornja ograda prosjeka W_M strogo ispod c_* na neograničenom broju disjunktnih prihvatljivih parova opovrgnula taj rep, ali ova identična preuređenja **ne daju** takvu gornju ogradu. Sljedeća meta je zajednička evolucija C_3+C_3^L−C_4, uključujući stvarnu obnovu četveromodalne mase. Ne forsirati univerzalni trenutni negativni predznak.

## 4. CORE audit

Neovisno provjereni predznaci integracije po dijelovima, faktor 1/2, puni Lerayev tlak i razlikovanje integriranih sirovih momenata od periodičkih kumulanata: PASS. Nema tvrdnje o univerzalnoj dekorelaciji ili redukciji na četiri lokalna mjerenja. Ovaj izvod ne ovisi o numeričkoj kampanji niti o pretpostavljenoj budućoj regularnosti. Otvorena ostaje kumulativna gornja ograda. ¾D₃ netaknuto.
