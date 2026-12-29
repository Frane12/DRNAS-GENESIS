# DRNAS — povratni trzaj u zajedničkom potpisanom radu

Polazište: [CORE (1)](CORE.md), [BALANCE (17)](BALANCE.md), [INCREMENTS (18)–(20)](INCREMENTS.md). Puni neforsirani 3DNS na R³, ν>0. Svi identiteti vrijede na glatkom prefiksu s potrebnim integrabilnim derivacijama. Ovo je egzaktna povratna dinamika, ne dokazana stabilnost. Nema novog budžeta niti trošenja 3/4 D3.

## 1. Isti fluid, isti izvor i njegov povrat

Koristimo pozitivni operator L=-Δ, N=-P G, G=(u·∇)u, P Lerayeva projekcija. Označimo v=u_t i J=u_tt (Eulerov vremenski trzaj, ne materijalna derivacija, i ne skalarna stopa j iz CORE).

u_t+νLu=N, v_t+νLv=DN(u)[v], J_t+νLJ=DN(u)[J]+D²N(u)[v,v],

gdje je DN(u)[v]=-P[(v·∇)u+(u·∇)v], D²N(u)[v,v]=-2P[(v·∇)v]. U v-testu tlak nestaje samo zbog solenoidalnosti:

(1/2)(||v||₂²)' + ν||∇v||₂² = -∫ vᵀ S v.

Deformacijska kontrakcija nema univerzalni predznak. Ova jednakost nije nova raspoloživa disipacijska rezerva.

## 2. Egzaktan prijenos u stvarni materijalni ostatak

Uz iste pozitivne b i stvarni pomični prag F iz CORE, g=|G|, e=G/g, l=log_+((g+b)/(F+b)), φ=e l (nula izvan g>F). Neka je

A_F(t)=∫G_t·φ, V_F=P[(∇φ+(∇φ)ᵀ)u].

Iz pune NS jednadžbe, bez izostavljanja tlaka:

G_t=-J-νLv-∇p_t,  -Δ p_t=∂_i∂_j(v_i u_j+u_i v_j),

A_F=-⟨J+νLv+∇p_t,φ⟩=-⟨v,V_F⟩=q_F-D_{r,F}-D_{a,F}.

Posljednji identitet slijedi iz pune materijalne bilance G i činjenice da se prostorni transport integrira u nulu. Iz drugog izraza slijedi da to nije novi, dodatni samostalni aktuator: već pripada NB1/NB2 i (17). Za svaki isti rez T:

Γ(T)=∫₀ᵀ w[A_F+d_F-v_F-∫m]dt,

sa svim rubnim i memorijskim članovima kako ih (1) već uključuje. Jerk se ne pribraja ponovno Γ.

## 3. Vremenski negativni kvadrat iz stvarnog trzaja

Derivirajmo *istu* kontrakciju A_F. Na g>F vrijedi

φ_t=e[ g_t/(g+b)-F'/(F+b) ] + l e_t,

a izvan aktivnog skupa derivacija je nula gotovo svuda. Kontinuitet na g=F uklanja površinsku delta mjeru u ovoj prvoj derivaciji. Pozitivan F uklanja nulu g od aktivnog skupa. Definiramo

Q_time=∫_{g>F}[g_t²/(g+b)+g l |e_t|²] ≥ 0,

M_time=F'/(F+b) ∫_{g>F} g_t.

To je Hessian radijalnog entropijskog testa u stvarnom smjeru G_t: radijalna svojstvena vrijednost 1/(g+b), a tangencijalna l/g. Egzaktno G_tt=DG(u)[J]+2(v·∇)v, pa

**A_F'=-⟨J,V_F⟩+2⟨(v·∇)v,φ⟩+Q_time-M_time.**    (JF1)

Vrijedi gotovo svuda i pri promjeni rekordne grane F. Ne diferenciramo F' po drugi put; nema pretpostavke konačnog broja prijelaza.

S W_0(t)=∫₀ᵗ w(s)ds, integracija do istog reza, bez resetiranja, daje

**∫₀ᵀ w A_F = W_0(T)A_F(T)+∫₀ᵀ W_0[⟨J,V_F⟩-2⟨(v·∇)v,φ⟩-Q_time+M_time]dt.**    (JF2)

Ovdje je negativan vremenski kvadrat stvaran, ali ga prati terminalna stopa. Predznak se ne smije birati mijenjanjem reza: alternativna unaprijed integrirana formula s Λ_T(s)=∫ₛᵀ w(t)dt daje Λ_T(0) A_F(0)+∫Λ_T A_F', dakle **pozitivan** Q_time i drukčiji rub. Obje formule su identiteti, ne dvije cijene koje se mogu spojiti.

Tražimo zajedničku jednostranu ogradu JF2 zajedno s ∫w(d_F-v_F-∫m), ne zasebnu dominaciju Q_time. Terminal W_0(T)A_F(T), potpisana konvekcija ubrzanja i migracija F ostaju neograđeni na potrebnom log-log redu. JF1 i JF2 ne zatvaraju sami Γ. Nema postuliranog predznaka trzaja.

## 4. Isti povrat u toplinskom radu W

Za fiksan terminal t iz (18) definirajmo za 0≤s≤t:

H=exp[-ν(t-s)L], Y=LHu(s), B=LH N(s), C=LH(N_t+νLN)(s).

Tada Y_s=B, B_s=C, Q(s,t)=⟨B,Y⟩. Egzaktno:

**∂_s Q=||B||₂²+⟨C,Y⟩.**    (JF3)

Toplinski prilagođena povratna sila je

N_t+νLN=J+νLv+νLN
=-P div[N⊗u+u⊗N-2ν∑_i ∂_i u⊗∂_i u].

Posljednji izraz je Leibnizovo pravilo za istu jednadžbu (∂_t−νΔ)(u⊗u), s punim Lerayem. Ne uvodi vanjski izvor. Integracija daje

∫₀ᵗ Q(s,t)ds = t Q(0,t)+∫₀ᵗ(t-s)[||B||₂²+⟨C,Y⟩]ds.

Za agregirani rekordni rad iz (19), na jednom rezu T, stavimo pozitivni samoadjungirani Fourierov operator

K_T(s)=2ν⁶∫_{(s,T]∩ℛ} [(t-s)/Z(t)³] L² exp[-2ν(t-s)L] dℓ(t).

Tada Fubini na glatkom prefiksu daje

**W(T)=W_in(T)+∫₀ᵀ [⟨N,K_T N⟩+⟨N_t+νLN,K_T u⟩]ds.**    (JF4)

W_in=2ν⁶∫_{[0,T]∩ℛ} t Q(0,t) Z(t)^(-3) dℓ(t). Za glatke početne podatke s N(0) u L² i L²u(0) u L², |Q(0,t)|≤||N(0)||₂||L²u(0)||₂ i ∫Z^-3 dℓ≤1/(3Z₀³); stoga W_in ima podatkovno ovisnu ogradu na konačnom horizontu. Za slabije podatke treba zasebno sačuvati početni odrezak i rub, ne proglasiti ga nulom.

JF4 točno sadrži pozitivni kvadrat novog donora i njegov *potpisani* toplinsko povratni član. Budući rez samo određuje adjungirane težine; nijedan budući podatak ne ulazi u samu jednadžbu. Tražena sublinearna ograda W/ν²=o(J_record) duž neograničenog podniza, ili O(log(1+J_record)), bila bi dovoljna za isključenje odgovarajućeg režima obilnih brzih etapa; (19) već daje nužnu donju cijenu. Iz JF4 se ne dobiva bez neovisne kontrole zajedničke kontrakcije. Razdvajanje apsolutnim vrijednostima gubi upravo kompenzaciju koju tražimo.

## 5. Status i cilj sljedeće provjere

- DOKAZANO: JF1–JF4 kao identiteti na glatkom prefiksu; vremenski kvadrat i pozitivni Duhamelov Gramov kvadrat imaju navedene predznake.
- OTVORENO: podatkovno ovisna kumulativna kompenzacija u JF2 i JF4 na stvarnoj povijesti jednog fluida do maksimalnog vremena glatkoće. Ni jedno nije samo po sebi neovisna nova ograda.
- NUMERIKA: nije pokrenut novi DNS; ovo nije potvrda znaka na stvarnim ekstremnim poljima. Za idući test računati G_t=DG(u)[v] i J iz diferencirane pune NS, provjeriti p_t, Q_time, M_time, oba ruba JF2 te JF3 na istom prihvaćenom prefiksu i u istim Fourierovim jedinicama. Ne postavljati ciljnu kompenzaciju kao ulaz u solver.
- Usporediti izračun s originalnim q_F-D_r-D_a i W. Ne knjižiti dva puta taj isti rad. Globalna regularnost otvorena.
