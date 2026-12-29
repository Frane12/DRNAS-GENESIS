# DRNAS – kontrola potpisanog rada s tri puna presjeka

29. 12. 2026. Dodatna jeftina neovisna kontrola [MIDDLE_BAND_CORRELATION_BRIDGE](MIDDLE_BAND_CORRELATION_BRIDGE.md), ne zamjena za punu dinamiku. ¾D₃ netaknuto.

Na istom normaliziranom paru [-D,H] i istoj fiksnoj projekciji M neka a=Mv(−D), x=Mv(0), b=Mv(H). Definiramo

    J = Re⟨x,(x−a)/D − (b−x)/H⟩,
    q = (||x−a||₂²/D + ||b−x||₂²/H)/2 ≥0.

Iz ranijeg egzaktno potpisanog zakona [MIDDLE_BAND_KINETIC_MEMORY](MIDDLE_BAND_KINETIC_MEMORY.md) §5:

    W_M = z̄_{M,+}−z̄_{M,−}
        + 1/2[(||x||²−||a||²)/D − (||b||²−||x||²)/H]
        + ∫ψ||Mr||².

Polarizacijom to postaje

    W_M = J − q + z̄_{M,+}−z̄_{M,−} + ∫ψ||Mr||².

Ako postoje neovisno certificirane ograde z_M≤z_max kroz cijeli par i ∫||Mr||²≤E_M onda

    J−q−z_max ≤ W_M ≤ J−q+z_max+E_M.

Ne treba gusta kvadratura četveromodalne kontrakcije da bi se izračunala ova dodatna kontrola. Ali tri proizvoljna uzorkovana presjeka ne daju sama z_max ili E_M. Za spore parove iz ranijeg rada D/H je ograničen s obje strane, z_max≤49λ, E_M≤δ i ||Mv(σ)−x||=O(sqrt(Hδ)). Stoga q=O(δ) i W_M=J+O(λ+δ). Vodeći prag iz potpisanog zakona može se sačuvati uz ovako certificiranu marginu; q se ne smije odbaciti kada se traži egzaktna numerička bilanca.

## Intervalna kontrola polja

Neka â,x̂,b̂ budu aproksimacije uz L² radijuse ε_-,ε₀,ε_+ (isti projektor M koji je kontrakcija). Za fiksne točne D,H:

    ŷ=(x̂−â)/D−(b̂−x̂)/H,
    ε_y=(ε₀+ε_-)/D+(ε₀+ε_+)/H,
    |J−Re⟨x̂,ŷ⟩|≤ε₀||ŷ||+(||x̂||+ε₀)ε_y.

Za q uzmi L² intervale za svaku razliku:

    (||x̂−â||−ε₀−ε_-)_+ ≤ ||x−a|| ≤ ||x̂−â||+ε₀+ε_-,

i analogno b−x. Kvadrirati donje/gornje i dijeliti s 2D i 2H. Ako su J∈[J_L,J_U] i q∈[q_L,q_U], onda

    W_M ∈ [J_L−q_U−z_max, J_U−q_L+z_max+E_M].

Za intervalne event-times treba dodatno ograditi pozitivne D,H i pogrešku vremenske lokacije polja. Zaokruživanje skalarnih produkata i normi treba biti zasebno ograde. Nije dopušteno pretpostaviti da je razlika velikih normi numerički stabilna samo zato što je identitet egzaktan.

## NEMESIS/CAPTURE protokol

1. Koristi samo pravi dovršeni rekordni par; označi nesiguran hit kao UNKNOWN. Čuvaj 3 puna polja i isti fizikalni rez, iste Parsevalove težine, jedinice, početno polje i otisak artefakta (SHA-256).
2. Izračunaj J,q i certificirane granice z_max,E_M. Ako potonje nisu dostupne, prijavi samo necertificirani J,q.
3. Na istom paru računaj i raniji direktni potpisani rad te korelacijsku kontrakciju C₃+C₃ᴸ−C₄; usporedi njihov interval s gornjim bracketom, ako sve imaju iste operatore i domenu.
4. Odvojeno evidentiraj Galerkinov/PDE prostorni defekt, vremensku kvadraturu i aritmetiku. Periodički/Galerkinov PASS nije automatski ℝ³ certifikat.
5. Ova provjera nije lokalni tetraedar, ne dokazuje zatvaranje hijerarhije i ne tvrdi da je W_M≤c_* univerzalno.

CORE je neovisno provjerio identitet, predznak negativnog q i njegov faktor 1/2. Na novoj putanji nije proveden ovaj test; potrebna je stvarna prihvatljiva dvorekordna etapa i certificirane granice. Globalna regularnost OTVORENA.
