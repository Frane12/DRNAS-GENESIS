# DRNAS – dvije globalne ograde razmjene na fiksnoj skali

29.12.2026. **Egzaktne posljedice pune neforsirane dinamike na glatkim prefiksima R³. Ne dokazuju globalnu regularnost.** Nema dodatne rezerve.

U=||u||₂²,Z=||∇u||₂²,L=−Δ,N=−Π((u·∇)u). Energetska bilanca daje U(t)≤U₀ i ν∫₀ᵀ Z≤U₀/2 na svakom regularnom prefiksu, bez pretpostavke postojanja nakon T.

## 1. Svi disjunktni frekvencijski sektori istodobno

Neka su B disjunktne Fourierove skupine, simetrične pod k→−k, s konačnim gornjim radijusom K_B>0, u_B=P_Bu i F_B=Re⟨u_B,N⟩. P_B i Leray komutiraju, u_B je solenoidalan. Iz stvarnog advektivnog produkta, Höldera i Soboleva:
    
    |F_B| ≤ ||u_B||₃ ||u||₆ ||∇u||₂
          ≤ C K_B^(1/2) ||u_B||₂ Z.

Bernstein slijedi iz Fourierova Cauchy-Schwarza u kugli i interpolacije L²/L∞. Ortogonalnost svih disjunktnih B, zatim ℓ² Minkowski:
    
    ∫ (Σ_B K_B^(-1)|F_B|²)^(1/2) dt ≤ C U₀^(3/2)/(2ν)
    Σ_B K_B^(-1) (∫|F_B|dt)² ≤ C² U₀³/(4ν²).

Za beskonačnu obitelj primijeni na konačne podobitelji pa monotonu konvergenciju. To je globalna apsolutna sposobnost prijenosa, ali ponder slabi prema visokim frekvencijama. Ne pribrajati je kao novu fizičku disipaciju.

Za E_B=||u_B||₂²/2, E'_B=F_B−D_B s D_B=ν||∇u_B||₂²≥0. Stoga Var(E_B)≤∫|F_B|+∫D_B≤C K_B^(1/2)U₀^(3/2)/(2ν)+U₀/2. Broj međusobno disjunktnih potpunih uzlaznih prijelaza E_B od a do a+ε nije veći od ∫(F_B)_+/ε. Nema ograde broja proizvoljno sitnih oscilacija. Ako globalno glatko rješenje postoji i B je udaljen od nulte frekvencije, E_B je integrabilan kroz cijelo vrijeme i ima limes zbog BV, pa E_B→0. Ovo ne dokazuje da globalna glatka putanja postoji.

## 2. Prostorni analog s punim tlakom

Za fiksni glatki lokalni maski 0≤χ≤1, χ kompaktnog nosača, normalizirani tlak p=R_iR_j(u_i u_j) i lokalnu kinetičku energiju Eχ=∫χ|u|²/2 vrijedi:
    
    Eχ' = ∫(½|u|²+p) u·∇χ + (ν/2)∫|u|² Δχ − ν∫χ|∇u|².

Na glatkom R³ prefiksu, normu tlaka ||p||₃≤C||u||₆² daje boundedness Rieszovih transformacija. Hölder eksponenti 2,3,6 i Sobolev daju apsolutno ograničenje cijelog transportno-tlačnog člana C||∇χ||₆ sqrt(U₀)Z. Viskozni rubni član ograđen je Cν||Δχ||_(3/2) Z. Integracijom iz iste energije:

    Var(Eχ) ≤ U₀/2 + C U₀ ||Δχ||_(3/2) + C U₀^(3/2)||∇χ||₆/ν.

Za χ_r(x)=χ((x−x₀)/r), ||∇χ_r||₆=r^(−1/2)||∇χ||₆, ||Δχ_r||_(3/2)=||Δχ||_(3/2). Dakle globalna apsolutna varijacija lokalne energije uniformna je u vremenu i središtu na fiksnom r, ali gornja cijena raste kao r^(−1/2). To je točno odgovarajući eksponent frekvencijske ograde K^(1/2) pri K~1/r. Nije dopušteno zbrajati preklopljene prostorne maske kao neovisne rezerve. Ove dvije ograde nisu dodatna disipacijska sredstva.

## 3. Numerička ilustracija

Na dvije prethodno reproducirane FP64 Galerkin putanje shift_feedback (shear64 do 4, TG48 do 12), trapezno iz disjunktnih ljuski [0,2),[2,4),... zbrojeni su potpisani F prije uzimanja pozitivnog ili negativnog dijela. Tablica u results_public.json sadrži ∫|F_B|, ∫F_B+ i ∫F_B− (negativni dio kao pozitivna veličina), bez dvostrukog zbrajanja. Najveći defekt trenutne neutralnosti 1.55e−16 i 7.87e−18. Broj 2ν(Σ A_B²/K_B)^(1/2)/U₀^(3/2) iznosi .00134249 i .01563832; to je dijagnostika na torusu s prostornim sredinama, ne tvrdnja da je konstanta R³ ograde jednaka 1. Nema nove DNS integracije; strogi H² FAIL tih putanja ostaje.

Prva otvorena karika: kontrolirati zajedničku povijest regeneracije kad K→∞ odnosno r→0. Ovdje ograda ne raste s T, ali nije uniformna u skali.
