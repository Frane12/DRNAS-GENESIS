# RADIAL-BUDGET05 — potpisani radijalni budžet istezanja i disipacije

15.12.2026. | EGZAKTNO: ponderirana spektralna ograda; UVJETNO: H¹ nastavak; NUMERIČKI: T³ Galerkin pilot. GLOBAL_R3 OPEN. Izvori RADIAL-GATE04, TAIL-POOL09, RAW-REVISION08, SIGNED-GAP63, SIGNED-RICCATI64. Ovo je izvedba u okviru DRNAS-a, ne tvrdnja bibliografske novosti. Integracijski HEAD bcd6d7b056e01f2d152c6cacaecc6457c96275b9.

## 1. Radijalna ograda bez globalnog maksimuma
Za glatko realno solenoidalno neforsirano NS rješenje na fizičkom R³, ν>0, 0≤t<T<∞, u0∈H^s, s>5/2, unitarni Fourier s radijanskim valnim brojem. Fiksiraj m>0, v=P_<m u, w=P_≥m u, S_w=sym∇w, G=||ω||₂²=||∇u||₂². Za r≥m definiraj e_t(r)=r²∫_S² |ŵ(rn,t)|²dΩ i A_t(R)=(√10 π)^(-1) ∫_m^R r²√e_t(r)dr, a A_t(R)=0 za R≤m. A_t je nenegativna, apsolutno kontinuirana i neopadajuća; A_t(∞)<∞ na svakom glatkom presjeku iz H^s i Cauchyja (s>5/2). Kutna Cauchyjeva ograda iz RADIAL-GATE04 daje ||P_<R S_w||∞,F≤A_t(R), uključujući limit R→∞. Iz trokutne nejednakosti:

    (|S_w(x)|_F−A_t(R))_+ ≤ |P_≥R S_w(x)|_F.

Kvadriraj, integriraj po x i po pozitivnoj Stieltjesovoj mjeri dA_t(R). Lijevo je ||S_w||₃³/3 jer A_t(m)=0 i A_t(∞)≥||S_w||∞. Ravni dijelovi A_t ne pridonose; promjena varijable ne traži strogu monotonost. Desno, Tonelli i Plancherel, daju ∫ A_t(|ξ|)|Ŝ_w(ξ)|_F² dξ. Budući da je |Ŝ_w|_F²=|ξ|²|ŵ|²/2, Betchovljev identitet i traceless nejednakost |tr S³|≤|S|_F³/√6 daju

    P(w)=∫ ω_w·S_wω_w ≤ (2/√6)∫ A_t(|ξ|)|ξ|²|ŵ|² dξ.

Nema pretpostavke stalnog predznaka stvarnog istezanja, ni uniformnog maksimuma kF_k. Ograda je geometrijski kapacitet, ne identitet nelinearnog rada. Ako kF_k≤M na svim k≥m, RADIAL-GATE04 daje A_t(R)≤c√M R²/(√10 π); prethodni uvjet apsorpcije je poseban slučaj.

## 2. Potpisani integralni kriterij
Definiraj L(t)=∫_{|ξ|≥m} [(2/√6)A_t(|ξ|)−ν|ξ|²] |ξ|²|û|² dξ. To je gornja ograda neto visokog istezanja, nije stvarni potpisani nelinearni rad RAW08. Iz P(u)=−4/3∫tr S_u³, teleskopiranja kubova i ortogonalnosti niskog/visokog gradijenta slijedi |P(u)−P(w)|≤2||S_v||∞,op G. Puna enstrofijska bilanca zato daje

    G'/2 ≤ 2||S_v||∞,op G − ν||Δv||₂² + L(t).

Niski ||S_v||∞,op omeđen je fiksnim m i početnom energijom, bez pretpostavke budućeg maksimuma. Za bilo koji fiksni G_ref>0 iste fizičke dimenzije kao G,

    log[(G(b)+G_ref)/(G(0)+G_ref)]
      ≤ 4∫_0^b ||S_v||∞,op dt + 2∫_0^b L(t)/(G(t)+G_ref)dt.

Dakle sup_{b<T}∫_0^b L/(G+G_ref)<∞ dovoljan je za uniformni H¹ budžet i standardni nastavak. Kontrolira se gornja primitiva, ne nužno integral apsolutne ili pozitivne vrijednosti; negativni doprinosi ostaju. Ako bi došlo do sloma glatkog rješenja, ta bi primitiva morala biti neomeđena odozgo. Dostatno je L≤0 (ili integrabilan pozitivni dio relativnog viška), ali nije nužno da svaka radijalna stopa bude ispod nule. Dimenzije A=1/t, G=L³/t², L(t)=L³/t³, integral je bezdimenzijski. G_ref nije bezdimenzijska jedinica. Nulta polja i prazni visoki rep daju nulu. U T³ se koristi zasebna diskretna ograda, ne R³ kutna konstanta. Univerzalna ograda primitive nije izvedena; nije zatvoren RAW08 S_K ili FT31-I. Ovo je alternativna dovoljna obveza koja zadržava sav predznak u zbroju prije pozitivnog dijela.

## 3. Diskretna periodička reprodukcija
Na [0,2π]³ s prostornim prosjecima, za x_j=|k|², b_j=Σ_{|k|²=x_j} |k| |ŵ_k|/√2, A_j=Σ_{i≤j} b_i, E_j=Σ_{|k|²=x_j}|k|²|ŵ_k|². Za a∈[A_{j−1},A_j] niski partial sum do j−1 je ograničen s a. Isti layer-cake i Σ b_j Σ_{i≥j}E_i=Σ A_j E_j daju P(w)≤(2/√6)Σ A_j E_j. Usporedba s uniformnom ogradom max_j (2A_j/(√6 ν x_j))·ν||Δw||² (samo aktivni x_j>0). Lokalno izvršeno: 6000 egzaktnih Fraction regresija, 9 kratkih punih dealiased Fourier-Galerkin RK4 evolucija do T=.04, dva različita solenoidalna ulaza (seed 51/52, eksplicitnih devet parova modova), ν=.08/.029/.008; tri uparene konfiguracije 24³ dt=.005/.0025, 32³ dt=.005, 45 uzorkovanih dijagnostika, m=3. Nije slijepi holdout ili intervalna validacija. Maksimalni identitetski/operator defekt 4.2166241996314224e-16, ponderirani cap 81.20999–84.97003% uniformnog (15.03–18.79% uža ograda). 30 negativnih i 15 pozitivnih neto visokih stopa. Kontrola seed51 ν=.029: svih 15 uzoraka max q>1 (1.07560–1.08456) uz L<0 (−.0298233 do −.0292007). N32 dt=.005 integral L/(G+G_ref) −.00151746598, zbroj pozitivnih ljusaka +.00009026622. Pri ν=.008 visokofrekvencijska ograda je pozitivna (N32 primitiva .06212541994): ne tvrditi univerzalno gašenje, niti zaključiti singularnost. Vremenske integracije trapezne; provjere identiteta ne certificiraju prostornu ili vremensku kontinuumsku pogrešku. Prvi lokalni pokušaj zaustavljen pri JSON serijalizaciji NumPy integera; ispravljen eksplicitni int i zaokruživanje FFT cijelih valnih brojeva, ponovljen cijeli završni panel. Lokalni SHA256 koda 4b2994a37f13d4e2cd487387d853dbf9c8e96d0ab05c6ce873bedce141304a58, rezultata 9d0d337d15957e4dfb21b1fcf33f008acd0361c345216bb8350733295d9bc8e1.

## 4. Kontrolna točka
RADIAL-GATE04 originalni CI 49476825291: analitičke kontrole PASS, replay FAIL na SHA-256. Paralelni ispravak s očuvanom provjerom i ispravljenim očekivanim digestom potvrđen u main bcd6d7b056e01f2d152c6cacaecc6457c96275b9; novi run 49485087177 SUCCESS. Ne ponavljati taj arhivski pokus. NS-SAT 49468801264: proof_chain i autonomous_research SUCCESS, AUTO aktivan pri provjeri. Nije novo native SAT/MATH/NHC izvršenje ovim pokusom. Otvoreni PR i relevantni nalazi pregledani ciljano; neovisni potpuni povijesni EXIT, H12, FT31-I i sve arhive nisu ponovno verificirani. Sljedeće testirati signed primitivu na spremljenim NS09/FT31-J putanjama ako imaju dovoljne vremenske čvorove, zatim tražiti apriornu ogradu iz punog nelinearnog prijenosa. Bez ponavljanja skupe evolucije. GLOBAL_R3 OPEN; proof admission false.


## CI audit
[49486149710](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49486149710) SUCCESS, job 152341247943, reported output ZIP SHA256 06ed68f62a8cc29824ac2c9368927aaf183bf150b49f27a20e8a199a75fe0f42. Output not independently downloaded/rehashed in this audit. No change to proof status.
