# FIELD-PHYSICAL-LIMIT01 — fizikalna valjanost i matematička granica (12.12.2026.)

Dokumentacijski dodatak na zahtjev vlasnika. Polazni main 4a223fdf45a7b657b92429840fdc251cf97e2623; nije zamjena sinteze 2.9 ni paralelnog EXIT13 PR #388. Status: egzaktni filtrirani NS identiteti i skaliranje; predloženi fizikalni dijagnostički kriterij u lokalnoj ravnoteži, ne univerzalni teorem. Novi DNS / molekularna dinamika / native Core: NOT_RUN.

## 1. Odvojene razine opisa
Mikroskopski fluid ima molekularne korelacije, relaksacijska vremena, termalne fluktuacije, konačnu stlačivost i termodinamičko stanje. Deterministički nestlačivi NS nema te parametre. Kolmogorovljeva η=(ν³/ε)^(1/4) karakteristična je disipacijska skala, ne strogi cutoff. U plinu je Kn=λ_mfp/ℓ≪1 standardni uvjet kontinuuma; u tekućini se relevantna mikroskopska duljina i vrijeme moraju kalibrirati iz korelacija i relaksacije, ne automatski iz plinskog kriterija Kn=.01.

## 2. Predloženi DRNAS fizikalni pokazatelji
Za lokalnu kocku V=ℓ³, ρ, T, k_B, karakterističnu relativnu komponentu organizirane brzine U_ℓ (ne apsolutnu brzinu laboratorijskog okvira), model lokalne ravnoteže i dovoljno velikog volumena daje približno σ_u²=k_BT/(ρV), σ_ρ²/ρ²=k_BT κ_T/V. Druga formula odnosi se na otvoreni podvolumen velikog ravnotežnog sustava, uz izotermnu stlačivost κ_T i zanemarive korekcije granice. Obje formule su statističke procjene, ne determinističke ograde; na molekularnim volumenima i izvan ravnoteže nisu automatski valjane. U_ℓ i σ_u moraju biti definirani kompatibilnim filtrima i komponentama, s odgovarajućim geometrijskim faktorima. Za razlike dviju ćelija treba uključiti kovarijancu. Vremensko usrednjavanje mijenja šum.

Θ_ℓ=ρℓ³ U_ℓ²/(k_BT) mjeri kvadrat omjera signala i ravnotežne jedne komponente šuma; E_org≈ρℓ³U_ℓ²/2. Za relativni RMS šum δ_u, Θ≥δ_u^-2, odnosno ℓ≥(k_BT/(ρ δ_u² U_ℓ²))^(1/3) implicitno. Za relativni RMS gustoće δ_ρ, ℓ≥(k_BT κ_T/δ_ρ²)^(1/3). U lokalno glatkoj aproksimaciji U_ℓ≈Sℓ, ℓ_th≈(k_BT/(ρ S² δ_u²))^(1/5), S je odgovarajuća stopa deformacije [s^-1]. To nije univerzalni minimum vrtloga. Dodatno tražiti ℓ≫ℓ_micro, τ_macro≫τ_micro, mali Mach i dovoljno malu promjenu termodinamičkog stanja. Θ, Kn, Mach i vremenski omjer su bezdimenzijski.

Primjer (ilustrativni SI parametri, ne DRNAS bezdimenzijske DNS jedinice): voda T=293.15 K, ρ=998.2 kg/m³, κ_T=4.60e-10 Pa^-1, ν≈1e-6 m²/s; k_B=1.380649e-23 J/K. σ_u za ℓ=10µm,1µm,100nm,10nm,1nm: 6.36763e-5, .00201362, .0636763, 2.01362, 63.6763 m/s. Posljednja vrijednost samo ekstrapolacija. δ_ρ=.01 daje 2.65039 nm (procjena, blizu molekularnog režima); U=.1m/s, δ_u=.1 daje .343546 µm. Za ε=1 W/kg i pretpostavljeni S=sqrt(ε/ν)=1000 s^-1: η=31.6228 µm, ℓ_th pri δ_u=1 iznosi 1.32310 µm, pri δ_u=.1 iznosi 3.32347 µm. S nije točkasta univerzalna vrijednost; primjer ne kalibrira stvarni turbulentni fluid.

## 3. Egzaktni matematički most
Neka G_ℓ(x)=ℓ^-3 G(x/ℓ) bude glatki normirani filtar, u_ℓ=G_ℓ*u. Za glatko nestlačivo NS definirati τ_ℓ=G_ℓ*(u⊗u)−u_ℓ⊗u_ℓ. Egzaktno ∂_t u_ℓ+(u_ℓ·∇)u_ℓ=−∇p_ℓ+νΔu_ℓ−∇·τ_ℓ (p kinematički). Lokalna energija e_ℓ=ρ|u_ℓ|²/2 zadovoljava ∂_t e_ℓ+∇·[(e_ℓ+ρp_ℓ)u_ℓ+ρτ_ℓ u_ℓ−ν∇e_ℓ]=−ρν|∇u_ℓ|²−Π_ℓ, Π_ℓ=−ρτ_ℓ:∇u_ℓ [W/m³]. Π_ℓ je potpisan, ne pretpostaviti pozitivnost; prostorna filtracija nije fizička eliminacija podskala. Veza s konvolucijskim kapacitetom: Fourierov produkt i filtrirani stres isti su NS prijenos u različitim reprezentacijama, ne poistovjetiti spektralnu ćeliju s materijalnim paketom.

Za E=ρ||u||₂²/2, Cauchy–Schwarz daje ||∇u_ℓ||∞≤||∇G||₂ ℓ^-5/2 sqrt(2E/ρ) (norma Frobenius za gradijent). Konačna za svaki fiksni ℓ>0, ali divergira u ℓ→0. Spektralni projektor na |k|≤K daje ||curl u_{≤K}||₂²≤2K²E/ρ; fizički cutoff ne dokazuje uniformni K→∞.

Negativna kontrola: NS skaliranje u_a(x,t)=a u(ax,a²t), p_a=a²p(ax,a²t), ν fiksno. E_a(0)=a^-1 E(0); ||ω_a(0)||∞=a²||ω(0)||∞. Glatko nenulto početno polje daje proizvoljno velike početne gradijente uz proizvoljno malu ukupnu energiju. To nije singularna putanja, nego dokaz da sama energija ne daje univerzalnu točkastu ogradu. Matematički cilj ostaje neovisan o molekularnim parametrima, npr. dokaz uniformne kritične norme ili drugog strogog nastavnog kriterija. R³ UNKNOWN.

## 4. Daljnja validacija
Na arhivskim 3DNS mjeriti U_ℓ, S_ℓ, Π_ℓ i lokalne disipacije kroz filtre na više skala, provjeriti bilancu i konvergenciju. Za fizikalnu interpretaciju nužni su SI normalizacija (duljina/brzina/vrijeme), vrsta fluida, T, ρ, κ_T, zvučna brzina i mikroskopska relaksacija; bez njih se ne izračunava fizička granica postojećeg DNS-a. Usporediti sa fluktuirajućom hidrodinamikom i molekularnim podacima, ne tvrditi da čista DNS provjerava mikrofiziku. Kriteriji tolerancije .01 i .1 odabrani samo ilustrativno. Nije pokrenut novi solver niti promijenjen raspored.

## Izvori
- Clay Mathematics Institute, Navier–Stokes problem: https://www.claymath.org/millennium/navier-stokes-equation/
- JFM 939 A12 (2022), Thermal fluctuations in the dissipation range of homogeneous isotropic turbulence, DOI 10.1017/jfm.2022.188: https://doi.org/10.1017/jfm.2022.188
- Bridging fluctuating hydrodynamics and molecular dynamics simulations of fluids, JCP 130 134111 (2009): https://pubs.aip.org/aip/jcp/article-abstract/130/13/134111/923588/Bridging-fluctuating-hydrodynamics-and-molecular
- Molecular-Scale Liquid Density Fluctuations and Cavity Thermodynamics (2024): https://www.mdpi.com/1099-4300/26/8/620
- ITS-90 Density of Water Formulation for Volumetric Standards Calibration: https://pmc.ncbi.nlm.nih.gov/articles/PMC4909168/
- Knudsen minimum disappearance in molecular-confined flows: https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/knudsen-minimum-disappearance-in-molecularconfined-flows/C8E5A09BE2D1075135DBD6C9B67B8BB0

Ovo nije nova fundamentalna termodinamička teorija; DRNAS doprinos ovdje je razdvajanje režima, definicija dijagnostičkog ugovora i povezivanje s filtriranom NS bilancom. Neovisna recenzija i empirijska kalibracija otvorene.