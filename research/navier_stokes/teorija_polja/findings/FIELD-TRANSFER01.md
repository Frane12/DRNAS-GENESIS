# FIELD-TRANSFER01 · Faza, gustoća prijenosa i smjer smicanja

13. prosinca 2026. · [Pokretanje u DRNAS-u](../transfer/README.md) · [Izvori i SHA-256](../evidence/FIELD-TRANSFER01/manifest.json) · [Registar tvrdnji](../evidence/FIELD-TRANSFER01/relations.json)

U dva para početnih polja promjena predznaka jedne komponente čuva energiju i viskozni gubitak u svakoj točki, energiju svakog moda i početnu gustoću prijenosa. U vremenu 0,12 predznak međuskalnog prijenosa suprotan je u članovima svakog para. Za tu obitelj smjer bilježi prostorni prosjek umnoška gradijenata.

## Pet povezanih istraživanja

| Oznaka i rad | Što se provjerava | Podaci, izvori i provjera |
|---|---|---|
| FT01-A · [Faza](../evidence/FIELD-TRANSFER01/DRNAS_Faza_i_prijenos_energije.pdf) | Ponderirani integral I za postupni filtar. Pet kalibracijskih faza po pozadini. P5 daje 338/344 točna predznaka. Empirijski prag izostavlja 67 odluka. | [700 integracija i kontrola](../evidence/FIELD-TRANSFER01/DRNAS_Faza_kod_i_podaci.zip) |
| FT01-B · [Gustoća](../evidence/FIELD-TRANSFER01/DRNAS_Gustoca_prijenosa.pdf) | Antisimetrična gustoća i oštri tok. Za zadanu obitelj jedan prostorni moment određuje koeficijente do petog reda. Kod njegovih nula ostaje 19/24 točnih predznaka. | [Provjera i koeficijenti](../evidence/FIELD-TRANSFER01/DRNAS_Gustoca_provjera.zip) |
| FT01-C · [Obrat neto snage](../evidence/FIELD-TRANSFER01/DRNAS_Obrat_neto_snage.pdf) | Ograde dvaju minimuma za jedan periodički podatak do 0,048. Na drugih 48 polja T5 prepoznaje 91 događaj i 5 izostanaka do 0,16. Najveća pogreška u vremenu je 0,00481 zaokruženo prema gore. | [69 integracija i racionalne provjere](../evidence/FIELD-TRANSFER01/DRNAS_Obrat_provjera.zip) |
| FT01-D · [Faza i simetrija](../evidence/FIELD-TRANSFER01/DRNAS_Faza_i_simetrija.pdf) | Dvije faze s istim početnim derivacijama energije do sedmog reda daju suprotne neto snage pri 0,12. Interpolacija po C₈ traži dvije referentne putanje. | [44 integracije i protuprimjer](../evidence/FIELD-TRANSFER01/DRNAS_Faza_i_simetrija_provjera.zip) |
| FT01-E · [Smjer smicanja](../evidence/FIELD-TRANSFER01/DRNAS_Smjer_smicanja.pdf) | Prostorni moment M i razvoj po amplitudi ε. Od osam izazova uz prag red 4 pogađa četiri. Red 6 pogađa četiri naknadno te četiri na novim ulazima. | [82 integracije i hijerarhija odziva](../evidence/FIELD-TRANSFER01/DRNAS_Smjer_smicanja_provjera.zip) |

Brojevi uključuju ponavljanja i provjere mreže. Vremenski uzorci na istoj putanji međusobno su povezani. Zasebni protokoli A–E imaju različite ciljeve i ne daju zajednički postotak uspjeha.

## Što povezuje pokuse

Koristimo prostorni prosjek na periodičkoj kocki stranice 2π, bez vanjske sile, uz nestlačivost i bezdimenzijske varijable. U A je ν = 1, a u pokusima B–E ν = 0,01. Za oštri rez K neka je h dio brzine na |k| ≥ K, ℓ = u − h, Hₖ = ⟨|h|²⟩/2 i S(ℓ) simetrični dio gradijenta. Množenje projekcije jednadžbe s h i parcijalna integracija daju

- Πₖ = ⟨h, N(ℓ)⟩ − ⟨h, S(ℓ)h⟩ za N(v) = −𝓟[(v·∇)v].
- Dₖ = ν⟨|∇h|²⟩ i Hₖ′ = Πₖ − Dₖ. Za pojas [4,8) oduzimaju se neto snage dvaju rezova.
- U A je I integral rada s eksponencijalnom težinom i postupnim filtrom. U B je Π₄ trenutačni nelinearni rad. U C–E kriterij rasta je Π₄ > D₄.

U C polinomni rezidual i usporedba s punim periodičkim sustavom daju intervale [0,04717240, 0,04717910] za minimum H₄ te [0,04718493, 0,04719157] za minimum H₄ − H₈. To je računalno potpomognut lokalni izvod otvoren daljnjoj provjeri. U D se opovrgava univerzalna predikcija samo iz početne gustoće i bilo kojeg unaprijed ograničenog broja početnih derivacija H₄. Raniji rezultat 96/96 iz C ostaje opis njegova uzorka.

## Izbor harmonika u E

Za polje iz [ulaznog protokola](../transfer/README.md), w = u₀,₃, r = 4 − n i Čebiševljev Tᵣ definiramo Gᵣ = ⟨∂ᵧ[18 Tᵣ(ℓ₁/18)] ∂ₓw ∂ᵧw⟩. Ortogonalnost sinusa izdvaja razliku valnih brojeva. Vrijedi M = 2Gᵣ/[243(16 − n²)] = σ sin δ. Za n = 1 nestaje G₁, a G₃ vraća informaciju o smjeru. Simetrije unutar ove obitelji dopuštaju reprezentanta σ = 1, δ = arcsin M uz ostale poznate parametre.

Prognoza računa F = f₀ + ε² f₂ + ε⁴ f₄ + ε⁶ f₆ približno, gdje je F = H₄′. Pomak faze Z za π čuva energiju i mijenja predznak ε. Stoga u razvoju ostaju parni redovi. U redu p do ukupnog reda P zadržavamo |j| ≤ min(p,P−p), j ≡ p mod 2. Koeficijenti se računaju na mreži u X i Y uz diskretne harmonike po Z. Vremenska integracija je RK4.

Na 16 dodatnih polja, uz 129 zajedničkih trenutaka do 0,16, najveće apsolutne pogreške redova 0, 2, 4, 6 redom su približno 9,95, 0,0816, 0,000282 i 8,19 × 10⁻⁷. Red 6 ovdje je ispitan naknadno. Na osam zasebnih graničnih ulaza najveća razlika dviju 3D mreža pri t = 0,12 iznosi manje od 1,53 × 10⁻⁸. Obje su mreže dale iste predznake. Promjena mreže i koraka zajedno ne razdvaja njihove pogreške.

## Granice i nastavak

[MINIMAL07](CORE-MINIMAL07-FINAL-AUDIT.md) prati visokofrekvencijsku enstrofiju i samorastezanje HHH. [MINIMAL08](CORE-MINIMAL08-ENERGY-CLOCK.md) koristi težinu γ₊⁴ i uvjetnu ogradu. M je ovdje početni moment konkretne obitelji brzina. Ne zamjenjuje γ, a opaženi neto rad ne daje uniformnu kontrolu enstrofije.

Zasebna provjera treba zamrznuti ulaze i tolerancije, uključiti dodatni visoki val neovisne faze, odvojiti promjene mreže od koraka i ocijeniti izostavljene redove. Univerzalna tvrdnja o predznaku pada čim dva polja s istim predloženim opisom daju suprotne predznake izvan numeričke nesigurnosti.

Izvedeno lokalno iz spremljenih izvora i podataka uz provjeru integriteta. Native CORE i neovisni NHC imaju status NOT_RUN. Istraživački status je RESEARCH_ONLY, a globalna regularnost na ℝ³ ostaje UNKNOWN. Glavno javno izdanje 3.0, povijesna inventura 2.0 i dokazna memorija ostaju sačuvani. Oznake izdanja u izvornim prilozima pripadaju njihovim radnim verzijama.
