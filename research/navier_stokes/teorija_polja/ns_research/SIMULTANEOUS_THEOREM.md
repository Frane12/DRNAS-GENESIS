# Zajednički račun pozitivnoga tenzorskog odziva na ℝ³

Nastavak [§7 izvoda 0eaba015](../sustavi_4_0/systems_adversarial/JOJO_SIMULTANEOUS_3DNS_LEDGER.md). Ovdje su dokazane ograde na svakom glatkom prefiksu i uvjetna isključenja obnova. **Globalna regularnost svih podataka ostaje OPEN.** ¾D₃ ostaje netaknuto.

## Pretpostavke i puni spektar

Neka je u realno solenoidalno rješenje neforsirane 3DNS na ℝ³ s ν>0 na [0,T], dovoljno regularno za donje identitete, primjerice glatko u vremenu s vrijednostima u H⁴, s običnom jednakošću energije. Koristimo E = ‖u‖₂²/2, Z = ‖ω‖₂²/2 = ‖∇u‖₂²/2 i E′ = −2νZ. Neka su Bₘ fiksni mjerljivi, disjunktni do nul-skupova, s unijom cijelog spektra do nul-skupa i 0 < ∫_{Bₘ}|ξ|² dξ < ∞. Beskonačni završni pojas podijelimo u prebrojivo mnogo takvih komada. Pₘ je Fourierov množitelj indikatorom Bₘ. Normalizacija Fourierove transformacije je unitarna. Za nesimetrične skupove u svim vanjskim produktima uzimamo realni dio s kompleksnom konjugacijom drugog faktora. Simetrični skupovi daju realna polja.

    cₘ² = (2π)⁻³ ∫_{Bₘ}|ξ|² dξ
    ωₘ = Pₘ ω,   Gₘ = (1/2) Re ∫ ωₘ ⊗ ω̄ₘ,   tr Gₘ = Zₘ
    F = u × ω,   fₘ = curl Pₘ F
    Nₘ = sym Re ∫ fₘ ⊗ ω̄ₘ
    Lₘ = Re ∑ⱼ ∫ ∂ⱼωₘ ⊗ ∂ⱼω̄ₘ .

Na cijelom rješenju vrijedi **Gₘ′ = Nₘ − ν Lₘ** i Lₘ je pozitivno semidefinitan. Ovo slijedi iz vrtložnosti jednadžbe s punim tlakom. Tlak izlazi pod curl, svi načini međudjelovanja ostaju u F. Za sferu radijusa K izravna integracija daje c² = K⁵/(10π²).

## Dokaz za sve smjerove istodobno

Označimo nuklearnu normu s ‖·‖₁, a spektralni pozitivni dio s X₊. Za bilo koju realnu simetričnu matricu B operatorske norme najviše jedan, neovisnu o prostoru, samoadjungiranost curl i Pₘ te Pₘ Bωₘ = Bωₘ daju

    |tr(B Nₘ)| = |Re ⟨curl(Bωₘ), F⟩| ≤ ‖curl(Bωₘ)‖∞ ‖F‖_{L¹}
    ‖curl(Bωₘ)‖∞ ≤ (2π)^{-3/2} ∫_{Bₘ}|ξ| |ω̂ₘ| ≤ cₘ √(2Zₘ).

Ovdje je |ξ × Bv| ≤ |ξ| |v|, uključujući kompleksni v po realnom i imaginarnom dijelu. Cauchy–Schwarz daje ‖F‖_{L¹} ≤ 2√(EZ). Ista konstanta može se dobiti iz advektivnog oblika jer razlika do gradijenta nema curl. Za simetričnu X vrijedi sup_{‖B‖op≤1} tr(BX) = ‖X‖₁ i sup_{0≤B≤I} tr(BX) = tr X₊. U vlastitoj bazi svaka dijagonalna težina pripada odgovarajućem intervalu. Ekstrem postiže potpis odnosno indikator pozitivnih svojstvenih vrijednosti. Stoga

    0 ≤ tr (Gₘ′)₊ ≤ tr (Nₘ)₊ ≤ ‖Nₘ‖₁ ≤ 2 cₘ √(2E Z Zₘ).      (1)

Nismo pretpostavili operatorsku monotonost preslikavanja X ↦ X₊. Iz (1) slijedi i skalarna ograda za |tr Nₘ|, tj. |Πₘ| iz §7. Zbroj kvadrata po svim m koristi Parseval samo jednom. Integralna nejednakost trokuta u ℓ² i energijska jednakost daju

    ‖ (∫₀ᵀ ‖Nₘ‖₁ dt / cₘ)ₘ ‖₂ ≤ ∫₀ᵀ 2√(2E) Z dt
       = 2√2 [ E(0)^{3/2} − E(T)^{3/2} ] / (3ν) = B(T).     (2)

Prvo vrijedi za svaku konačnu podfamiliju s desnom stranom iz cijelog u. Monotona konvergencija daje (2) za prebrojiv pokrov, uključujući sve numerički neobrađene frekvencije. Gornja ograda je uniformna kad T raste do kraja maksimalnoga glatkog prefiksa, bez pretpostavke glatkoće na samom završetku.

Za bilo koji jedinični smjer e doprinos eᵀGₘ′e ograničen je s tr (Gₘ′)₊. U ortonormiranoj bazi zbroj pozitivnih dijagonalnih doprinosa ima istu ogradu jer projekcija na izabrane osi leži između 0 i I. Isto vrijedi za svojstvene smjerove i pri višestrukosti. Za najveću svojstvenu vrijednost uzmimo maksimizator na desnom kraju intervala i time isti fiksni smjer na lijevom kraju. Razlika najvećih vrijednosti najviše je integral tr (Gₘ′)₊. Za apsolutno kontinuirani e(t) vrijedi

    (eᵀGₘe)′ = eᵀGₘ′e + 2 e′ᵀGₘe.

Pri obračunu obnove oduzima se potpisani integral drugog člana ili se posebno ograniči s 2∫ |e′| Zₘ. Za skok smjera dodaje se točna razlika pri fiksnom Gₘ. Neovisni maksimumi iz različitih trenutaka ne zbrajaju se.

## Uvjeti isključenja na sve sitnijim skalama

U svakom pojasu uzmimo vremenski disjunktne intervale obnove, na istoj putanji. Za amplitudu uzimamo pozitivan porast tr Gₘ, najveće svojstvene vrijednosti ili fiksne odnosno prethodno korigirane usmjerene komponente. Svakom intervalu dodijelimo samo jednu takvu amplitudu. Zbroj Aₘ u pojasu tada je najviše ∫ tr (Gₘ′)₊. Posebno je ‖(Aₘ/cₘ)ₘ‖₂ ≤ B(T). To isključuje beskonačno mnogo obnova jednake minimalne pozitivne amplitude u jednom fiksnom pojasu.

Moguće je provjeravati slabiju nelinearnu spregu i koncentraciju Fourierove potpore. Uvedimo

    θ = ‖u × ω‖_{L¹}/(2√(EZ))
    ηₘ = (2π)^{-3/2} ∫_{Bₘ}|ξ| |ω̂ₘ| / (cₘ √(2Zₘ)) .

Omjeri su između nule i jedan. Kod nultog nazivnika stavljamo nulu jer je i doprinos u (1) nula. Dokaz (1) dopušta faktor θηₘ na desnoj strani. Ako na odabranim intervalima θηₘ ≤ bₘ s fiksnim bₘ>0, onda

    ‖ ( Aₘ/(bₘ cₘ) )ₘ ‖₂ ≤ B(T).                             (3)

U svakom trenutku samo koristimo komponente koje su tada u odabranom intervalu i istu ocjenu s ukupnim Z. Ako je u gotovo svakom trenutku aktivno najviše L pojaseva, Cauchy–Schwarz na tim mjestima prije integracije još daje

    ∑ₘ Aₘ/(bₘ cₘ) ≤ √L B(T).                                  (4)

Za dijadske pojaseve 2ᵐ ≤ |ξ| < 2ᵐ⁺¹ je cₘ = C 2^{5m/2}. Pretpostavimo za **svaki dovoljno velik** m barem c 2^{γm} vremenski disjunktnih obnova amplitude barem c 2^{αm}/mᵖ u tom pojasu, s bₘ ≤ C 2^{-ρm}. Konstante su uniformne i pozitivne. Uz a = α+γ+ρ−5/2 nužna cijena iznosi najmanje c′ 2^{am}/mᵖ po pojasu. Iz (3) dobivamo isključenje ako a>0, ili ako a=0 i 2p≤1. Uz hipotezu konačnoga preklapanja (4) granica se pojačava na p≤1. Za rijedak podniz indeksa treba provjeriti divergenciju sume baš na tom podnizu. Nema pretpostavke da svaki hipotetski singularitet zadovoljava bilo koji od tih uvjeta.

Primjer granice metode jest jedna obnova amplitude 2ᵐ u svakom pojasu bez dokazane deplecije. Normalizirani donji trošak reda 2^{-3m/2} sumabilan je i u ℓ¹. Ove ograde tada ostavljaju pitanje otvorenim.

[Neovisna racionalna kontrola](../../../../runtime/core/integration/fluid3d/simultaneous/rational.py) provjerava algebraičke identitete, normalizaciju i sve odluke o redovima egzaktno. Analitički koraci i pretpostavke izneseni su ovdje za zasebnu provjeru. Račun ne izvodi premise o stvarnom toku iz konačne simulacije.
