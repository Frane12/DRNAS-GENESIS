# DRNAS — zajednički potpisani izlaz iz oba sigurna bazena
30.12.2026. **Egzaktni protivnik lokalnoj prisilnoj kompenzaciji i potpuna zajednička Gramova bilanca na R³. Opće preživljavanje OTVORENO.**

Nastavlja ENLARGED_SIGNED_SAFE_BASIN.md i COMPLEMENTARY_CRITICAL_BASIN.md. U=||u||₂², Z=||∇u||₂², A=||Lu||₂², L=−Δ, Λ=√L, C=||Λ^(1/2)u||₂², D=||Λ^(3/2)u||₂², Q=UZ, N=−Π[(u·∇)u]. Postoje dva dovoljna globalna ulaza Q≤Q_c=16ν⁴/K⁴ i C<C_c=(ν/c³)². K=C_S^(3/2), c=(2π²)^(-1/6) je dopuštena R³ Sobolevljeva konstanta. Radimo s izvornim neforsiranim NS, ne modelom.

## 1. Što znači da fluid stvarno izbjegava oba bazena
Ako glatko rješenje nikada ne uđe u njih, mora izgubiti glatkoću do konačnog horizonta T_*=U₀²/(4ν max(Q_c,C_c²)), iz obične energetske jednakosti. Ne postoji globalno glatka putanja koja bi oba bazena izbjegavala zauvijek. OTVORENO je postoji li stvarni singularni fluid koji ih izbjegne do vlastitog T_max≤T_*. Nije dovoljno pokazati početno stanje daleko izvan obiju ograda; ne smijemo pretpostaviti da je glatko na cijelom horizontu.

## 2. Stvarni protivnik čak i lokalnoj prisilnoj kompenzaciji
Uzimamo poznato Schwartzovo solenoidalno polje iz AXISYMMETRIC_GLOBAL_PHASE_CLASS.md:
v=exp(−(x²+y²+z²)/2)(−x(1−z²),−y(1−z²),(2−x²−y²)z).
Za sve a∈R, a v je početak globalno glatke NS putanje iz klasične aksijalne simetrije bez swirla (Gallay–Šverák, Theorem 1.1, https://www.numdam.org/article/CML_2015__7_2_67_0.pdf). Viskoznost ν>0 ista je za sve amplitude. 
Prethodni egzaktni momenti:
U(v)=(7/4)π^(3/2), Z(v)=(63/8)π^(3/2), A(v)=(693/16)π^(3/2), P(v)=⟨Lv,N(v)⟩=−(32/27)(2/3)^(3/2)π^(3/2).
**Novi egzaktni kritični momenti:**
C(v)=(32/5)π,
D(v)=32π,
P_C(v)=⟨Λv,N(v)⟩=−2944π/(8505√2).

Reprodukcija: audit_joint_gaussian.mjs računa cijelim brojevima i reduciranim racionalnim razlomcima, u unitarnom Fourierovu prikazu. Fourierova transformacija G_β=exp(−β|x|²/2) glasi β^(−3/2) exp(−|k|²/(2β)). Monomi se transformiraju višekratnim i∂_{k_j}; sve koeficijente odvaja se od egzaktne Gaussove mase. Za P_C uporabljen je puni sirovi konvektivni polinom (v·∇)v; Leray se u sparivanju s Λv poništava jer je Λv solenoidalno. Radijalna težina |k| nije zanemarena. Za monom k^(2α) i |k|^h, integracija u sfernim koordinatama s e^(−b|k|²) daje omjer prema nultom monomu
[∏(2α_i−1)!!/(2|α|+1)!!]·b^(−|α|)·Γ((3+h)/2+|α|)/Γ((3+h)/2).
U, Z, A i P neovisno se ponovno dobiju iz Fourierovih momenata točno kao u Kartezijevoj provjeri; C,D,P_C iz neparnih h, s punim konstantama 2π i korijenima. Izvršene su egzaktne aritmetičke provjere svih ovdje navedenih predznaka.

Sad u₀=−a v, a=200ν. P i P_C promijene predznak, svi parni momenti ne. 
Q′(0)>0 iff a/ν>(A(v)+Z(v)²/U(v))/|P(v)|≈122.0678335686.
C′(0)>0 iff a/ν>D(v)/|P_C(v)|≈130.7378950868.
Odabrani a daje **Q′(0)>0 i C′(0)>0 istodobno**, potvrđeno usporedbom racionalnih kvadrata bez zaokruživanja.

S oštrim skalarnim Sobolevljevim konstantama pragovi su Q_c=27π⁴ν⁴ i C_c=2π²ν². Imamo Q(0)/Q_c≈2.599530737×10^8 i C(0)/C_c≈4.074366543×10^4 (prikazane brojke samo su zaokružene; stroge nejednakosti slijede već iz π<4). Stoga stvarno NS rješenje na nekom nenultom početnom vremenskom intervalu izbjegava oba bazena, i oba njegova funkcionala rastu na početku. Klasični globalni nastavak centriranog rješenja zatim jamči kasniji ulazak u bazen, bez obzira na taj početni rast. Ne znamo točno vrijeme preokreta i ne namećemo ga.

Štoviše za sve a/ν iznad oba praga predznaka, uz strogo izvan obaju bazena, vrijedi ista tvrdnja. Iz prethodnog punog rezidualnog pokrova i strogih događaja na odabranim fiksnim presjecima slijede otvorene H¹-relativne klase globalnih stanja (mogu biti i bez simetrije, sa swirlom) čiji Q,C rastu od početka do zajedničkog malog presjeka te ostaju izvan bazena na tom ranom prefiksu. Za nesimetrične perturbacije ne tvrdi se nužno pozitivan izvod na samom t=0. Nije izračunat uniformni radijus. Ovo je stvarni kontraprimjer univerzalnoj trenutnoj zabrani zajedničkog rasta; nije kontraprimjer regularnosti.

## 3. Puni Gramov spoj dviju proizvodnji — ne plaćamo N dvaput
Nelinearnost zadovoljava ⟨N,u⟩=0, stoga
P=⟨Lu−(Z/U)u,N⟩, P_C=⟨Λu−(C/U)u,N⟩.
Na nenultom glatkom rezu definiraj
η=C/√(UZ), κ=UA/Z², ζ=D√U/Z^(3/2), R=(UZ)^(1/4)/ν,
e₁=(√U/Z)[Lu−(Z/U)u],
e₂=[Λu−(C/U)u]/√Z,
F=√U N/(ν Z).
Sve je iz istog stvarnog polja. 0<η≤1, κ≥1, ζ≥0. 
Gramova matrica dvaju centriranih donora:
G = [[κ−1, ζ−η], [ζ−η, 1−η²]].
Posebno G≥0 egzaktno, bez pretpostavke neovisnosti. Miješani član je stvarna spektralna kovarijanca |k| i |k|². 
a₁=⟨e₁,F⟩, a₂=⟨e₂,F⟩. Puna dva izvoda:
Q′=2ν Z²[a₁−(κ+1)],
C′=2ν Z^(3/2)/√U [a₂−ζ].
Iz ranijih normi iste N:
||F||²≤M²=R² min(K² κ^(1/2), (C_S c)² ζ).
Za sve realne x,y,
(xa₁+ya₂)² ≤ M²[(κ−1)x²+2(ζ−η)xy+(1−η²)y²].
Ako je det G>0, ekvivalentna ograda iz geometrije jedne sile glasi
(1−η²)a₁²−2(ζ−η)a₁a₂+(κ−1)a₂²≤M² det G.
To je elipsa potpisanih dozvoljenih projekcija (relaksacija, ne karakterizacija stvarne N). Ako je G singularna, zadržati kvadratnu nejednakost za sve x,y bez inverzije; svaki nulti smjer G mora dati nultu kontrakciju. Nema dijeljenja s nulom.

Za zajednički rast nužno je a₁>κ+1 i a₂>ζ. Ako postoji x,y≥0, ne oba nula, tako da
x(κ+1)+yζ ≥ M√[(κ−1)x²+2(ζ−η)xy+(1−η²)y²],
strogi zajednički rast nije moguć na tom presjeku. To je precizna geometrijska zabrana za taj sektor; nikakav univerzalni povrat izvan njega nije dokazan. Posebno korelacija donora može biti blizu jedan. Na stvarnom egzaktno provjerenom Gaussovu protivniku gore η≈0.9726592741, κ=11/9, ζ≈1.0807325268, korelacija (ζ−η)/√[(κ−1)(1−η²)]≈0.9871733441. a₁≈3.6409628274>κ+1≈2.2222222222, a₂≈1.6532812098>ζ. Dvije pohrane mogu biti gotovo usklađene; ista sila doista potpisano napaja obje. Prikazane decimalne vrijednosti nisu numerička simulacija. 

## 4. Točno koji kumulativni član ostaje
Za bilo koju fiksnu β≥0 uvedi zajednički funkcional W_β=Q+β C² (oba člana iste fizičke dimenzije). Nema novog budžeta, riječ je o jednoj diferenciranoj pohrani s fiksnom težinom.
Egzaktno
W_β′=2ν Z² [ ⟨e₁+2βη e₂,F⟩ − (κ+1+2βη ζ) ].
Sva varijacija η unutar koeficijenta već je rezultat deriviranja C²; ako bi se mijenjala i β, ostaje dodatni član β′ C². Ne uvoditi promjenjive težine bez te korekcije. Zajednička kontrakcija zaista ima Gramovu normu e₁+2βηe₂; ne uzimati dva neovisna maksimuma.

**Dovoljan dokazni cilj:** dokazati za barem jednu fiksnu β≥0 i δ>0, kroz cijeli maksimalni regularni prefiks do eventualnog konačnog T_max, konačnu gornju ogradu
∫₀^{T_max} ν Z² [⟨e₁+2βη e₂,F⟩−(κ+1+2βηζ)+δ]_+ dt <∞.
Tada W_β≥0 i prethodna bilanca daju ∫Z²<∞. Standardna ograda Z′≤(27K⁴/(128ν³)) Z³ tada daje omeđenu Z i H¹ nastavak; kontradikcija konačnom singularnom vremenu. Dovoljan je i izravni potpisani integral s potrebnim strogim deficitom, bez pozitivnog dijela ako se dokaže cijela prefiksna ograda s negativnim epizodama. Ništa se ne pretpostavlja o broju povrataka ili budućim rekordima.

Na svakom stvarnom konačno singularnom prefiksu ∫Z² mora divergirati, jer bi inače isti argument davao nastavak. Integriranje W_β zakona daje nužnu divergentnu **potpisanu** produkciju
∫₀ᵗ ν Z² ⟨e₁+2βη e₂,F⟩ ds→+∞,
budući da W_β(t)≥0 i κ+1+2βηζ≥2. Ovo nije dovoljno za kontradikciju bez nove gornje ograde toga istog stvarnog rada. Energetski sat izvan unije bazena ne kontrolira ∫Z².

Preostala meta je dakle zajednička kumulativna kompenzacija jedne stvarne Lerayeve sile s cijelim Gramovim miješanim članom, uključujući sve nule, promjene geometrije i ponovne aktivacije. Početni egzaktni protivnik zabranjuje lokalni prečac. Nije pronađena putanja koja stvarno gubi glatkoću, niti je dokazano da takva putanja ne postoji. ¾D₃ netaknuto.
