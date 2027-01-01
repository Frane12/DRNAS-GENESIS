# FIZIKA FIRST — materijalna dekoherencija i troosna kaskada u istoj evoluciji

Base 745706b78e6a47e183e55be2ed812d8543bc805e. Inspiracija: korisnikov PDF *DRNAS_Zivot_vrtloga(1).pdf*, šest stranica. Ne prepisujemo njegovo numeričko polje: neovisno pokrećemo isti analitički početni uvjet punim dealiased CORE Mesh/Stage i pratimo ista materijalna mjesta i sve prostorne frekvencije. Periodički 2π³, bez forsiranja, ν=.055; globalna regularnost OPEN; ¾D₃ netaknuto.

## Egzaktan most (PASS, na glatkim prefiksima T³ i R³)

Neka su Π_a disjunktni ortogonalni realni Fourierovi projektori. Neka su ω_a=Π_aω, u_a=Π_au, D=∂t+u·∇. Na svakom pragu κ koristimo svih osam sektora, kod po bitovima 1_{|k_i|≥κ}. Za svaku fiksnu pozitivnu materijalnu težinu ρ(X,t)=ρ_0(X_0) i normalizirano integriranje po početnim oznakama, definiramo

    G_ab = 1/2 < sym(ω_a⊗ω_b) >_ρ,
    G = Σ_ab G_ab = 1/2 <ω⊗ω>_ρ,
    Dω_a = Π_a(Sω)+νΔω_a + [u·∇,Π_a]ω,
    G'_ab = 1/2 < sym((Dω_a)⊗ω_b+ω_a⊗Dω_b) >_ρ.

Ako su L=ω_000 i H=Σ_a≠000ω_a, tada

    G = G_LL+G_HH+G_LH+G_HL,
    M = 1/2 <|L|²>_ρ + 1/2 <|H|²>_ρ + <L·H>_ρ.

Zadnji član C mora ostati potpisan. Može biti pozitivan ili negativan. U svakom fiksnom smjeru e vrijedi |C_e| ≤ 2√(M_L,e M_H,e), a isto za trag. U globalnom neselektiranom prostornom računu C=0 Fourierovom ortogonalnošću. Lokalno/materijalno to nije dopušteno pretpostaviti. Za glatka polja i težine formula je valjana i na R³ uz potrebnu integrabilnost. Numerička projekcija/interpolacija imaju zaseban ostatak. U kodu se D_H računa kao Dω−D_L (linearnost fiksne particije); zatvaranje zbroja derivacija stoga provjerava račun, ne neovisnu konvergenciju. Zatvaranje krajnjih stanja s vremenskom kvadraturom je zasebna kontrola.

Za M_L, M_H, C, realne materijalne derivacije su

    M_L'= <L·DL>, M_H'= <H·DH>, C'= <DL·H+L·DH>.

C<0 znači lokalno poništavanje, C'<0 negativan doprinos promjeni enstrofije. Ni C ni C' nisu samostalna fizička sila, niti dokaz uzročnosti prema globalnoj kaskadi. Komutator je obavezan. Za amplitudu/orijentaciju koristimo F=Dω, F∥=(ω·F/|ω|²)ω, F⊥=F−F∥. Σ_i ω_iF⊥_i=0. Razdvajanje zasebno za istezanje, viskoznost i numerički ostatak. Tlak ostaje u cijelom NS evolucijskom operatoru te u dijagnostici P': −<ω·H_pω>; ne pribrajamo ga izravno M'.

Želimo razlikovati promjene težina i stvarno zakretanje. Za n=ω/|ω|, π_a fiksne početne enstrofijske težine, B*=Σπ_a n_a⊗n_a i π_a(t) proporcionalne trenutnim |ω_a|², B=Σπ_a(t)n_a⊗n_a (ovdje a označava čestice, ne Fourierove sektore). Ako α_a=n_a·Dω_a/|ω_a|, onda π'_a=2π_a(α_a−Σπ_bα_b). Egzaktni B' ima nezavisno težinski i orijentacijski član. B* uklanja promjenu amplituda. Minimalna zajednička kutna brzina za fiksne težine rješava (I−B*)Ω=Σπ_a n_a×Dn_a, pseudoinverz uz singularnost. Kinematička duljina ∫(Σπ_a|Dn_a−Ω×n_a|²)^1/2 dt nije disipacija niti novi račun energije. Zadržane nule zahtijevaju oprez; kod ograničava nazivnike i provjera je numerička.

Globalna kinetička energija po sektoru E_a=1/2< u_a⊗u_a >, 

    E_a' = −sym< u_a⊗(u·∇)u > −sym<u_a⊗∇p_a> −νΣ_l<∂_lu_a⊗∂_lu_a>.

Projekcija je implicitna u sparivanju s u_a. Tlačni trag = 0 u svakom sektoru, mješovita matrica nije nula. Disjunktni sektori, ne zbrajamo rezultate dvaju pragova. Materijalni ω Gram i globalni u Gram nemaju istu jedinicu i nikada ih ne zbrajamo.

## Pokus i kontrola

Analitički početni uvjet iz PDF-a: f=2.8 exp(cos x+cos y−2)(1+.8 cos z), b=1.1, c=.7; u=(-f sin y−b sin x cos z+c sin z, f sin x−b sin y cos z+c cos z, b(cos x+cos y)sin z). Divergencija nula. Drugo polje c=0. RK4 (ne PDF-ov SSP-RK3), sve tri komponente, jedan Leray operator i puni Poissonov tlak. Točke unutar cilindra r≤.44, 48×5×12 = 2880, kontrola 64×10×24=15360. Izvorna PDF kontrola ima 3840. Periodična kubična interpolacija, isto RK4 vrijeme kao fluid. Pragovi κ=3,6; svaki samostalno osam sektora. Svi 64 lokalni križni tenzori i globalni spektar u svakom uzorku. Integral Simpson na razmaku .1; za interval .4→2.1 ima zadnji segment posebne kvadrature, ne intervalno certificiran. Usporedba krajnjih stanja je primarna.

## Zaključci koji se ne smiju zamijeniti

1. U fazi .4→1.0 ukupna energija opada, sitna globalna energija raste, a C' integral na κ=6 je negativan. Sve tri komponente potpisanog globalnog advektivnog dotoka u fine sektore (vlastite vrijednosti integriranog tenzora) su pozitivne. Istodobno se lokalna enstrofija smanjuje, i negativan križni član postaje jači. To je konkretan primjer istodobnosti, ne dokaz da je globalna kaskada uzrok lokalnog kočenja.
2. Od 1.0→1.4 C se vraća prema nuli i njegov doprinos je pozitivan, iako lokalna M i dalje opada i globalna fina E još raste. Potpisano miješanje ima svoj JOJO karakter. U .4→2.1 C ukupno čak raste, pa prvu fazu nije dopušteno prenijeti na cijeli proces. Tlačni P' doprinos ostaje zaseban.
3. Kontrola c=0: i uz znatno manju dekoherenciju, uzlazni fini energetski prijenos i negativno lokalno miješanje postoje. Prema tome nije dovoljan samo jedan potpisani skalni tok niti samo C<0 za zaključak o raspadu dominantne osi. Potrebna je zajednička geometrija, faza i raspodjela amplituda. Kontrola nije izjednačena u početnoj E/Z; ne proglašavati izolirani kauzalni učinak c.
4. Sve ovo ostaje konačno periodičko DNS promatranje. Egzaktni most vrijedi i na R³, ali za beskonačne rekorde trebalo bi izvesti neovisnu kumulativnu ogradu promjena C i komutatora, u istom materijalnom i spektralnom računu. Ne slijedi globalna regularnost niti da dekoherencija mora biti nepovratna.

## Ponovljivost

`bridge.py`, `analyze.py`, `plot_bridge.py` u `three_rings_axis_cascade`, uz postojeće `rings3d.py`, `ring_particles.py` i runtime CORE. Pokretanje: python bridge.py --N 48 --out n48.json; --N 64; --N 48 --dt .00625; --N 40 --c 0; --N 48 --nz 64 --nr 10 --nt 24 --T 2.2. Sažetak: python analyze.py n48.json n64.json n48half.json n40c0.json n48rich.json. Sirovi zapisi u material_spectral_bridge_all.json.gz. Svih 8 sektora uključeno na svaki prag, bez dvostrukog zbrajanja. Status: analitički identitet PASS; finite periodički kvalitativni predznaci PASS s kontrolama; univerzalan vremenski zakon OPEN.

## Brojevi (κ=6, svi koraci istog polja)

| Kontrola | ΔC .4→1 | ΔC 1→1.4 | ΔC .4→2.1 | ΔE fine .4→2.1 | μ₁(2.1) | μ₁*(2.1) |
|---|---:|---:|---:|---:|---:|---:|
| 48³ | −1.077248 | +.395971 | +.773057 | .000602119 | .567967 | .842629 |
| 64³ | −1.076692 | +.395284 | +.773220 | .000602120 | .567927 | .842612 |
| 48³ dt/2 | −1.077248 | +.395971 | +.773057 | .000602119 | .567967 | .842629 |
| 48³ 15360 oznaka | −1.079270 | +.395991 | +.770451 | .000602119 | .567954 | .842721 |
| 40³ c=0 | −.663343 | +.440626 | +.516859 | .000551624 | .889858 | .882072 |

64³ .4→1.0: E fine +.000495629, advekcija +.001178306, viskoznost −.000682752, tlak u tragu 0. Integrirani advektivni tenzor ima tri pozitivne svojstvene vrijednosti (.000192784,.000425055,.000560467). Materijalna M od 24.273072 do 18.760478; ΔM_L=−4.536723, ΔM_H=+.100820, ΔC=−1.076692. .4→2.1: puni M završava 10.573814, E cijele kutije 1.091054→.622459. U fiksnim koordinatama ΔG = (1.703693,2.268414,−17.671365) na dijagonali. Tlačni integral u P' −85.71096; ne pripada M'. Miješani lokalni član raste nakon t≈1, iako dotok globalnoj sitnoj energiji ostaje pozitivan. Kontrola c=0 ima oko 91.6% neto globalnog finog porasta glavnog pokusa preko .4→2.1, ali dominantna os još 88.99% umjesto 56.79%.

Maksimalni lokalni tenzorski zbroj na pet kontrola ≤4.98e−14; zbroj derivacija ≤6.40e−14 (algebarski); najveća kvadraturna pogreška u komponenti lokalnih tročlanih tenzora za tri odabrana intervala reda 1.3e−3. Spektralni rubni udio enstrofije 64³ ≤6.05e−7. Kvalitativni predznaci su robustni na ovom pokusu. Nema globalne tvrdnje.
