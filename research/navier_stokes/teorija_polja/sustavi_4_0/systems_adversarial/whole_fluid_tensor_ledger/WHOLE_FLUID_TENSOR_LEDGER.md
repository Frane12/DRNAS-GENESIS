# DRNAS — jedna troosna bilanca cijelog fluida
2.1.2027. FIZIKA FIRST. Jedan fluid, jedna povijest. ¾D₃ netaknuto; GLOBAL REGULARITY OPEN.
Nastavak materijalnog toka 542863c i zakret-prvi 9a7a354. Cilj: lokalno i globalno, tri prostorne komponente i svih šest nezavisnih simetričnih koeficijenata, bez dvostrukog računanja. Reproducirane su prethodne periodičke staze od t=0, bez resetiranja čestica/stanja: glatki zakret-prvi ε=.01, ν=.1, N32 dt=.02, N48 dt=.01, N64 dt=.02 do 1.10; K5 opt09 (odvojeni fizički ulaz, ν=1e−4, ε=1) N48 dt=.01/.005 i N64 dt=.01 do .55. K5 izvorni ZIP 0ce8923 SHA c977cac2ac4f4d32c59a4213a91e9a6f84447fcf91cc492acd556fff1d793e3f; originalni opt09.npz nije izmijenjen. Prethodna ZIP-a 9a7a354 i 542863c verificirana prije replaya. Polja u istom RHS, isti cjelobrojni 2/3 spectral Galerkin rez. Normalizirano po volumenu cijele periodičke kutije i ε²; za K5 ε=1. Lokalni G_i se prvo zbrajaju kao nenormalizirani integrali; dijeljenje volumenom zone služi samo prikazu.

## 1. Puni tenzori, ne tri odvojene skalarne jednadžbe
G=⟨ω⊗ω⟩/2, K=⟨u⊗u⟩/2; Z=tr G, E=tr K. Za glatki nestlačivi NS:
G'=⟨ω⊙Sω⟩−ν⟨Σ_k ∂_kω⊗∂_kω⟩ = P_G−D_G.
K'=−⟨u⊙∇p⟩−ν⟨Σ_k ∂_ku⊗∂_ku⟩ = P_K−D_K.
Materijalni transport cijelog prostora nestaje. tr P_K=−⟨u·∇p⟩=0, ali P_K nije nula kao matrica; tlak preusmjerava kinetičko gibanje. D_G,D_K su pozitivno semidefinitne, dakle globalna viskoznost koči sve fiksne smjerove oba tenzora. Hessian tlaka ulazi u drugu materijalnu derivaciju vrtložnosti; nije zasebni izvor G' i ne broji se dvaput. Formule vrijede periodički ili na ℝ³ uz glatkoću, integrabilnost i nestajuće vanjske rubove. Brojevi ispod isključivo periodički.
Za svaki fiksni jedinični n, nᵀG n i nᵀK n su projekcije. Svi smjerovi rastu trenutno upravo kad je λmin(G')>0. Svi fiksni smjerovi su narasli od početka upravo kad je λmin(G(t)−G(0))>0. Različito od promatranja zasebnih običnih svojstvenih vrijednosti G(t), koje smiju mijenjati vektore. Za degeneracije se zadržava cijeli blok, bez singularne podjele vlastitim jazom. Relativni oblik G/Z ima trag 1 i (G/Z)'=(G'−(Z'/Z)G)/Z; promjena oblika nije dodatni rast Z. Analogno za K/E.
Za materijalne zone A,B,C unutarnji difuzijski tokovi nestaju iz G_A'+G_B'+G_C', ali su nužni lokalno. Ne zbrajati proksije u različitim bazama ili prosjeke nejednakih volumena. Nema dodatnog energetskog izvora od viskoznog zakreta. Tlak ima globalno nulti kinetički trag ali lokalno ne mora.

## 2. Egzaktan diskretni korak, ne samo integral iz nekoliko uzoraka
Za kvadratni tenzor Q(x)=x⊗x/2, RK stadiji x_i=x+hΣa_ij f_j, ΔQ=hΣb_i(x_i⊙f_i)+R_RK, R_RK=h²/2Σ(b_ib_j−b_ia_ij−b_ja_ji)(f_i⊙f_j).
Za RK4 R_RK se računa iz četiri stvarna stadija, ne rekonstruira iz endpoint razlike. Ovdje se primjenjuje odvojeno na Fourierove koeficijente u i ω, sa Parsevalovim unutarnjim produktom. Svaki stadij ima puni kinetički nelinearni (=integrirani tlačni) odnosno vrtložni Nelinearni (=integrirano rastezanje) tensor, i zaseban viskozni tensor. Izravni fizički P_G iz Sω i P_K iz Poissonova tlaka provjeravaju se na svakom spremljenom čvoru. U globalnoj integraciji, odbačeni modovi nelinearnog produkta su ortogonalni zadržanim poljima, a nulti mod kubičnog produkta ispravan je za 3K<N; zato ista-state globalna projekcija ne daje lažan dodatni izvor (za lokalne zone to ne vrijedi). Korišten je fizički p, ne Bernoullijev rotacijski potencijal.
Max puni G' fizički ostatak 7.71e−14, K' 5.20e−15, tr tlak ≤5.49e−16; transport G≤1.28e−13, K≤8e−15. Endpoint cijelog kumulativnog G salda, uključujući stvarni RK korekcijski tenzor, ≤2.32e−14; K ≤2.42e−15. Ovi su algebarski / spektralni i temporalni auditi konačne putanje, nisu ograde pogreške kontinuirane povijesti. Pet disjunktnih spektralnih pojaseva sačuvanih u punim matricama (storage i stvarni derivative; ne tvrdi se zasebna međupojasna kauzalna atribucija). Zbroj svih pojaseva zatvara se ≤4.27e−14. Na prvih pet izvršenih putanja storage pojasa izvorno je zapisan kao 2G,2K, prije arhiviranja deterministički podijeljen sa 2; jednadžba stadija i stvarni derivative nisu mijenjani. Kod sada direktno sprema ispravne storage matrice.

## 3. Glatko polje zakret-prvi: lokalno dva smjera rastu, KLJUČNO I GLOBALNO
N64 0.76: globalni G' eig = (−1.42937171,−1.17102447,−.31607667), K' eig=(−.34779360,−.30649812,−.17051998), iako uža jezgra istodobno ima dva otvorena smjera. Svaki globalni fiksni smjer opada na svim uzorcima 0→1.10 na tri mreže. Lokalni i globalni kumulativni G od .76 do 1.10 (vlastiti volumeni, normalizacija ε²):
| Zona | eig ΔG |
|---|---|
| A | (−.73140210,+.13994833,+.14477098) |
| B | (−.72986957,+.14039587,+.14289322) |
| C | (−.37481725,−.30561628,−.08312555) |
| cijeli fluid | (−.37480891,−.30560909,−.08313597) |
Isti predznaci N32, N48. A i B su stvarna dva pozitivna kosa prirasta, ne tek promjena običnih eigenvalues G. C je komplement iz globalnog izravnog G minus W, ne nezavisno gusto uzorkovanje vanjskog volumena. Nenormalizirani ΔG_A+ΔG_B+ΔG_C točno daju puni ΔG; unutarnji F iz 542863c poništavaju se u zajedničkoj matrici. Lokalni S i D integrirani Simpsonovom kvadraturom iz istih raw zapisa, C S,D kao nezavisni globalni minus W. N64 .76–1.10 endpoint pogreška po vlastitim volumenima A 1.98e−6, B 3.64e−7, C 2.70e−8; face/volume kumulativna odstupanja A 4.51e−5, B 7.38e−6, C 1.36e−10. Nativni G i D nezavisno replayirani iz globalnog spektralnog polja nasuprot archive 542863c do 1.52e−13 i 3.70e−13. N64 trag Z/ε² 12.59476876→3.36050452, E/ε² 3.45342475→2.19557046. Neto ΔG eig (−4.43755768,−3.76552619,−1.03118037), dakle nema skrivenog globalnog kosog rasta. Tr kumulativnog rastezanja +.00465732013, tr viskoznosti −9.23892310, tr RK +.00000153807. Koherencija (najveći udio u G) raste .484108→.522155 premda globalna enstrofija slabi. To nije slika "raspada svih geometrijskih veza".

## 4. K5: drukčija globalna fizika, ista jednadžba
Na 64³ pri t=0 eig G'= (−2.59273457,−2.46556327,+19.01355005); cijela enstrofija raste iako su dva globalna svojstvena smjera stvarnog salda negativna. Pri .03 min G' −.23776335, .04 +.48117775 (srednja +.54458590; najveća +16.12383341). Prvi uzorkovani obrat svih smjerova .04 na obje mreže i 48 dt/2. Tek .07 kumulativni G−G(0) postaje pozitivno definitan u uzorcima; min pri .06 −.01862318, pri .07 +.00077765; mali pozitivan iznos, nije kontinuirani intervalni certifikat.
Na 64³ do .55 Z 4.89255963→23.06021825, E .5→.49875702. ΔG eig (+3.79033368,+4.01011618,+10.36720876). ΔK eig (−.01967152,+.00226471,+.01616384) dok ΔE=−.00124298. Dvije fiksne kose kinetičke projekcije stvarno rastu kroz cijeli interval premda ukupna energija opada. To potvrđuje i 48³ dt=.005: (−.01936717,+.00397746,+.01417707). Pritisak globalno ima nulti trag: integral P_K eig (−.01918708,+.00250774,+.01667933), viskozni K integral svi negativni (−.00052252,−.00048400,−.00023592). R_K trag −5.42e−7, P_K trag ~−9.37e−17; čisti fizički mehanizam je usmjerena kinetička preraspodjela tlakom. Nije nova ukupna energija.
Integral tr P_G +18.26167122; tr −D_G −.09381650; tr R_G −.00019610; isti zajednički račun daje Z porast +18.16765862. Enstrofijski udio vodeće osi najprije raste (.67995→.74031 u .07) pa padne na .59383 do .55; svi smjerovi kumulativno rastu, a raspored se mijenja.
REFINE kasna K5 prostorna amplituda: N48 dt=.005 Z(.55)=21.18273400 naspram N64 23.06021825, rubni enstrofični rep max .1432/.1205. 48 dt=.01→half mijenja Z završetak oko 8.60e−5 (znatno manje od prostorne razlike). Zato predznaci i struktura potvrđeni, ne proglašava se prostorna konvergencija K5 rekorda. Nijedan od konačnih primjera nije globalni dokaz.

## 5. Dalje
Jedan zajednički tenzor razlikuje rast iz deformacije od preusmjeravanja. Sada treba pratiti kumulativni, skalarni i matrični saldo nove proizvodnje na sve manjim skalama u istim intervalima rekorda. Uključiti lokalni i globalni račun zajedno, te razlikovati (G') i (G(t)-G(a)), (K') i (K(t)-K(a)). Pozitivan lokalni ili usmjereni prirast nije dovoljan globalni signal. ¾D₃ netaknuto. Globalna regularnost OPEN.

## Reprodukcija
Izvuci arhive 9a7a354 (constructed.json), 542863c (flux_*.json, flux_summary.json) te iz 0ce8923 datoteku nemesis_refine/opt09.npz u isti radni direktorij. Dodaj whole_tensor.py, whole_summary.py i plot_whole.py. Pokreni:
```sh
python whole_tensor.py 32 .02 decay whole_decay_32_.02.json
python whole_tensor.py 48 .01 decay whole_decay_48_.01.json
python whole_tensor.py 64 .02 decay whole_decay_64_.02.json
python whole_tensor.py 48 .01 K5 whole_K5_48_.01.json
python whole_tensor.py 48 .005 K5 whole_K5_48_.005.json
python whole_tensor.py 64 .01 K5 whole_K5_64_.01.json
python whole_summary.py
python plot_whole.py
```
Zapisani su svi stadijski kumulativni tenzori i nezavisne fizičke kontrole; arhiva ne sadrži gigabajtne 3D snapshotove jer se staze reproduciraju iz nezamijenjenih početnih koeficijenata.
