# RAW-MID-DYNAMICS12 — potpisana vremenska dinamika čistog srednjeg kanala

14.12.2026. Nastavak RAW-LOW-CLOCK10, RAW-MID-BAND11, RAW-ANGULAR-MID12 i BRIDGE-QUARTET-SPLIT11. Glatko neforsirano solenoidalno NS polje, fizičke norme na R³, unitarni Fourier i dovoljna integrabilnost. R³ OPEN.

## 1. Razdvajanje kanala
m(r)=r³/(r²+k²), H=⟨u,mu⟩/2, L_m=−k∂_k H, B_H=⟨Λu,mΛu⟩/2, D=||∇u||². Na H=h vrijedi (log k)'=(P_H−2νB_H)/L_m. Za 0<Q≤R=k/2, sortiraj zatvorenu trijadu a≤b≤c≤a+b. Razdvajanje: c≤Q (niski); a≤Q<c≤R (mješoviti A); Q<a≤c≤R (čisti B); c>R (top). Granice su disjunktne, maska zajednička svim permutacijama. Na srednjem kanalu b>Q/2. Na fiksnom polju P_B=⟨m v,N(v,v)⟩, v=P_(Q,R]u, N(a,b)=−P_Leray[(a·∇)b]. Nije vremenska derivacija pokretnog projektora.

Koristeći dokaz sortirane trijadne ograde RAW-ANGULAR-MID12, s κ=10/3 umjesto ranijeg 25/4, i istu simetričnu masku, dobivamo |P_A|≤κ S(Q)H_[Q/2,R] i |P_B|≤κ∫_(Q,R] (S(r)−S(Q)) dH_r. Za fiksni najmanji radijus a Cauchy u dvije veće noge može zadržati različite donje granice max(a,Q/2) i max(a,Q); sigurnija zajednička granica max(a,Q/2) dovoljna je ovdje. Brojanje i kutni faktor preuzeti iz roditeljskog dokaza, ne iz neovisne nove provjere. Budući da H_[Q/2,R]/L_m≤5/8 i S(Q)≤Q^(3/2)√D/(√6π), mješoviti rad ima energetski plaćenu vremensku ogradu za Q=min(k/2,Q0(1+D/D0)^(1/3)). Uz postojeću malu H premisu za top apsorpciju, preostaje čisti B i jedna viskozna rezerva. Ne zbrajati ovu alternativu s punom ANGULAR-MID12 ogradom ili donor rezervama.

## 2. Egzaktni trijadni sat
Za p+q=l, T=Im[(q·û_p)(û_q·conj(û_l))], λ=ν(|p|²+|q|²+|l|²). Fourierov NS daje T'=F−λT, F je zbroj triju zamjena pojedine brzine punim N(u,u), s odgovarajućom konjugacijom. T(t)=exp(−λ(t−s))T(s)+∫_s^t exp(−λ(t−τ))F(τ)dτ. U čistom B λ≥3νQ². To ne implicira predznak prigušenja potpisanog zbroja.

Za fiksne k,Q,R neka w=(m(|l|)−m(|q|))/2 puta zajednička maska Q<min radii i max radii≤R. P_B=ΣwT (unitarna konvolucijska konstanta na R³, normirani rešetkasti zbroj na T³). A_B=ΣwT/λ, S_B^(4)=ΣwF/λ. Egzaktno ∫_s^t P_B=A_B(s)−A_B(t)+∫_s^t S_B^(4). Kvartični izvor koristi puni u u N, ne samo v. Za glatke promjenjive težine dodaje se ∫Σw'T/λ; za oštre pomične maske potreban je zaseban dokaz rubnog prijenosa (na rešetki skokovi), bez pretpostavke klasične derivabilnosti. Normalizirani integral P_B/L_m dodatno zahtijeva derivaciju 1/L_m. Fiksni identitet sam po sebi nije kriterij nastavka.

## 3. Numerička evidencija i sljedeći zadatak
Prethodni razgovor prijavio šest periodičkih Fourier–Galerkin RK4 putanja (24³–32³), 216 provjera, nula povreda kandidatskih ograda, oba predznaka P_B i omjer pozitivnog rada prema νB_H do 19.17. Izvorni lokalni drnas_mid_test.py i drnas_mid_results.json nisu u ovom commitu neovisno pročitani ili ponovno izvršeni; brojke su privremena bilješka, ne verificirana evidencija. Prostorna konvergencija nije uspostavljena. Ne pripisivati te brojke jačoj κ=10/3 ogradi bez ponovnog testa. Roditeljski ANGULAR-MID12 već ima zasebno dokumentirane egzaktne i arhivske provjere.

Sljedeće: razdvojiti S_B^(4) po vanjskim frekvencijama, poništiti zajednički transport prije normi, izvesti kontrolu rubova pomične maske i normalizacije L_m, testirati potpisane vremenske integrale na punim rafiniranim putanjama i certificirati ostatke. Nema novog DNS-a, CI izvršenja, općeg dokaza, izmjene rasporeda ili PDF-a u ovom zapisu.
