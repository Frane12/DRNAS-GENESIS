# Neovisna kritična revizija koercitivnosti Alpoege–Buckmaster

Datum: 2027-01-01. Izvor: javni kod `tristanbuckmaster/navier-stokes` na `04d6f97e4a3092e2ab0f210a319eb97b551068ee`; stvarni podaci certifikata, ne sintetička zamjena, HF revizija `83451ddb400ab4fa43494dfa4ab9b722d8b0a8d6`. SHA-256 svih ovdje korištenih ulaza provjeren prema manifestu. Nije izvršavan autorski verifikator. Ne objavljujemo njihove sirove podatke. GLOBAL REGULARITY — OPEN; DRNAS ¾D₃ netaknuto.

## 1. Pripremljeni DRNAS B.21 kontratest: stvarni podaci

Preuzet je stvarni `count/weight_functions.json` (4 541 129 bajtova, SHA-256 `58daad3faaa4b5d716bf272d92141c695ce79dce62fb8571780ce865c21fa5a9`). Neovisno su provjereni tipovi, konačnost, rubni čvorovi, simetrija, višestrukost unutarnjih čvorova, konstantnost uz ishodište, dopuštene potencije i predznaci: 10 splineova, 30 824 koeficijenta, 4 dodatne stepenaste funkcije.

Za stvarni razred (0,0), svih 3 105 D-koeficijenata jednako je istoj binary64 vrijednosti 0,8, a svih 3 105 Z-koeficijenata egzaktno je 1/4. Zbog svojstva particije jedinice B-splineova, D i Z su **konstantne funkcije**, ne samo konstantan rubni trag. Oba Hessiana su nula. Referentni spektar u oba relevantna koordinatna smjera ne doseže granicu 78 (maksimum 57), pa nulta harmonika nema susjeda u visokoj skew klasi.

Pripremljeni široki DRNAS kandidat, u cilindričnim koordinatama, jest `v_R(y)=v_*(y/R)`, `v_*=exp(-|y|²/2)[-r(1-z²)e_r+z(2-r²)e_z]`, β=0. On je solenoidalen i ima potrebnu refleksijsku simetriju. Vrijedi ||∇v_R||²=(63/8)π^(3/2)R, ||Δv_R||²=(693/16)π^(3/2)/R. Za stvarne konstantne D,Z nestaje negativni član Hessian–norma koji smo ranije napadali sintetičkim kutnim tragom. Uz deklarirani pad referentnog polja (B.1), J/R→0. Vodeći član lijeve strane B.21, nakon podjele s π^(3/2)R, je egzaktno `(63/8)(1/4-(3/50)(39/50))=8001/5000>0`; i pri formskom c=4/25 ostaje `19719/20000>0`. Desna strana za β=0 je nepozitivna. Dakle ovaj široki asimptotski kontratest **ne ruši** stvarni certifikat. To ne dokazuje B.21 za druge perturbacije, miješane parove ili sve skale. Raniji kontratest s proizvoljnim nekonstantnim tragom bio je test klase težina, ne ovih stvarnih težina.

Više klase imaju stvarno nekonstantne D,Z; Z-koeficijenti dosežu 245,7622, dok rubni tragovi ostaju blizu 1/4. Njihovi Hessianovi troškovi nisu automatski nula. Nije opravdano zamijeniti ih konstantama ili izgubiti sprezanja.

## 2. B.43: globalni dijagonalni račun i proračuni pogrešaka

Neovisno je racionalno rekonstruiran globalni list (48 κ + 48 ζ) iz svih 2 548 stvarnih ćelijskih budgeta. Račun koristi nominalnu tablicu zatvaranja max 200 i float32 brojeve kako ih definira izvor: B=Σ upsilon_b eb=0,007099821763309058; Z=Σ(eX/gamma_o+xD/gamma_D)=0,1614636471844428. Nema pX budget stupaca. U koordinatama koda, `a=(4/25)/(4π_below)+B+Z/4=0,060198129006771406`, `b=1/(4π_below·1000)=0,00007957747154594776`. Egzaktni dvostruki split(-a), split(-b) zaokružuje prema dolje. Razlika formskog i teoremskog c je 1/10, odnosno 0,007957747154594776 u skaliranoj dijagonali; ne tretira se kao proizvoljno raspoloživa nova rezerva (već je dio formalnog lanca). Dodatni sensitivity račun nominalnih 200→400 daje B=0,014199643526618117, nije zahtjev izvornog globalnog lista.

Oznake fold: 2 548 × 2 259, 5 678 448 true, egzaktna negacijska simetrija. Dugih harmonijskih dijelova 631, ukupno 1 408 392 stavke, točna negacija, unutar W, bez duplikata među dijelovima iste ćelije, |n|>2N. Nema lam/g0/gp u budget datoteci. **PASS za aritmetiku i strukturu**, ne za stvarne integrale pogrešaka B.34, koje tek treba neovisno ograditi.

## 3. Prijenos tablica bez gubitka

Stvarne `weights.json`, `weights.npz`, `weights_low.json`, `weights_low.npz` hash-verified. Dimenzije, redoslijed ID-a 2 548 ćelija, pozitivni/negativni strukturalni zahtjevi i vremenska klasa 78 potvrđeni. Neovisna rekonstrukcija opće tablice i usporedba s posebnim low redovima: za l=0..15 svi redovi za shift=0..21 bitno jednaki u binary64, 280 280 unosa po l. Na 22..45 specijalna tablica ima ponegdje jače ograde; na zasićenom 46 slabije. To nije automatska kontradikcija; obje tablice tek trebaju zasebnu provjeru intervalnim ogradama. Najmanji pohranjeni `theta_minus_c` 1,911562703283671e-8: pozitivan, ali uzak. Najmanja druga derivacijska margina 0,01839387785512935. Ne smije se proglasiti da je cijela forma pozitivna samo iz tih margina, jer ostali koeficijenti imaju oba predznaka.

## 4. B.47/B.48: stvarni referentni profil

Preuzete četiri hash-potvrđene datoteke `orbit/fields/surrogate` (587 748 796 bajtova; točne veličine u `ab_surrogate_hashes.json`). Neovisni evaluator stvarnog stanja i referentnog polja koristi sve harmonike, istu fizičku frekvenciju, vlastite radijalne faze i egzaktno zadane bazne funkcije. Na 12 meridijanskih točaka × 32 faze × 32 azimuta (12 288 uzoraka), za α=0:

- max uzorkovana razlika brzine 4,446655526729123e-8;
- max uzorkovana operatorska norma razlike gradijenata 3,2224236767607064e-7;
- max uzorkovana negativna referentna deformacija 30,263064484830156.

Ovo je stvaran numerički trag za B.47, ne globalni supremum niti L²/L³ ograda; za α≠0 potreban je puni parametarski okvir. Surrogate nema pohranjeni tlak, ne tretira se kao samostalno rješenje PDE-a.

## 5. Završne master-theorem ograde: koliko je tijesno

Iz autorovih javno deklariranih konstanti ρ=2,321e-4, r∞=7,1e-3, M=635,4 i w=39/50; P_half=π/ω, ω∈[17,4245481,17,4245483]. Egzaktan racionalni račun s ograđenim π daje osnovni udio `4ρ²(1/w+2P_half M)/r∞²∈[0,9848780343792737,0,9848780456208631]`. Samo 1,5122% kvadrata radijusa preostaje za ostale pozitivne članove. U provjeri autorskih navedenih zaokruženih konstanti uvjet (ii) traži `beta+1/K_N ≤ 9,810617234` (uz interval praga naveden u JSON-u), a (iii) numerički približno `beta ≤ 9,79458`; uvjet (i) `K_N<234,606607`. Ovo su preostali kapaciteti **njihove odabrane ograde**, ne neovisno autentificirane norme beta i K_N niti nužni uvjeti svake moguće formulacije teorema.

## 6. Presudni još nepotvrđeni dio

Algebarska kombinacija (B.20)+(B.21) u (7.18) prolazi: isti integral i β–M(v) parovi moraju se poništiti, uz isti solenoidalni Mv. Iz P²≤aP+Q² slijedi P≤a+Q. No stvarno srce certifikata: B.33/B.34, točna konformna montaža, (B.41)/(B.42) pozitivan komplement uz stvarne eliminacijske stupove, broj negativnih stupova i završni Schurov uvjet; nadalje B.29/B.30 za beskonačne harmonike, stvarna pin Gram matrica i normativni prijenos B.47–48 za sve parametre. Sama pozitivnost dviju čistih komponenti ne jamči koercitivnost miješanog v–β bloka. Raniji pripremljeni DRNAS miješani sintetički test 7.18 i C4 mod-19 test ostaju dijagnostika, ne kontra primjer stvarnog certifikata. Ovaj audit nije kompletna neovisna verifikacija; zasad nije pronađen stvarni kontraprimjer.

Reproduceri: `ab_weight_trace_audit.py`, `ab_weight_table_audit.py`, `ab_coercive_budget.py`, `ab_fixed_point_budget.py`, `ab_compare_field.py`, `ab_reference_compare.py` i pripadajući JSON rezultati. Pinned ulazi iz javnog certifikata se preuzimaju zasebno; ne pokretati autorski program radi ovih provjera.
