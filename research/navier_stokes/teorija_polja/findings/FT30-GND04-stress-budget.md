# FT30-GND04 — dinamika subfilterskog naprezanja
Nastavak FT30-GND03 (e1e4b970f71716e7c1ef2f87c75a0bbf01df8f3d). Egzaktni identitet i ograničeni numerički pilot. R³ UNKNOWN.

## Izvod
Neka je u glatko solenoidalno polje koje zadovoljava D_u u=-grad p+νΔu+f; f=0 za puni neforsirani NS, za Fourier-Galerkin f=(I-Q)[(u·grad)u], p je Q-projiciran. Filtar G pozitivan, normaliziran, konvolucijski i vremenski fiksan; v=G*u, tau=bar(uu^T)-vv^T, A=grad v, D_v=∂t+v·grad. Definiramo lokalne centralne momente s w(y;x)=u(y)-v(x), bar po y: T_ijk=bar(w_i w_j w_k), covsym(c)=bar(cw^T+wc^T).
Egzaktno:
- L=-A tau-tau A^T.
- T=-div T_ijk (kontrakcija po k).
- P=covsym(-grad p).
- V=νΔtau-2ν[bar(sum_k ∂k u (∂k u)^T)-sum_k ∂k v (∂k v)^T]=covsym(νΔu).
- F=covsym(f).
D_v tau=L+T+P+V+F. Dokaz: filtriranje bilance u_i u_j, oduzimanje bilance v_i v_j, razvijanje trećeg centralnog momenta; ∂k v_k=0, komutacija filtra s derivacijama. V slijedi iz Laplaceova produktnog pravila. F je numerički rezidual, ne fizikalna sila. Ovaj standardni tip filtrirane stresne bilance nije tvrdnja o novosti u literaturi.
Za m=tr tau>0, U=tau/m, xi=curl v/|curl v|, a=xi^T U xi, B_J=(xi^T J xi-a tr J)/m. Tada D_v a=R+B_L+B_T+B_P+B_V+B_F, R=2(D_v xi)^T U xi. Svaki tenzorski član ima dimenziju L²/T³, svaki B_J i R T^-1. Nema poistovjećivanja s energijom kroz rub materijalnog volumena ili nefiltriranom vrtložnosti.

## Pokusi
Koristi FT30-GND03 kod, nove dijagnostike zahtijevaju puna polja kojih nema u NPZ tragovima; ponovljena dva kratka toka i dodano slučajno polje s istim seed 20261212 pri nižoj ν=.02 te egzaktna kontrola smicanja. Puni periodički Fourier-Galerkin, 2/3 rez, 2N padding (trostruki produkti imaju frekvencije strogo manje od N), RK4, ||u0||2=1, 24 čestice seed 42, prate v, Gaussov filtar l=.30, dt=.01, q>=.2, t do 1.2 (smicanje .1), izlaz .05. Neovisni referentni dTau iz stvarnog ODE RHS i lančanog pravila; T iz eksplicitno diferenciranog sirovog trećeg momenta, ne iz ostatka. P,V,F izravno iz kovarijance ubrzanja.
| polje | N | ν | prozori | s obratom | mean abs BL | BT | BP | BV | BF |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| TG |24|.02|552|34|.19282952|.03480282|.23684120|.00533871|.00173251|
| random |24|.08|544|8|.60017404|.16811501|.21954872|.06872513|.00293909|
| random |24|.02|547|30|.20184602|.11830751|.14023846|.03156968|.01635483|
| shear |12|.02|24|0|--|--|--|--|--|

Doprinosi su na početku pozitivnog prozora h=.1 (uzorkovana promjena predznaka beta_v). 1667 preklapajućih prozora, 72 pozitivna; 1861 valjan uzorak uključujući shear. Ni prozori ni uparene putanje nisu nezavisni eksperimenti.
Potpisani prosjeci BL,BT,BP,BV,BF u pozitivnim prozorima: TG (-.18676323,.02795948,.11994969,.00306269,.00067978); random .08 (-.60017404,.16811501,.21801399,.06850259,.00103311); random .02 (-.12775259,-.03626902,.05490223,-.00531024,-.00851835). Udio poništavanja unutar B definiran kao 1-|sum B_J|/sum |B_J|: prosječno .713860,.727801,.588982 (u ostalim prozorima .632322,.642113,.608864). To je geometrijsko poništavanje, ne disipacija energije niti dokaz uzročnosti obrata. Tlak ima pozitivan prosječan doprinos a u sva tri uzorka, deformacija negativan; ne znači da tlak uvijek povećava q ili uzrokuje obrat. Pri istoj ν=.02 dominacija BL nad BP u random polju ostaje, ali max rep enstrofije .135819 je velik, tako da ta usporedba nije razlučena u kontinuumskom smislu. Za random .08 max rep .007878; TG .017383.
Kontrole: prethodnih 10 stupaca TG24 i random24 .08 identični (max razlika 0). Najveći komponentni tenzorski defekt 2.73962e-14, skalarni B defekt 3.13638e-14. Smicanje svi B_J=0, tenzorski defekt 5.77e-17, nema obrata. To je provjera identiteta konačnog modela, ne dokaz točnosti kontinuumskog toka. Dva pokušaja N32 nisu dovršena unutar raspoloživog vremena i nisu uključena; nema nove prostorno-vremenske konvergencije ni neovisne Core verifikacije.

## Reprodukcija
DRNAS_FT30_GND04_stress_budget.zip (lokalna isporuka, CRC PASS, SHA256 1a26b4b38a296a5a6c362722cb2e16b42afceb1fffba30c76ac3312fad1cf3ab), sadrži run.py, audit.py, audit.json, četiri NPZ i tri loga. Stupci D 0–9 kao GND03, 10–14 BL,BT,BP,BV,BF, 15 max komponentni defekt dTau, 16 potpisani B defekt. Reprodukcija OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python run.py 24 .01 tg .3 .02 1.2 (random s ν=.08 i .02; shear 12 .01 shear .3 .02 .1), python audit.py (usporedba prethodnih tragova zahtijeva mapu ../ft30_split). Binarni ZIP nije prenesen u repo; nije mijenjan glavni PDF niti runtime. Sljedeće: N32/48 kontrola, osobito random ν=.02, zaseban dt test, više filtara, izvanuzoračka predikcija i stvarna bilanca tlaka/transporta paketa; ne tvrditi univerzalnost na temelju tri toka. 
