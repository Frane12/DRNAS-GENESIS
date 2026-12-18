# P0 MASK-ORDER-STRAIN66 — korekcija frekvencijske atribucije i disjunktni energetski saldo
18.12.2026. **EGZAKTNI IDENTITET / NUMERIČKI REPLAY T³**, ne novi dokaz regularnosti. Polazište HEAD bfd0d380a6fd2f97d5e265c7d69f7f6908cced5d. Nadovezuje se na [#416/7833040396](https://github.com/Frane12/DRNAS-GENESIS/issues/416#issuecomment-7833040396), [materijalne oznake](https://github.com/Frane12/DRNAS-GENESIS/issues/416#issuecomment-7832329585), i [RECORD65](DRNAS-YOYO-MIXED-STRAIN-RECORD65.md). Ne mijenja prijašnje izmjerene vrijednosti, nego granice njihova tumačenja.

## Egzaktno
Na glatkom regularnom prefiksu, periodički ili R³ uz dovoljne norme, neka je S(v)=sym grad curl(-Delta)^(-1)v (na torusu nulta frekvencija izostavljena), S=S(omega). Neka su P_j disjunktne Fourierove projekcije koje zbrajanjem daju identitet, R glatka prostorna težina (ovdje ostatak nakon dviju Gaussovih maski). Na istom materijalnom prijamniku V definira se L(f)=mean_V omega^T S(f) omega. Linearni Fourierov operator S komutira s P_j. Stoga su:
- originalni doprinos O_j=L(P_j omega);
- prije maskiranja A_j=L(R P_j omega);
- nakon maskiranja B_j=L(P_j(R omega));
- razlika B_j-A_j=L([P_j,R]omega), zbroj razlika točno nula.
Ne postoji opći predznak komutatora ili pojedinog doprinosa. Maskiranje miješa originalne prostorne valne brojeve. O_j, A_j i B_j nisu tokovi energije; pojedini A_j/B_j nisu invarijante izbora maske. Neovisno, za u_j=P_j u, E_j=mean |u_j|²/2, Y_j=mean |grad u_j|², T_ij=-mean u_i·(u·grad)u_j vrijedi T_ij=-T_ji po integraciji po dijelovima i div u=0, E_j'=sum_l T_jl-nu Y_j. Na R³ zamijeniti sredine fizičkim integralima uz odgovarajući pad. T je stvarni potpisani kinetički prijenos definiran punim advectorom; nema dodatne disipacije. U Galerkin replayu projekcija nestaje iz globalnog skalar-produta s u_j u zadržanom prostoru. Dimenzije po jediničnoj masi: L(f) T^-3 za f vrtložnost, integrirani L T^-2, E L²/T², T_ij L²/T³.

## Stvarni podaci
Arhiva DRNAS_P0_N112_tlak_obrat.zip SHA256 fc06823c36879bf4198af5270e491f6a2559e973883e775bbd342f30459f8150. N112, L=16, nu=.02, t=.192,.198,.204; postojeće osnovno dt=.006 i lokalno evoluirano dt=.003 iz zajedničkog .180. Iste oznake kao prethodno, radius .25, 1024 Sobol seed218, interpolacija cubic periodic/linear time, RK4 .0015. Fiksni originalni angularni valni brojevi [0,2),[2,4),[4,infty). Prije maskiranja: inverzni curl od R P_j omega, nakon: od P_j(R omega). R=(1-gA)(1-gB), centri praćenih paketa, širine .4 i .8. Integrali trapezima na tri zajednička čvora; prethodne post-maska matrice ponovno uspoređene s novom pre-maska dekompozicijom.
    
| Središnji prijamnik | Niski | Srednji | Visoki |
|---|---:|---:|---:|
| Originalno polje | .0514931511 | .0132474074 | +.00158760527 |
| R .4 prije | .0492330429 | .00977709158 | +.00120284967 |
| R .4 nakon | .0512972263 | .0124203872 | -.00350463014 |
| R .8 prije | .0422302944 | .00292001366 | +.000496754039 |
| R .8 nakon | .04833739695 | .00239871543 | -.00508905364 |

Originalni udjeli neto središnje proizvodnje 77.6339%,19.9725%,2.39356%; puni integral .06632816. Kod oba R predznak visokog pojasa se mijenja SAMO promjenom redoslijeda. Zbroj integriranih komutatora po pojasevima <=8.89e-16 na oba prijamnika. Originalni visoki doprinos udaljenom prijamniku također pozitivan +.704423513, dok ukupna proizvodnja tamo negativna -4.42922499. Nema univerzalnog visokofrekventnog samoprigušenja iz ovoga. Puni izvor ostaje isti; nije intervencija ni dokazana kauzalnost.

### Odvojeni fizički ledger
Disjunktni originalni pojasevi, normalizacija prostornim sredinama; faktor volumena 4096 za fizičke integrale na ovom torusu, ne R³. Integrirani T matrica (red primatelj, stupac donor):
[[0,-.000523481708,-.00000518888908],[+.000523481708,0,-.0000999089669],[+.00000518888908,+.0000999089669,0]].
Tri predznaka naprijed na svim trima čvorovima, bez tvrdnje o signalu između čvorova.
E(s)=[.199065775522723,.039381298471402,.000696966481058].
E(t)=[.198351902682860,.039691209414799,.000794761696831].
nu int Y=[.000185142693411,.000113765122830,.00000726311399137].
Visoki stock raste 14.03155%, uz neto primitak .00010509785598 i stvarnu disipaciju .00000726311399. Energija cijelog polja pada .000306166681 (fizički 1.25405872411, ISTI budžet kao prethodni N112, ne novi gubitak za dodavanje). Max band integralni rezidual 1.034e-7 u sredinama, trenutna antisimetrija <=3.885e-17. Trilinearni produkt na N112 za zadržani kubus m=37 (3m<112), bez aliasa u nultom modu; ne certifikat kontinuiteta. Lokalno dt/2 max originalni integralni doprinos razlika 6.167e-8, max prije-maska 2.160e-8, T integral 2.667e-12; za središnji visoki .4 ostaje +.001202849798, .8 +.000496754092. Nema neovisne prostorne konvergencije ni novog evoluiranja.

## Sinteza i ograničenja
**Ispravak:** prijašnji negativni visoki *izlazni* pojas nije dokaz negativnog doprinosa originalne visoke vrtložnosti. Niskofrekventna komponenta u ovoj konfiguraciji dominira istezanjem, ali visoke skale istodobno primaju stvarnu kinetičku energiju i daju pozitivan originalni doprinos središnjem istezanju. Ne zaključivati o iscrpljenju dotoka iz samog predznaka prostorno-frekvencijske atribucije. RECORD65 uvjetna harmonička suma i otvorena visoka samointerakcija ne mijenjaju se. Sljedeći prioritet: dulja ista putanja, odvojiti originalne disjunktne pojaseve i materijalni potpisani prijam, dokazati vremensku gornju ogradu visoke proizvodnje, ne još jedan kratki N112 pokus.

Provenance: lokalni replay.py SHA256 984d22ad2301dc963fc1cc7adfc554379eff63c133add38a2b954bbf85d51a29; rows_112.json 9ed724942fc25df16ed0c1e9844ae10f8ec31aff48e7a324d345356f799ba57a; replay_half.py a211c434f72b074da319a92dd40c540eae6ca5b7465be5324dbf6cb14af444d7; rows_half_112.json 1ddc4547b50080552c3c2b234fa0f5bd131dbbeb3ea2dfd15f0012d625b406f9; summary.json 6e868e18766f7ed73ac996ab46cd3693f892d50747e294e6a734d25389bc3871. Lokalni reprodukcijski paket nije binarno učitan u GitHub. Raniji mask-after rows u DRNAS_P0_udaljenost_frekvencije.zip. Literatura o shell-to-shell prijenosu (ne dokaz ovog specifičnog nalaza): https://arxiv.org/abs/nlin/0204027.
    
Kampanje ponovno provjerene: 49502512752 2/2 (PR433 open, ne spajati bez neovisnog audita, pozitivan 2nu²W/Y² zadržan u oba loga); 49495633293 3/3; 49947625626 10/10; 49947618894 7/7; 49953385565 10/10; 50195476214 1/1. HEAD push runs prazan. Nije potpuna inventura svih repo poslova. Nema novog dispatcha; native CORE/NEMESIS/NHC NOT_RUN. RAW08 novih prozora 0; 18 ranijih neprovjerenih, broj kontinuumskih kršenja UNKNOWN. EXIT63 binarni uvoz neprovjeren; PDF 2.6 nije izmijenjen. Globalna regularnost R³ OPEN.
