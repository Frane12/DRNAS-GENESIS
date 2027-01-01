# Međurekordna regeneracija G: egzaktni potpisani lanac i globalni superkvartični blokovski prag

Status: DOKAZANO na glatkim prefiksima pune neforsirane 3DNS na R³, uvjetno na već izvedene kasnorekordne ograde iz bace691 / ff9053b (ponovljene ispod). Potrebni režim hipotetske singularnosti, ne globalni dokaz. Bez trošenja 3/4 D3. Puni tlak, tri prostorne osi, stvarni transport, isti A=grad u bez ponovnog inicijaliziranja.

## 1. Ulazni dokazi i označavanje

R_j=2^j Z_0, I_j=[t_j,t_{j+1}], Z=||grad u||_2²/2, X_j=(R_j/nu³) integral_{I_j} Z dt.
Običan kinetički saldo daje sum_j X_j/R_j <= E_0/(2 nu^4). Ako postoji beskonačno mnogo završenih rekorda, X_j/R_j -> 0.

Freeze lambda'_j=K*4 R_j²/nu³ (isti fiksni K iz bace691), r=|A|. Za dovoljno kasne rekorde r<=lambda'_j. G_j(A)=(P,sqrt(2/9) q omega)/(r²+(lambda'_j)²)^(3/2), P=omega·S omega, q=tr A². h_j=|G_j|, H_j(t)=||h_j(t)||_infty, B_j=H_j(t_j), S_j=sup_{I_j} H_j.

Ulaz iz ff9053b (6),(7): S_j>=c X_j^(-3). Uniformno H_j<=H_* (homogenost polinoma stupnja 3 / nazivnik). Nema novog uvjeta na X_j, vrijedi i za oscilatornu/veliku granu B.

Na skoku t_{j+1} imamo pointwise točno
G_{j+1}(t_{j+1},x)=a_j(x)G_j(t_{j+1},x),
a_j(x)=[(r²+(lambda'_j)²)/(r²+16(lambda'_j)²)]^(3/2).
Dakle 1/64<=a_j<=Q=(2/17)^(3/2)<1/8. Smjer G na skoku isti gdje nije nula; mi mijenjamo samo normalizaciju opservable, NE fluid. Q=0.040352608268825606, rho=8Q=0.32282086615060485.

Puna vektorska jednadžba u rekordu, bez bilo kakve projekcije:
(D_t-nu Delta)G_j = Rcal_j = DG_j[-A²-H_p]-nu sum_{a=1}^3 D²G_j[partial_a A,partial_a A].
H_p=D²p iz -Delta p=tr A², jedan puni tlak. Koristimo stvarni scalar pozitivni propagator U(t,s), komponentno isti na sva četiri člana. Divergence free drift, max princip i masa jedan. Sve source vrijednosti iz punog izvornog polja.

## 2. Egzaktni međurekordni propagator i zajednički predznak

Za t u I_j polazeći od k<=j definiraj P_{j,k}(t,t_k) kao kompoziciju U kroz intervale uz množenje a_i na prijelazima. Za izvor s u I_i, K_{j,i}(t,x;s,y) je pozitivna jezgra iste kompozicije od s (prvo U(t_{i+1},s), a_i, sljedeći U, itd.). Za i=j samo U(t,s). L-infty norma propagatora <=Q^(j-i), odnosno integral_y K_{j,i}<=Q^(j-i). U svakom glatkom konačnom prefiksu iterirani Duhamel egzaktno daje

G_j(t,x)= [P_{j,k} G_k(t_k)](x)+ W_{k:j}(t,x),
W_{k:j}=sum_{i=k}^j integral_{I_i cap [t_k,t]} integral_y K_{j,i} Rcal_i(s,y) dy ds.    (1)

Nema nezavisnog izvora po osi, nema maksimalizacije zasebnih reakcija u (1). Skokovi su ista stvarna polja a_i; kernel je submarkovski jer a_i<=Q, nije umjetno apsorpcijsko gibanje fluida.

Neka M_{k:j} bude isti integral s |Rcal_i| umjesto Rcal_i. Na disjunktnoj uniji intervala uvedi dmu=K_{j,i}|Rcal_i| dsdy, e=Rcal_i/|Rcal_i| na nenultom dijelu. Iz a44eb90 identiteta, sada i PREKO rekorda, za istog konačnog primatelja:
|W_{k:j}|² = M_{k:j}² - (1/2) integral integral |e(z)-e(z')|² dmu(z)dmu(z').     (2)
Ako M>0 neka D=(1/(2M²)) dvostruki integral; tada |W|=M sqrt(1-D), 0<=D<=1. Ako M=0, W=0. Izravan dokaz širenjem kvadrata s integrabilnim Rcal na konačnom glatkom prefiksu. (2) uključuje nove-stare, prostorne i sve međuosne križne članove; svaka interakcija jednom. Posebno je D=0 dopušten kada su svi relevantni smjerovi jednaki, pa nijedan konstantni kutni gubitak nije pretpostavljen.

## 3. Svi ogranci: stara memorija ne može trajno hraniti rekord

||P_{j,k}G_k(t_k)||_infty<=H_* Q^(j-k). U prirodnom ponderu R_j³:
R_j³ H_* Q^(j-k) <= H_* R_0³ [8 Q^(1-alpha)]^j za k<=alpha j.
Biraj alpha=1/4: 8 Q^(3/4)=0.7202672954009472<1. Egzaktna provjera (8 Q^(3/4))^8=2^33/17^9<1.
Općenito alpha<1-3 log(2)/log(1/Q)=0.3522189244583577.

S_j>=c X_j^-3, a R_j³ X_j^-3=(R_j/X_j)^3 -> infinity. Zato za zajednički početak k=floor(J/4), NA SVAKOM j u [J,2J) dovoljno kasnoga bloka, odaberemo t,x s |G_j(t,x)|>= (c/2) X_j^-3 (ne treba postići supremum). (1) i stara ograda daju
|W_{k:j}(t,x)|>= (c/4) X_j^-3.                                (3)
Dakle isti stvarni konačni primatelj mora dobiti nov signed odziv iz zapisa iza k. Ovo je nužna regeneracija u SVE grane, uključujući rijetke skupe X rekorde, ne tvrdnja da su svi stari izvori nula. U A s bounded X dovoljan je fiksan broj L prethodnih rekorda: odaberi H_* Q^L < c/(4 sup X³). Općenito adaptivno L_j=ceil(log(4 H_* X_j³/c)/log(1/Q))_+ (uz eventualno dodatni 1) daje isti rezultat kada je dostupan cijeli L_j prefiks; zahvaljujući običnoj energiji L_j <= (0.647782+o(1))j. Ne uzimamo novi početni uvjet niti resetiramo Rcal.

## 4. Jači globalni prag, ne samo O(R^-3)

Definiraj čisti signed odgovor iz pojedinog rekorda C_i=sup_{t in I_i,x}|integral_{t_i}^t U(t,s) Rcal_i ds|. Neka L_i=S_i-B_i>=0 bude stvarni porast peak-a opservable, S_i>=B_i jer uzimamo zatvoreni I_i. Tada L_i<=C_i. Imamo B_{i+1}<=Q S_i i S_i=B_i+L_i, pa za bilo koji D_i=R_i³ L_i ili D_i=R_i³ C_i vrijedi (uz X hipotezu)
R_j³ S_j <= R_k³ B_k rho^(j-k) + sum_{i=k}^j rho^(j-i) D_i.       (4)
Isto iz (1) pojedinačni doprinos dovršenoga zapisa <=Q^(j-i) C_i. Važno: u (4) L_i je stvarni porast bilo kojeg pokretnog globalnog primatelja, C_i je viša signed vektorska ograda, ni jedno nije suma zasebnih maksimuma osi. C_i je dovoljan ali ne nužno optimalan gornji cilj. Formula (3) se odnosi na W, a ne identitet s L_i.

Zbroji (4) za j=J,...,2J-1 i k=floor(J/4). Stari član je o(1) već točkasto po (3), a cijeli zbroj eksponencijalno mali. Neka e_J=sum_{j=J}^{2J-1} X_j/R_j>0. Hölder ili Jensen na x_j=X_j/R_j>0:
sum_{j=J}^{2J-1} x_j^-3 >= J^4/e_J^3.
Zamjenom konačnih suma geometrijski kernel ima column mass <=1/(1-rho). Zato za sve dovoljno kasne J postoji c'>0 tako da
**sum_{i=floor(J/4)}^{2J-1} R_i³ L_i >= c' J^4/e_J³.**            (5)
Isto nužno za sum R_i³ C_i. e_J -> 0, pa (5) zahtijeva superkvartični blokovski rast stvarne obnove. Nadalje, za J=2^m definiraj T_m=sum_{i=floor(2^m/4)}^{2^(m+1)-1} R_i³ C_i (ili s L_i). Blokovi e_{2^m} disjunktni su, sum_m e_{2^m}<infty. (5) implicira jaču nužnu seriju
**sum_m (2^(4m)/T_m)^(1/3)<infty.**                              (6)
Za singularni prefiks kasne T_m su pozitivne. Ovo je necessary joint block cost; ne izvodi se sumiranjem zasebnih maksimuma tlaka/geometrije.

Posljedice: dovoljan globalni criterion je bilo koji uniformni upper T_m<=C 2^(4m) b_m³ gdje sum_m 1/b_m=infty. Primjer b_m=1+m: dopušteni upper O(J^4 (log J)^3) po enlarged bloku još ISKLJUČUJE beskonačne rekorde. Točkasti sufficient criterion: C_j<=C g(j)^3/R_j³ za nedekrementirajući g>=1, sum_j 1/g(j)=infty. Iz (4) s fiksnim k, R_j³ S_j<=C' g(j)^3, pa X_j/R_j>=c''/g(j), kontradikcija energetskom saldu. Može se umjesto C_j ograditi samo L_j. Npr.
**C_j <= C [(1+j) log(2+j)]³/R_j³** je dovoljan ALL-BRANCH criterion.
Ovo je slabiji, tj. lakši gornji uvjet od prethodnog O(R^-3): dopušta polinom i kritični logaritam. Dopuštene su i više iteriranih logaritama s divergentnom recipročnom serijom. Za neuglatke sequence postoje enlarged blockovi (6). Nijedna od tih gornjih ograda ovdje nije dokazana iz same pune dinamike.

## 5. Granice i adversarial check

Ne smije se samo odbaciti kumulativno plaćeni niski/miješani/far/ultra-high sektor u (5): poznata L-infty summability je NEPONDERIRANA, a D_i sadrži rastući R_i³. U A se i dalje može izostaviti iz neponderiranog linearnog zahtjeva. Za novi all-branch prag treba ponderiran stvarni potpisani odziv ili dokaz da ti izvori nisu konstruktivni na istom primatelju.

Algebraic sharpness: uzmi g(j)=(j+2)(log(j+2))^(1+eps), eps>0, X_j=R_j/g(j), S_j=g(j)^3/R_j³, B_j=0, L_j=C_j=S_j. To zadovoljava lower S>=X^-3, recurrence (4) (ne nužno equality transporta), a sum X/R=sum 1/g konačan. Dakle ovaj lanac SAM ne može zabraniti log^{1+eps} gornji envelope, niti tvrditi da je to prava 3DNS evolucija. Ograda (6) tada može biti konačna. Za epsilon=0 sum 1/g divergira, pa baš prethodni kritični log prag isključuje. Ne radi se o kontraprimjeru Navier-Stokes.

Fizikalna interpretacija: stare orijentacije ne nestaju na skoku, ali su snažno prigušene u novoj normalizaciji; time ista geometrija bez nove proizvodnje ne može hraniti beskonačne rekorde. Novi target je zajednički signed Rcal na istom (space-time) receiveru kroz posljednje relevantne rekorde, s M sqrt(1-D) iz (2), a ne lokalni kutni gubitak. Numerički a44eb90 pokazao je 99.86--99.96% coherence u jednom kasnom prozoru, što ne dokazuje ni trajnu obnovu ni njenu nemogućnost. Sljedeći fizički napad: dokazati upper enlarged block (5)/(6) iz punog, zajedničkog pressure/geometry/viscous respondera ili na više stvarnih udvostručenja provjeriti koliki je potpisani novi rad nakon stvarnih scale-jump multiplikatora. GLOBAL REGULARITY OPEN.

## 6. Reproducible algebraic control (NOT DNS)

128 seeded positive stochastic spatial matrices, genuine diagonal contractions in [1/64,Q], four-component injected vectors, 2–12 records. Direct recurrence vs iterated source kernel, all terminal angular pair terms evaluated independently, exact rational old-memory constant checked, Jensen block bound also tested on sparse expensive sequences. This is a finite algebraic regression of the new identities, not a velocity simulation or confirmation of a physical singularity. Raw summary:

```json
{
  "trials": 128,
  "Q": 0.040352608268825606,
  "rho": 0.32282086615060485,
  "oldFactor": 0.7202672954009472,
  "chainError": 4.3444347681827275e-16,
  "angleError": 3.552713678800501e-15,
  "oldExcess": 0,
  "massExcess": 0,
  "recurrenceExcess": 0,
  "maxJensenLowerRatio": 0.04368341581702434
}
```
