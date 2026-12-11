# DRNAS 2.8-A22 — uniformna trenutna gradijentna ograda i r⁴
Datum 2026-12-11; polazni main 461acf8a79e4faae693f68130608e3ad447b1da0. Nastavak [A3–A22](A3-A22-R3-CONTRACTION-LEDGER.md), A20/21, i dostavljenog GND11-CRITICAL PDF-a (#360, pri očitanju otvoren). Neovisna recenzija PENDING, native Core NOT_RUN, globalna regularnost UNKNOWN.

## Egzaktan uvjetni izvod
Na R³ za dovoljno regularna solenoidalna polja, uz konvenciju Fourierova transformiranja koja pretvara produkt u konvoluciju (direktna transformacija s faktorom (2pi)^-3); na T³ Fourierova suma uz nulti mod nula. R=v_t+P div(v⊗v)-nu Δv, e=u-v. Definiramo chi^j(w)=∫|xi|^j |hat w| dxi, X=chi^-1(e), Y=chi^0(e), D=chi^1(e), H=chi²(e), K=chi³(e), M_j=chi^j(v), F_j=chi^j(R). A21: Y'+nu H/2≤(M0²/nu+M1)Y+F0 ako X≤nu/4. GND11: X'+nu D/4≤(2M0²/nu)X+F_-1. Održavanje X≤nu/4 mora biti certificirano na čitavom segmentu, ne samo snimkama.

U normi chi¹, s advectivnim oblikom i |xi|≤|eta|+|xi-eta|, vlastita nelinearnost e ima ogradu D²+YH≤2XK. Miješani članovi imaju ogradu M0 H+2M1 D+M2Y. Interpolacija H≤sqrt(DK), Young M0 H≤nu K/4+M0² D/nu. Stoga:
D'+nu K/4 ≤ (M0²/nu+2M1)D + M2Y+F1.
Sve norme su pune, Lerayev projektor kontrakcija za euklidsku Fourierovu normu. Za A1=∫(M0²/nu+2M1), Y_*≥sup Y i B1=∫(M2Y_*+F1) dobiva se D_*=exp(A1)(D(0)+B1). D≥||grad e||∞ (Frobenius). Na cilindru Q_r=B_r(x)×[t-r²/nu,t] unutar segmenta:
B_e=(nu r)^-1 ∫_{Q_r}|grad e|² ≤(4pi/(3nu²))D_*² r⁴.
Dimenzije: D,T^-1; K,L^-2 T^-1; B_e bezdimenzijski. Ograda uniformna po središtu, bez spektralnog reza, uvjetna na cijelom vremenskom intervalu. Nema dokaza da će se uvjet X održati za svaki T. Relativna pogreška može biti velika ili nedefinirana pri nulama referentnog gradijenta.

## Analitički Gaussov primjer na cijelom R³
u0=a curl(e_z exp(-|x|²/2)), a>0, v=exp(nu tΔ)u0, e(0)=0. b=1+2nu t. v=a b^-5/2 exp(-|x|²/(2b))(-y,x,0).
M0=a sqrt(pi/2)b^-2; M1=3pi a/4 b^-5/2; M2=4sqrt(pi/2)a b^-3.
(v·grad)v=-a² b^-5 exp(-|x|²/b)(x,y,0). U Fourieru Lerayev projektor na horizontalni radijalni vektor daje kutni faktor sin(theta)|cos(theta)|; angularni integral 4pi/3. Točne Fourierove norme reziduala: F_-1=a² b^-4/6, F0=2a² b^-9/2/(3sqrt(pi)), F1=a² b^-5. Integrali elementarni, I(p)=(1-b(T)^(1-p))/(2nu(p-1)). Za e(0)=0, U=exp((2/nu)∫M0²)∫F_-1, Y_*=exp(∫(M0²/nu+M1))∫F0, D_* kao iznad. U<nu/4 je gate. Tablica koristi nu=1,T=1; plivajuće vrednovanje egzaktnih izraza (nije intervalno zaokruživanje):
| a | U | D_* | (4pi/3)D_*² |
|---|---:|---:|---:|
|.2|.00109175712|.00712851077|.000212856163|
|.4|.00463941159|.04285949846|.00769454207|
|.6|.01154623035|.15169459743|.09638930233|
|.8|.02363907105|.44592584856|.83294035589|
Negativna kontrola: a=2 daje U=.80401287849>nu/4; ne smije se primijeniti zaključak, nije singularnost. Za a=.6 na r=.125 ograda A22 2.35325e-5 prema A21 8.13009e-3 (oko 345x). Međutim D_*/|grad v(0,T)|_F=2.7868; nema relativne kontrakcijske potvrde iz te globalne ograde.

## Četiri nova periodička pokusa
Fourier–Galerkin 2/3 rez, projekcija, RK4 s integracijskim faktorom, L=12, nu=1,T=.25, a=.6, Gaussov ulaz ili par Gaussovih potencijala A11 (širine .70,.83). Norme reziduala izračunate na 2N proširenoj mreži, pun referentni rezidual plus odbačeni projekcijski modovi simuliranog polja. Simpsonovi vremenski integrali nisu intervalne gornje ograde, vremenski diskretizacijski defekt nije certificiran. Uočene vrijednosti:
| N | dt | ulaz | max X | max D | komparator D_* | omjer |
|---|---|---|---:|---:|---:|---:|
|24|.015625|jedan|.00359491219|.01489265800|.07297768575|.20407139|
|32|.015625|jedan|.00359758713|.01503955024|.07125216957|.21107498|
|32|.0078125|jedan|.00359915173|.01505076393|.07125177675|.21123352|
|32|.015625|par|.00688480163|.05209290366|.69932657857|.07449010|
Prepolovljenje dt na N32 mijenja komparator D_* za oko 5.51e-6 relativno, max D za oko 7.46e-4. Prostorna razlika 24/32 oko 1%; par nema zasebno refiniranje. Ovo je numerički pilot, ne kontinuumski certifikat.

Izvori: lokalni drnas_a22_uniform.py SHA256 ce02ff4197559b904e53846c0e582f8aeb4a6273220b3a67762b9ea14424fd40; drnas_a22_results.json SHA256 f64007a53642cba16b09e5dd993ae2f2730fc507beca5eafc0cc2f5b8360e14c; A11 solver i svi dostupni zapisi u DRNAS_A3_A22_reprodukcija.zip (manifest u registru). Binarni ZIP nije prenesen u GitHub. [Rekonstrukcija analitičke tablice](../evidence/A22/check_a22.py) je novi mali tekstualni checker, nije originalni DNS solver ili intervalni dokaz. 
Sljedeće A23: segmentno koristiti vremensko prigušenje u Fourierovu Duhamelovu operatoru i pooštriti D_* iz punog reziduala; provjeriti relativnu lokalnu ogradu i nul-točke referentnog gradijenta. Potom spoj s amplitudnim obratima, stvarnim R³ rezidualom, bez pozivanja na budući izmjereni maksimum. Neovisni pregled prije admissiona.
