# EXIT64 — ciljana Picardova korekcija i periodički puni NS

13.12.2026. | Javni istraživački zapis uz odobrenje vlasnika. Polazište: EXIT61–63, verzija 4.20, str. 361–373. Nije dokaz opće regularnosti, intervalni certifikat na R³, niti native Core izvršenje.

## Egzaktan izvod
Q je simetrični projektirani konvektivni operator, N(u)=-Q(u,u). L=∂t−νΔ. H je egzaktno toplinsko polje, Lp1=N(H), Lp2=N(p1), svi iz istog početka. d1=p1−H, d2=p2−p1. Prva ciljana korekcija: Lz=−2Q(H,d2), z(0)=0, v=p2+z. Rv=Lv+Q(v,v)=2Q(d1,d2)+Q(d2,d2)+2Q(p2,z)+Q(z,z).
Druga: Ly=−2Q(d1,d2)−2Q(H,z), y(0)=0, V=v+y. Egzaktno:
R_V=Q(d2,d2)+2Q(p2−H,z)+Q(z,z)+2Q(v,y)+Q(y,y).
Na fiksnom vremenskom intervalu u konačnom Galerkinovu prostoru, za dovoljno mali A, H=O(A), d1=O(A²), d2=O(A³), z=O(A⁴), y=O(A⁵), pa R_V=O(A⁶) i u−V=O(A⁶) standardnom lokalnom procjenom stabilnosti. Izvod identiteta vrijedi i za dovoljno glatke kontinuumske reference, bez tvrdnje uniformne ograde u R³. Puni p3 ima vodeću pogrešku O(A⁵). Nije tvrdnja o ubrzanju izračuna.

## Izvršeni lokalni pokusi
Periodizirani trogaussovski početni podatak A, širine (1,1,1.5), centri ((0,0,0),(1,0,0),(0,1,1)), osi e_i, L=12, ν=.08, T=2.4. FP64, RK4, puni projektirani kvadratni član, strogi komponentni 2/3 rez. Neovisno evoluirani u, p1, p2, p3, z, y; reference ne koriste buduću stvarnu putanju. χ^j je ponderirani zbroj euklidskih normi kompleksnih Fourierovih koeficijenata s realnim FFT multiplicitetima.
X_T=χ^-1(u(T)−referenca(T)); F=χ^-1(R), b=.0015, K=.5, η=.0001, a=ν−Kb−η. Gamma koristi 128 izlaznih ćelija i tetivnu majorantu EXIT61. U vremenu uzorkovanje .04 i trapezi; komparator nije intervalni certifikat.
 
| A | N | dt | X2 | Xcorr4 | X3 | Xcorr5 | integral Fcorr5 | Ycorr5(T) |
|---|---|---|---|---|---|---|---|---|
| .1 | 32 | .02 | 1.50153447e-5 | 1.00648164e-6 | 8.82273031e-7 | 7.30723029e-8 | 1.34098091e-7 | 1.38465188e-7 |
| .2 | 32 | .02 | 2.39837995e-4 | 3.20510137e-5 | 2.82510893e-5 | 4.65642920e-6 | 8.57535760e-6 | 9.62899400e-6 |
| .2 | 32 | .01 | 2.39837995e-4 | 3.20510137e-5 | 2.82510894e-5 | 4.65642920e-6 | 8.57535758e-6 | 9.62899397e-6 |
| .5 | 32 | .02 | 9.18880908e-3 | 3.02838820e-3 | 2.72370849e-3 | 1.10075387e-3 | 2.06925532e-3 | 8.20236399e-3 |

Najveći apsolutni defekt rastava R_V: 7.87291e-17 u četiri dovršene konfiguracije. Maksimalni apsolutni energetski defekt 9.24638e-14. Za A=.2 prepolovljeni dt mijenja Xcorr5 za 4.50e-15 apsolutno. Omjer Xcorr5(.2)/Xcorr5(.1)=63.72, numerički eksponent 5.994; dva uzorka nisu dokaz općeg reda. A=.5 izmjereni X ostaje ispod b na uzorcima, ali Y prelazi b; dovoljan komparator NE PROLAZI. Nema novog dovršenog prostornog profinjenja EXIT64; 48³ pokušaj vremenski prekinut. Na 32³ A=.2 završni puni kvadratni produkt referentnog polinoma na 64³ daje izostavljeni dio reziduala χ^-1 7.36058e-7, puni trenutni rezidual 9.25711e-6, udio izostavljene norme N(u) 0.0383546%. To nije integral punog kontinuumskog reziduala.

## Prethodni provjereni lokalni nalazi
EXIT63 ciljana prva korekcija na 48³, L=12, A=.2: X2=2.40231576e-4, Xcorr4=3.22775486e-5, X3=2.84265304e-5; int F2=.000436387818, Fcorr4=.000060776236, F3=.000052925692. Geometrijski komparator za p2 smanjuje numerički int Γ s .85208 na .61787 (27.48%). MIN25 odvojeni lokalni pilot: na h=.10 i parovima 24³→32³ H znak 284/288, bez G 275/288, persistence 265/288; Z' znak 140/144. Na random-C 32³→48³ H 71/72, bez geometrije 68/72. Na 32³ G>0 uz H<0 u 135/328 uzoraka repova. Uzorci korelirani, neovisna vanjska validacija nije provedena; osnovni parovi mijenjaju mrežu i dt zajedno, a izostavljeni nelinearni član 12–46%, pa nije utvrđena konvergencija vremena prijelaza.

## Cilj kontinuumskog dokaza
Ako bi za NOVU referencu V bilo dokazano int Γ ≤ 2.889040 (stara EXIT63 ograda nije automatski prenosiva), dovoljno je int F < b exp(−2.889040) ≈ 8.344438709e-5. Periodički uzorkovani int Fcorr5≈8.57536e-6 je oko 9.73 puta manji od te hipotetske granice, ali nije kontinuumska gornja ograda. Za jaču granu K=77/200 treba dodatno χ^-1(V(T)) + Y(T) < 16/77. Za osnovnu K=.5 prag je .16; osnovni periodički izlazni zbroj .19978544 ne prolazi .16. R³ UNKNOWN. Potrebno ograditi potpisane izvore z,y, puni rezidual i završnu normu bez periodizacije, uključujući nultu ćeliju, repove, vrijeme i intervalnu aritmetiku.

## Reprodukcija
Iz evidence/EXIT64: Python/NumPy/SciPy. python exit64.py .1 32 12 .02; python exit64.py .2 32 12 .02; python exit64.py .2 32 12 .01; python exit64.py .5 32 12 .02. JSON izlaz uključuje sve uzorke. Shared test.py sadrži izdvojene korištene metode lokalnog solvera; nije cijeli arhiv prijašnjih pokusa. Neovisni CI/stručni pregled i main merge još nisu provedeni.
