# RAW-SCHUR35 — potpisani matrični kriterij s neodrezanim visokim repom
13.12.2026. Nastavak RAW-ANGULAR34, RAW-FRACTION33, CORE-COMPOSITE43–46 i #416. Egzaktni uvjetni analitički izvod; racionalni periodički test zamrznutog operatora i početni puni Fourierov RHS. R³ opća regularnost OPEN. Bez tvrdnje o bibliografskoj novosti.

## 1. Analitički most
Iste pretpostavke i multiplikatori W,U,V, rho=1/16, r(k)=(|k|²−19K²/16)V(k) kao RAW-ANGULAR34. Za Q≤K/4, b=P_>=Q u, ell=(15/16−V)b, S=sym grad ell, H>2K uz r(k)>0 na |k|≥H−2K, h=P_>=H b, z=P_[H−2K,H) b, c=P_<H b:
J_b−νR=J_c−νR_<H−2K−D(h,z),
D=ν(R_h+R_z)+<h,Sh>+2<h,Sz>.
Ne postoji z-z deformacijski član u D; on pripada J_c. R_h,z su kvadratne forme multiplikatora r, bez ν. Izbor H=18K/5 iz RAW34 zadovoljava potrebnu pozitivnost. Očuvati predznak D i ne oduzimati dvaput disipaciju.

Neka je S podržan u Fourierovu prostoru |q|≤q0≤2K. Odaberi L≥H+q0, h_f=P_[H,L)h, h_t=P_>=L h, i=h_interface=P_[L−q0,L)h_f. Po potpori <h_t,Sz>=0 i <h_t,S h_f>=<h_t,S i>. Neka L_s≥||S||_(∞,op), L_-≥sup_x max(0,−lambda_min(S(x))), te a_t=ν(15/16)(L²−19K²/16)−L_->0. Tada
D ≥ D(h_f,z)+a_t||h_t||²−2L_s||h_t||||i||
  ≥ D(h_f,z)−(L_s²/a_t)||i||².
Ovo je Schurova gornja kontrola utjecaja neodrezanog repa na donju ogradu kvadratne forme; može se zadržati kvadratni nenegativni ostatak. Uvjet: korigirana forma D(h_f,z)−(L_s²/a_t)||i||² mora biti pozitivno semidefinitna. Tada D≥0 za sve visoke perturbacije zamrznutog S; iz RAW34 slijedi Z'+lambda Z≤J_a+J_c−νR_<H−2K. Na T³ korigirana forma ima konačnu Fourierovu matricu uz Hermitsku simetriju; može se certificirati LDL* racionalno ili intervalno, uključujući projekciju na solenoidalne polarizacije ili dovoljnu jaču provjeru na svim vektorima. Na R³ kompaktan frekvencijski pojas nije konačnodimenzionalan: ova analitička nejednakost i dalje vrijedi, ali konačna rešetkasta matrica bez dodatne operatorne ograde NIJE R³ certifikat. L_s,a_t i matrična forma ovise o vremenu kroz S. Dokaz za zamrznuti S ne dokazuje da uvjet traje kroz lifetime.
Dimenzije: S,L_s,L_-,a_t,L_s²/a_t [1/vrijeme], r(k) [1/duljina²], D [energija/vrijeme]; R³ fizičke norme i T³ prosjeci odvojeni.

## 2. Egzaktna neodrezana periodička provjera
T³=[0,2π]³, normaliziran prostorni prosjek. K=2,H=36/5,L=12,q0=1, ell_0=(0,sin x,0). S_xy=S_yx=cos x/2 i ostali elementi nula, L_s=L_-=1/2. Bez solenoidalnog ograničenja, konstantna rotacija komponenti x,y dijagonalizira S u ±cos x/2; treća komponenta je nula. Matrica se dijeli u lance fiksnih (ky,kz), s indeksima kx, (H−2K)²≤|k|²<L². Dijagonala d_k=νr(k)−(1/4)/a_t na visokim sučeljnim modovima |k|≥L−1, inače νr(k). Susjedna veza ±1/4 ako je bar jedan od dva moda visok (|k|≥H), inače 0. Prekidi pojasa prekidaju lanac. Za oba predznaka isti LDL pivoti d_j−(1/16)/pivot_(j−1) kad postoji veza, inače d_j. Treća komponenta ima pozitivnu dijagonalu kada ovi pivoti prolaze. Ovo testira sve modove cijelog periodičkog operatora kroz dokazan vanjski rep, ne samo N³ Galerkin.
Izvršeno 14 ν vrijednosti: .008,.010,.011,.012,.013,.014,.015,.016,.017,.018,.019,.020,.022,.025. 12 prolaza, 6976 egzaktnih racionalnih pivota po prolazu (jedan reprezentativni lančani predznak; drugi isti); .008 i .010 provjera nije prošla, to samo po sebi nije protuprimjer PSD. Pri ν=.011 min pivot=.0358072916666667, a_t=.936015625. Prethodni dovoljan skalarni kriterij (νr(H)−.5)νr(H−1)≥.25 uz νr(H)>.5, čak i sa stvarnom užom potporom q0=1, ne prolazi za .011–.020, prolazi .022,.025. Stari buffer H−2K još je širi; nijedan od 14 nije prošao tu skalarnu provjeru. Ne tvrdi se da su najmanji potrebni ν ili točne svojstvene vrijednosti nađeni.

Minimalni egzaktni reprodukcijski kod (Python standardna biblioteka):
```python
from fractions import Fraction as F
K=F(2); H=F(36,5); rho=F(1,16); L=12
def clip(x): return max(F(0),min(F(1),x))
def rweight(r2):
    x=F(r2)/K**2
    return (F(r2)-F(19,16)*K**2)*(clip((x-1)/3)-rho*clip((4*x-1)/3))
def check(nu):
    at=nu*(1-rho)*(L**2-F(19,16)*K**2)-F(1,2)
    if at<=0: return False,0
    pen=F(1,4)/at
    n=0
    for ky in range(1-L,L):
      for kz in range(1-L,L):
        prev=None; was_high=False
        for kx in range(1-L,L):
          r2=kx*kx+ky*ky+kz*kz
          if not ((H-2*K)**2<=r2<L*L):
            prev=None; was_high=False; continue
          high=r2>=H**2
          d=nu*rweight(r2)
          if high and r2>=(L-1)**2: d-=pen
          p=d-F(1,16)/prev if prev is not None and (high or was_high) else d
          n+=1
          if p<=0: return False,n
          prev=p; was_high=high
    return True,n
assert check(F(11,1000))==(True,6976)
assert not check(F(10,1000))[0]
```

## 3. Otvorena klasa trodimenzionalnih deformacija i negativna kontrola
ell=(eps sin z_coord,sin x,eps sin y), eps=1/16; div ell=0. Svaki novi strain ima normu ≤eps/2, pa ||delta S||≤eps. Potpora ostaje |q|=1; z modovi ispod H−1 su potpuno odvojeni od h i imaju nenegativni viskozni rad. Na spregnutom h i z_1=P_[H−1,H)z vrijedi r≥r(H−1)=10107/320. Perturbacija kvadratne forme ima apsolutni iznos ≤eps(||h||²+2||h||||z_1||)≤2eps(||h||²+||z_1||²). Uz ν0=11/1000 iz §2 i ν1=16/1000:
(ν1−ν0)r(H−1)−2eps=2107/64000=.032921875>0.
Time je neodrezani zamrznuti operator dokazano apsorbirajući i u stvarnoj trodimenzionalnoj geometriji (rezerva za spregnuti podprostor); za bilo koju dovoljno malu perturbaciju strain-a uz isti potporni uvjet vrijedi isti tip argumenta. Nije potvrđeno vremensko očuvanje te geometrije. Skalarni kriterij i dalje ne prolazi pri ν1 jer ||S||≥1/2.

Izaberi b=(16/15)ell + z_1 + h, z_1=(5,−5,0)cos(5x+5y+z_coord), h=(5,−6,0)cos(6x+5y+z_coord). Sve komponente su solenoidalne, z_1 unutar buffera, h iznad H, njihovi radijusi >2K pa ne mijenjaju ell. <h,Sh>=0, 2<h,Sz_1>=−55/4, R_h+R_z=348285/128. Stvarni visoki neto rad −D=55/4−ν*348285/128:
ν=.001: +282343/25600=11.0290234375;
ν=.016: −47657/1600=−29.785625.
Neovisno izvršen puni egzaktni Fourierov advektivni konvolucijski račun na potpori (10 nenultih realno-konjugiranih modova), s Lerayem i bez njega u solenoidalnom skalarnom produktu: J_b−J_c=55/4, ukupni nelinearni energetski rad =0, divergencija =0 i razlika projiciranog i neprojiciranog rada =0 egzaktno. Nije Galerkinovo vremensko rješenje: početni rad ne zahtijeva odrezivanje ostalih generiranih izlaznih modova. Pozitivni −D pri niskoj ν je protuprimjer bezuvjetnoj apsorpciji, ne dokaz singularnosti.

## 4. Provenance i sljedeći smjer
HEAD provjeren fb48c9a69f0f666d563861979280ae11514bffbf (final MINIMAL07 archive). Pregledani RAW-ANGULAR34 (blob cf48b03a14e2e9f7a509207d5e2fe95f2f00518c), RAW-FRACTION33 (5cac932fa558756407d51eb043f6f0ad95d50d40), COMPOSITE54, COMPOSITE55–56, MINIMAL06-GEOMETRIC-NO-RETURN, INDEX i deset otvorenih recentnih PR-ova. Ne ponavljati MINIMAL07 vremenske DNS. Novo: eksplicitni potpisani konačni operator s analitičkim vanjskim repom i egzaktni test, ne tvrdnja da su sve paralelne grane auditirane.
Lokalna reprodukcija: check.py (SHA256 c1959ece2a31733700116a35afdab5eeeffe9fc4dad11dcddccc1ead5d20526e), raw_witness.py (46a705345b95dca0dd8e4917bbb6c5186bc34729198c4069c75cecf68fc0ca6b; SymPy), results.json (e9869f21e44c22759f7e73bf82f5ebb5b3efc67a9670f9f98202ec05e605ebab), witness.json (dcd0eb57c7b5c3f1a64122c73a3c6652ec69d7759a884e8e6bb60661812b5425). Python check.py i python raw_witness.py. Izbor H,L,ν,eps i svjedoka samostalan. Nema novog native CORE dispatcha, DNS integracije, vremenskog certifikata, R³ numeričkog prijelaza ili admissiona. Ne tvrditi da su stariji EXIT certifikati recertificirani. Sljedeće: izvesti promjenu S i matrične rezerve iz punog PDE reziduala te je ograditi kroz viskozne prozore; potom rigorozni operatorni R³ prijelaz i potpisani preostali J_c. Opća regularnost ostaje OPEN.
