# DRNAS 2.8-A3–A22 — objedinjeni registar paralelne paketne kampanje
Datum: 2026-12-11. Polazni main: 461acf8a79e4faae693f68130608e3ad447b1da0. Dokumentacijski slijed, ne automatski admission. A1/A2 i FT29-A01 već su u INDEX-u; lokalna oznaka A3 u ovom slijedu nije identična ranijem FT29-A01. Zadržavaju se paralelni GND01–14, #359/#360 i FIELD zapisi. GND11-CRITICAL iz dostavljenog PDF-a pripada zasebnom PR-u #360 (pri očitanju otvoren), nije isto što i GND11-viscous-residual u mainu.

## Registar formula i numeričke evidencije
Konvencije: neforsirani nestlačivi 3D NS, nu>0, A_ij=∂_j u_i, S=sym A, omega=curl u. R³ izvodi vrijede uz glatkoću, integrabilnost i navedene uvjete; periodički Fourier–Galerkin pokusi N³ nisu verificirane R³ putanje. Strojna preciznost identiteta ne znači točnost rješenja. Brojevi ispod preuzeti su iz lokalnih izvještaja/JSON-ova; odabrani JSON zapisi ponovno pročitani, neovisna potpuna revizija i ponavljanje svih kampanja NOT_RUN.
 
| ID | Matematički sadržaj | Numerička evidencija i ograničenje |
|---|---|---|
| A3 | D_t chi=0; Z_chi=∫chi \|omega\|²/2; Z'=P-D+B, P=∫chi omega^T S omega, D=nu∫chi \|grad omega\|², B=nu/2∫\|omega\|² Δchi. | 6 osnovnih +4 ciljane periodičke putanje; osnovna težina gubi pozitivnost; pozitivna korekcija. Na ciljanom primjeru P=1.1689104, D=1.1656977, B=-.00644319, F=-.00323047. |
| A4 | B=-nu∫grad chi·grad(\|omega\|²/2); H=nu∫\|grad(sqrt(chi)omega)\|², J=nu∫\|omega\|²\|grad sqrt(chi)\|²; Z'=P-H+J; \|B\|≤2sqrt(DJ). Za chi>0, G=\|\|grad log chi\|\|∞; G(t)≤G(0) exp ∫\|\|S\|\|∞. | 6 putanja/78 uzoraka; 8/78 dovoljan predznak; integral S uvjetan. |
| A5 | M=nu∫\|grad chi\|\|grad q\|; \|B\|≤M≤2sqrt(DJ); C=∫grad chi·grad q / ∫\|grad chi\|\|grad q\|. | 6 putanja/78 uzoraka, četverokategorijska ograda 76/78, ne buduća prognoza. |
| A6 | a=grad chi,b=grad q,q=\|omega\|²/2,R=D_t q. D_t a=-A^T a; D_t b=-A^T b+grad R. N'=∫[-2a^T S b+a·grad R], L=∫\|a\|\|b\|; C'=(N'-CL')/L, regularizirati nule. | 5 putanja, 43/43 uzorkovana smjera; helikalni prostorni defekt oko 3.4% na 32³. |
| A7 | D_t A=-A²-H_p+nu ΔA, D_t omega=A omega+nu Δomega; F'=P'-D'+B' iz diferenciranja; Z(t+h)=Z+hF+h²F'/2+ostatak. | 7 putanja; ciljano vrijeme 0.000850117 prema interpoliranom 0.000850888. |
| A8 | F''=Z''' Leibnizova formula s X_j=\|\|∂_t^j chi\|\|∞, W_j=\|\|∂_t^j omega\|\|₂; K= X3 W0²/2+3X2W0W1+3X1(W1²+W0W2)+X0(3W1W2+W0W3). Taylorove majorante za konačni Galerkin model. | 5 putanja; 40³ kandidat intervala (.0008508703,.0008508740); plivajuće računanje, nije racionalni certifikat. |
| A9 | Eksponencijalna Fourierova norma U_rho i transportna V_rho, rho=rho0-U0 t>0, uz odgovarajuću normalizaciju konvolucije; kontrola prostornih derivacija preko sup k^m exp(-rho k). | 4 putanje; uniformna K oko 5.7e11, oko 2e10 puta šira od A8. Lokalno u vremenu i analitički podaci. |
| A10 | Kontinuirana Fourierova verzija A9 na R³; U'≤(rho'+U)V-nu W. Odabir rho'=-U kontrolira U dok rho>0. | Analitički korak; nema nove R³ DNS. Nestanak radijusa ograde nije singularnost. |
| A11 | u0=curl zbroja Gaussovih potencijala, div u0=0, konačna energija na R³. | 5 periodičkih aproksimacija, L=6/9/12 uz isti dx pa N64 i dt/2; razlike središnjeg polja nisu stroga rubna ograda. |
| A12 | Daleki Hessian tlaka za lokalizirani stres ≤102E/(pi R^5); već oštrija FT26-01 konstanta 12/pi u priloženoj sintezi, uz isti stresni rastav. Za visokofrekvencijski Hessian: \|\|H_>K\|\|∞≤K^(3/2-s)\|\|tr(A²)\|\|dot H^s/(pi sqrt(2(2s-3))) za unitarnu Fourierovu normu, s>3/2. | 4 periodičke putanje, 32 uzorkovane provjere; fiksnoenergetska koncentracija daje u_lambda=lambda^(3/2)u(lambda x), \|\|S\|\|∞~lambda^(5/2), \|\|H\|\|∞~lambda^5; energija sama ne kontrolira vrh. |
| A13 | C(x,r,t)=(nu²r)^-1∫phi\|u\|²; za phi=exp(-\|y-x\|²/(2r²)), Hardy daje C≤8r\|\|grad u\|\|₂²/(e nu²), integral vremena ≤8r E0/(e nu³). | 6 periodičkih pokusa, 714 lokalnih mjerenja; lokalni rast uz globalni pad. Vremenski integral na fiksnom intervalu nije kritična ograda. |
| A14 | Tau=r²/nu; unatrag toplinska težina phi s varijancom r²+2nu(t0-s) poništava lokalni viskozni tok u integriranoj energetskoj bilanci. B(r)=(nu r)^-1∫_{Q_r}\|grad u\|². | 4 pokusa, 24 prozora; u uzorcima pad ponderirane energije; CKN veza zahtijeva kritičnu kontrolu na svim malim skalama. |
| A15 | B(r/2)/B(r)=2 I(r/2)/I(r). Dovoljna kontrakcija iz reverse Hölder M<sqrt(8). | 3 uspješna pokusa nakon nestabilnih vremenskih integracija, 744329 relevantnih središta; glatki koncentrirajući kinematički primjer s energetskom jednakošću nije NS rješenje i pobija samo energetsko zaključivanje. |
| A16 | B(r/2)/B(r)=2 alpha beta, alpha vremenski udio, beta prostorni udio. Ako J_r'≤L_r J_r, g=tau L_r, omjer ≤2/(1+exp(-g/4)+exp(-g/2)+exp(-3g/4)); dovoljan prag g<2.43751145. | 3 pokusa; M>2.828 čak i u glatkom difuzivnom režimu; globalni univerzalni prag M nije nužan. |
| A17 | Za f=\|A\|², D_t f-nu Δf=-2A:A²-2A:H_p-2nu\|grad A\|². Tlak integriran po kugli=-2∫_∂B n·A grad p. Pokretno središte; kompresijska Lambda=sup[-lambda_min(S)]_+; U≤r Lambda ∂_r J. | 5 pokusa, 221343 relevantnih središta. g može premašiti dovoljni prag uz stvarnu kontrakciju. Najteži lokalni rezidual 6.89%. |
| A18 | d=\|\|A-mean A\|\|²/\|\|A\|\|² na zadnjoj četvrtini vremena; beta≤(sqrt((1-d)/8)+sqrt(7d/8))² za d≤7/8, inače 1. Dovoljan d<(4-sqrt7)/8=.169281; Poincaré kugle daje H_r<.733488 uz točnu Neumannovu svojstvenu vrijednost. | 4 pokusa, 219986 središta. N64: 58874/59165 dovoljno po mješovitoj ogradi; 291 neobuhvaćeno, nijedan opažen gubitak kontrakcije. N72 pokušaj nedovršen. |
| A19 | L² ortogonalna projekcija gradijenta na konstantni i linearni prostorni dio i ostatak; udjeli e0,e1,eR. beta≤inf_{lambda>1} lambda[eR+e0/(8lambda-7)+e1/(32lambda-31)]. Mješovita ograda 2alpha beta. | 3 pokusa; N64 ponavljanje 59165/59165 obuhvaćeno, svih prethodnih 291, max ograda .449171; dt/2 .449175; max stvarni omjer .238828. Nije formalna intervalna ni R³ potvrda. |
| A20 | e=u-v; ako B_v(r/2)/B_v(r)≤q i B_e(r)/B_v(r)≤delta², delta<1, onda B_u(r/2)/B_u(r)≤[(sqrt(q)+sqrt2 delta)/(1-delta)]². Globalna H^-1 rezidualna energijska ograda daje ∫\|\|grad e\|\|². | Analitički Gaussov referentni tok i 3 periodička pokusa; q=.449175 zahtijeva delta<.1366. Analitički primjer r=1, nu=1, a=.2/.4 prolazi, .6/.8 ne prolazi tim komparatorom. |
| A21 | X=chi^-1(e)≤nu/4, Y=chi^0(e), D=chi^1(e), H=chi^2(e), M_j=chi^j(v), F_j=chi^j(R). Y'+nu H/2≤(M0²/nu+M1)Y+F0; D²≤YH. B_e(r)≤4pi r² Y_* J2/(3nu), J2≥∫H. | 4 periodička pokusa, Gaussov primjer R³; mali radijusi nisu neovisno razlučeni. Uniformno prostorno, uvjetno vremenski. |
| A22 | [Uniformna r⁴ ograda](A22-R3-UNIFORM-GRADIENT.md): iz višeg Fourierova momenta D' +nu K/4≤(M0²/nu+2M1)D+M2Y+F1, K=chi³(e). B_e≤4pi D_*² r⁴/(3nu²). | 4 nova periodička pokusa, puni projekcijski rep uključen u uzorkovani rezidual; analitički Gaussov komparator na R³. Native Core NOT_RUN, intervalni DNS certifikat NOT_RUN. |

## Očuvanje dokaza
Lokalni paket DRNAS_A3_A22_reprodukcija.zip: 478502 bytes, 88 stavki, CRC PASS, SHA256 fb40b2bc922a41580fa103fe97a19aa18889c2149c362eaa866406147efc5e1e. Uključuje dostupne Python programe, JSON rezultate, logove, prethodna A18/A19 ZIP-a i MANIFEST.json (SHA256 pojedinačnih datoteka). Paket je isporučen kroz razgovor, binarni GitHub prijenos NIJE izvršen; hash nije dokaz da je dostupan u repozitoriju. A1/A2 već imaju zasebnu evidenciju u mainu.

Ključni izvorni JSON-i (SHA256):
```
drnas_a3_results.json 1adaefac2941ae91e9c437b1fa57e1a43202abcef78ef85188c64d42ce0a8353
drnas_a3_targeted.json 49abae31876c4ad1aecf07299b5b2fe82ae6dee81733495b24b190c54f53b68d
drnas_a4_results.json c81975ae89624f6269fa31829bf08ec02f5c63f91d42e5157eb962b2efdabee4
drnas_a5_results.json 5ae48c2a9060b9a09496d81793f953e81d21d7e83d6057ad27e85ff8e1734d64
drnas_a6_results.json be26e9870d068f7d8f6da4d3f7fff7841e416de6278de8558eea70098f0d154b
drnas_a7_results.json df84cfc53fd85f801790f4845d553a371887d3828a70567faf8a6c6c81c50682
drnas_a8_results.json 3dda5f5eb632bd512269b4a10db7b569cdee61c98807a460a45033dab99f6915
drnas_a9_results.json bd3b4a18f2a9356aaa7d7389b8ebb280d60f22c0529f9be4df804acadd7d288b
drnas_a11_r3_results.json ad5a71cb5b3a946dd41960f0c231bced9fb5f1e6dc3b7b7deb01ebe7d39321e0
drnas_a12_highfreq_results.json 87e8ab64248165baa96a0c87eb7ed74b47bc2d94adecd17171dc7ccc9559730c
drnas_a12_pressure_tail_results.json 382ee770e1d4bc508f03a391a15cc80894a0bb33b650baaf25592a4abcc20bd6
drnas_a13_results.json b811885f76c24722ffbcd7d1222058f8a63e847d848ac0ec8a03e53e7b2a58b4
drnas_a14_results.json 1f0160903904cd82931e773359ea355141cb41b72c8d540682ce710230523a05
drnas_a15_results.json 71662c37bb87c99f8ddbf69454b15e30ed67b43e318e4e7038a7e6b2ff00dd2a
drnas_a16_results.json 95eee9d718fff57503783fbe129c9be8c477ff04a088f4b21ec58a88e00677a0
drnas_a17_results.json 18cb575c459edfd53678c35806c5e02c3362b09f55ccf4eea20e8bf239659716
drnas_a18_results.json bbfa61cff5d7f1b89c4dcfefe0b754421ed8ba8cd01d37f4473dc3971bfd81c8
drnas_a19_results.json d7a5ca8f032716bce8b3832049ad2bec3adeca2e263d89a1a2771c0704ca693e
drnas_a20_bridge_results.json 866c079781e8d11b8b2c6f791190d7b0a2cf1cd1c05fbe6411dd89c4633f3e45
drnas_a21_results.json d8dadb95a6129292c0db0cb23e7f6f1a4c032e80e6b9680445f8142a35d64d4f
drnas_a22_results.json f64007a53642cba16b09e5dd993ae2f2730fc507beca5eafc0cc2f5b8360e14c
```

Ograničenja: ne izjednačavati fiksne kugle, Gaussove sonde, materijalne volumene, fizičku energiju i kritične norme. A19 je kontrakcijski dovoljni uvjet vrednovan na simuliranoj putanji, ne apriorni zakon. A20–22 su uvjetne rezidualne ograde. Nije izvedena globalna kontrola reference, reziduala ili relativne pogreške neovisna o mogućem singularnom vremenu. Neovisna PDE recenzija i native Core za ovaj objedinjeni ciklus NOT_RUN. Globalni R³ UNKNOWN. Sljedeće A23: lokalni/adaptivni puni rezidual, Duhamelova viskozna apsorpcija, očuvanje malog kritičnog komparatora kroz segmente, te relativna kontrakcijska kontrola (uključujući degeneraciju referentnog gradijenta i neovisne R³ rubne ograde). Ne duplicirati GND14/aktivne PR-ove.

Integracijsko usklađivanje: paralelni GND15 u mainu 8d08c63ddd4fe31f92785553790b147e956bdce5 sačuvan u cijelosti. Ovaj slijed ne zamjenjuje GND15 niti njegove obveze.
