# EXIT69 — polinomna momentna ograda i razdvajanje prostor–vrijeme

13.12.2026. | Nastavak EXIT68 (#413), isti trogaussovski podatak A=.2, nu=.08, T=2.4. Fourierova konvencija (2π)^−3. Nema novog punog DNS-a ni općeg R³ dokaza. Naslijeđene EXIT65–68 ograde, intervalni backend i aritmetički uvjeti ostaju pretpostavke.

## 1. Egzaktni momentni most

Za Fourierovu pogrešku e, r=|k|, M0=∫r²|ehat|², M1=∫r⁴|ehat|². Cauchy–Schwarz s r²(1+βr²) daje chi0(e)^2≤2π²(M0+βM1)/sqrt(β), jer 4π∫₀∞(1+βr²)^−1 dr=2π²/sqrt(β). Minimum kod β=M0/M1 daje chi0(e)≤2π(M0M1)^(1/4); ako je jedan moment nula, pogreška je nula skoro svugdje. Ako je W2 točno solenoidalni vanjski Lerayev izlaz, U njegov neprojektirani prethodnik i B stari tent, r²|W2−B|²=|k×(U−B)|²+|k·B|². Vanjski Lerayev nazivnik nestaje; divergencija interpolanta ostaje. Ne tvrdi se bibliografska novost.

## 2. Izvršeni numerički pokusi

Regenerirane prisiljene linearne korekcije EXIT66; stara trilinearna rekonstrukcija 24³/dk=.75/dt=.12, usporedba s 48³/dk=.375/dt=.12 i 64³/dk=.25/dt=.06. Maksimalni uzorkovani chi0 e i optimizirani CS izrazi:

| polje | 48³ chi0 | 48³ CS | 64³ chi0 | 64³ CS |
|---|---:|---:|---:|---:|
| d2 | .00049816097 | .00086211297 | .00054468681 | .00090089722 |
| z | .00006114996 | .00011159381 | .00006727007 | .00011767334 |
| y | .00000793777 | .00001551942 | .00000873883 | .00001652381 |

Na 64³ najveći M0/M1 za d2: 8.5164518538e−9/4.9627549042e−8; max diskretni curl/div defekt <1.4e−28 u jedinicama diskretnih masa. Prostor, rez i vrijeme nisu neovisno profinjeni. Ovo nisu kontinuumske norme ni evaluacije egzaktno definiranog W2. Nema novih DNS putanja.

## 3. Vremenska ograda

B=d1, f=−2Q(H,B)−Q(B,B), d2(t)=∫heat f. f(0)=0, d2''=heat(t) f'(0)+∫heat(t−s) f''(s) ds. H_j,B_j,N_j označavaju chi^j norme H,B,N=−Q(H,H). Vrijedi chi0(f'(0))≤H1*N0+H0*N1, chi0(B')≤νB2+N0, chi0(B'')≤ν²B4+νN2+ν(H1H2+H0H3), Bj≤∫Nj. Iz simetričnog bilinearnog faktora .5, chi^-1(f'')≤ν²H4B0+2νH2 chi0(B')+H0 chi0(B'')+chi0(B')²+B0 chi0(B''). Heat smoothing r exp(−ντr²)≤1/sqrt(2eντ). Na 120 panela iz EXIT65/66/67 podataka, mpmath.iv 50 znamenki, dobivene gornje ograde f'(0) chi0≤.22135917070410, max chi^-1(f'')≤.34437459445747, max chi0(d2'')≤.93080525003112. Naslijeđene ograde i backend uvjet su rezultata. Za mrežu koja dijeli stare panele .12, tent je afina funkcija vremena: uniformna chi0(d2−tent) ≤ max krajnjih normi + Δ² sup chi0(d2'')/8. Δ=.06: dodatak .00041886236252, Δ=.02: .00004654026251.

## 4. Nejednaki budžeti

Ponovna Fraction evaluacija EXIT67 komparatora: uz eps_z=.0006,eps_y=.0003 najveća prolazna eps_d2 na rešetki 1e-6 je .007871; uz (.0003,.0001) je .015528. Odabrano (.012,.0003,.0001): X_T upper=.001106020402880635 (točno 221204080576127/200000000000000000), ispod .0015. Sve tri premise ostaju otvorene.

Pretraženo 96 konfiguracija S,h,dt EXIT68 adaptera. S=6,h=.1875,L=9,δ=.95,Δ=.06: d2−W2 upper .0056679793308541, vremenska interpolacija .0004188623625141. Ostaje >.005913 za prostornu usporedbu na 41 vremenskom čvoru. U usporedbi s ranijim S=12,h=.125,Δ=.02, ulazna rešetka 145→97 čvorova po osi, 121→41 vremena, približno 9.84 puta manje ulaznih prostorno-vremenskih čvorova, ne izmjereno ubrzanje. W2 nije izravno evaluiran. Dovoljne nove premise za W2−tent na svim čvorovima: M0≤1e−7 i M1≤1e−6, tada chi0<.003534, d2 pogreška <.009621<.012.

## 5. Prostorna kvadratura: samo ograda ostatka

Oba ulaza u W2 odrezana na L, izlaz u [-2L,2L]^3, tent u [-6,6]^3. Rezovi i tent granice leže na h rešetki. Unutar ćelije U analitički u svakoj koordinati. Na kompleksnom disku radijusa δ oko sredine ćelije, K=sqrt((2L+δ)^2+2(2L)^2+δ²) majorizira |k|; Umax=T exp(νTδ²)K(2LH+LB) Bsup iz EXIT68 cijelih Gaussovih omotača, LH,LB gornje realne diskretne mase, Bsup kompleksni omotač regulariziranog B_GL24. Tent kompleksno ≤.01(1+2δ/.75) pod uvjetom da je max nodalni vektor≤.01 (regenerirana max komponenta 4.635e−5). Kvadratni integrand analitički preko f(z) conj(f(conj z)), majorante J0≤K²[(Umax+Bmax)^2+Bmax²], J1≤K²J0. GL m čvorova: q=h/(2δ), Cauchy ostatak q^(2m)/(1−q), tensor pogreška ≤6(4L)^3 J q^(2m)/(1−q). S=6,h=.1875,L=9,δ=1,m=16: apsolutni ostaci M0<3.13e−13, M1<3.16e−10. Međutim puni tensor 3072³=28,991,029,248 izlaznih čvorova po vremenu nije izvršen. Potrebna kontrolirana kompresija/adaptivni Gram račun i certifikat numeričke evaluacije. Izbor budžeta, mreže i utega istraživački je izbor.

## Status

Napredak: reducirane prostorne dokazne obveze, vremenska ograda i racionalni budžet. Nema zatvaranja d2,z,y ni završne kritične norme. Potpuni lokalni reprodukcijski paket s izvršenim skriptama, logovima i ulazima zaseban je od ovog javnog sažetka. Nema formalne neovisne verifikacije, native Corea ili main mergea.
