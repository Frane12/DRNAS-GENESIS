# CORE · Neovisna provjera praga, tlačnog Grama i trzaja

31. prosinca 2026. Provjereni su [35530605](https://github.com/Frane12/DRNAS-GENESIS/commit/35530605cfd946347a58c87802260ccf3a240d4d) i [ebdecd8b](https://github.com/Frane12/DRNAS-GENESIS/commit/ebdecd8bb804018c22d680d7aa6437f16052e7f9). Riječ je o novom izvodu i zasebnoj implementaciji u projektu. Opća regularnost je otvorena. Rezerva ¾D₃ ostaje netaknuta.

[Audit na 11 stranica](p3_gram_core_audit/DRNAS_CORE_p3_Gram_trzaj.pdf) · [TeX](p3_gram_core_audit/audit.tex) · [Provjere i upute](p3_gram_core_audit/README.md) · [ZIP](p3_gram_core_audit/DRNAS_CORE_p3_neovisne_provjere.zip)

## 1. Strogi prag za relativni p3

Za [p3 kriterij](MIDDLE_CORE_P3_LARGE_DATA_AND_GRAM.md) i [izvod (P1)](MIDDLE_CORE_SHARP_P3_PDF_AUDIT_AND_SAME_SCALE_HELICAL_CLASS.md) vrijedi izvorna konstanta $R_*=4.99219981990384\ldots$. To je za malo manje od 4.9922. Nulti integral $\int[|v|\,\mathrm{tr}((\nabla v)^2)+\nabla|v|\cdot(v\cdot\nabla)v]=0$ smije se dodati s drugim koeficijentom. Uz $|\lambda|\le1$ i pozitivne $A_\lambda,B_\lambda$ isti kvadrati daju

$$
A_\lambda=2-\frac94\lambda^2,\quad B_\lambda=\frac52(1+\lambda)-A_\lambda,\qquad
D\ge A_\lambda D_m+B_\lambda D_\parallel
\ge 2\sqrt{A_\lambda B_\lambda D_mD_\parallel}.
$$

Za $\lambda=279/500$ dobivamo $A_\lambda=1299431/10^6$, $B_\lambda=2595569/10^6$. Stoga je za iste $S,P_*$

$$
4.99225727745505<R_\lambda=\frac{4\sqrt{A_\lambda B_\lambda}}{3SP_*}<4.99225727745506.
$$

U (6), (8), (9) i $\delta=\nu-\mathcal Y/R_\lambda$ upotrebljava se isti prag. Već $\mathcal Y\le4.99225\nu$ daje strogu marginu. Za $V_0=0$ imamo $\mathcal Y=\|u_0\|_3$. Za opću toplinsku referencu kriterij dopušta i proizvoljno velike ukupne norme. Zadržani su svi miješani tlačni članovi i jedan stvarni transport. Potvrđena je konačnost $\int_0^\infty|J_3(t)|dt$ i jedinstvena gornja ograda $m^\top G^\dagger m$ za sve dopuštene konačne obitelji na svakoj takvoj putanji.

## 2. Potencijal u (G5)

U [toplinskom kriteriju](MIDDLE_CORE_HEAT_REFERENCE_OVERLAP_PRESSURE_AND_JERK.md) argument o fiksnom prstenu koristi potencijal srednjaka nula. Za $A=A'+\bar A$ dodatak je $a\varepsilon \nabla\chi(\varepsilon x)\times\bar A$. Uz $v_\ell$ njegov toplinski razvoj, skaliranje daje

$$
\|v_\ell\|_{L^3_tL^9_x}\lesssim a\nu^{-1/3},\qquad
\|v_\ell\|_{L^6_tL^{9/2}_x}\lesssim a\nu^{-1/6}.
$$

Za prstenasti dio desne strane imaju dodatne faktore $\varepsilon^{-1/3}$ i $\varepsilon^{-2/3}$. Trokutna nejednakost prije kvadriranja $\|v\|_{L^6_tL^{9/2}_x}$ zadržava preklop. Tako oba izbora potencijala daju iste dovoljne eksponente.

## 3. Zajedničke sonde, jojo i trzaj

Za fiksne nenormirane središnje i relativne sonde, uključujući $q_3(v)=|v|v$, iz pune dinamike slijedi uniformna ograda $\|g'\|_{L^2_t}+\|j'\|_{L^2_t}$ u dokazanoj klasi. Stranice 6–7 prate derivaciju stvarnog drifta, promjenu propagatora, težine i sonde. Za $g_\epsilon=g+\epsilon I$, $\alpha_\epsilon=g_\epsilon^{-1}j$ dobivamo

$$
\int|\alpha_\epsilon'|^2\le C(\epsilon^{-2}+\epsilon^{-3}).
$$

Ovo ograničava vremenski član u (15). Spektralni gubitak pri približavanju ranga nuli zahtijeva zasebnu provjeru. Vidi [analitički okvir na fiksnom intervalu](MIDDLE_CORE_PRESSURE_GRAM_SPECTRAL_TAIL_ANALYTIC_FRAME.md).

Na fiksnim prozorima (G2) i (G5) ista procjena (J8) vrijedi za $p=3$ po Hölderu s tri $L^3$ faktora. Materijalni trzaj ulazi zajedno s viskoznim članovima u $\mathscr L b$.

## 4. Egzaktni i numerički rezultati

* Za periodičku obitelj iz §7 nastavka postoji točno jedan pozitivni geometrijski prijelaz u $J_4'(0)$, $0.28227404385402<\varepsilon_*<0.28227404385404$. Dokaz slijedi iz predznaka polinoma na str. 10. Rez 2 promašuje predznak za $\varepsilon=1/4$. Nema zaključka o jedinstvenosti vremenskog obrata.
* Neovisni račun 2D3C s Gaussovom kvadraturom daje 90,02311 % za prilagođene sonde kroz cijeli interval. To je udio ponderirane akcije, dok je 99,63 % početni presjek.
* U 3D je uspoređeno 48 izvornih presjeka. Na $N=3$, $\varepsilon=1/4$, $t=0.2$ i mreži $128^3$ odluka iz gradijentnog oblika disipacije osjetljiva je na kvadraturu. Uz $-\langle |u|u,\Delta u\rangle$ i zadržani Galerkinov ostatak rezidual je $2.94\cdot10^{-12}$. To je kontrola diskretne bilance.
