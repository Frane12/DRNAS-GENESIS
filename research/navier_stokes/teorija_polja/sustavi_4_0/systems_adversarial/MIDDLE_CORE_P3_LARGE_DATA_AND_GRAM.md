# DRNAS · Kumulativni p3 i vremenska struktura tlačnog Grama

31. prosinca 2026. · [Polazni commit ee461687](https://github.com/Frane12/DRNAS-GENESIS/commit/ee461687f63587959fecfe2895e49e089a764830)

[Neovisni CORE audit](MIDDLE_CORE_P3_GRAM_JERK_INDEPENDENT_AUDIT.md) potvrđuje izvod uz dopunu za decimalni prag. Opća regularnost ostaje otvorena. Rezerva ¾D₃ ostaje netaknuta. Potpuni dokazi, konstante, definicije i izvori dostupni su u [PDF-u](p3_large_data_gram/DRNAS_p3_velika_klasa_i_Gram.pdf) i [izvorniku](p3_large_data_gram/p3.tex).

[Reprodukcija i provjere](p3_large_data_gram/README.md) · [Konvergencija](p3_large_data_gram/convergence.csv) · [Cijeli paket ZIP](p3_large_data_gram/DRNAS_p3_velika_klasa_provjere.zip)

Ovaj kriterij proširuje [prvu klasu i račun trzaja](MIDDLE_CORE_PRESSURE_MOMENT_FIRST_REGULAR_CLASS_AND_JERK.md). Uz [klasu razdvojenih profila](MIDDLE_CORE_PRESSURE_ZONE_COMPOSITE_GLOBAL_CLASS.md) ovdje se može izabrati jedna toplinska referenca iz početnih podataka. Za [terminalne sonde](MIDDLE_CORE_TERMINAL_MOMENT_FAMILY_PRESSURE.md) u (14) se razdvajaju dva izvora pogreške projekcije.

## Dovoljan uvjet iz početnih podataka

Na $\mathbb R^3$ neka su $u_0,V_0\in H^s_\sigma$, $s>5/2$, $\nu>0$. Neka je $V=e^{\nu t\Delta}V_0$, $\Pi$ Lerayeva projekcija, $Q=I-\Pi$, $C_Q=12/25^{1/3}$ i

$$
H(t)=(1+2C_Q)\int_0^t\|\nabla V\|_{\infty,\mathrm{op}}\,ds,\qquad
f(t)=\|\Pi((V\cdot\nabla)V)\|_3 .
$$

Dovoljno je da $H(\infty)<\infty$ i da za jedan izbor $V_0$ vrijedi

$$
\mathcal Y=e^{H(\infty)}\left(\|u_0-V_0\|_3+\int_0^\infty e^{-H(t)} f(t)\,dt\right)<R_*\nu,
\qquad R_*=4.9921998199\ldots
$$

Za $w=u-V$ obje miješane divergencije su jednake. U cijelosti ostaje

$$
(\partial_t+u\cdot\nabla-\nu\Delta)w
=-\nabla p_w+(2Q-I)((w\cdot\nabla)V)-\Pi((V\cdot\nabla)V).
$$

Za solenoidalni $v$ s $r=|v|$ neka su $D_g=\int r|\nabla v|^2$, $D_m=\int r|\nabla r|^2$, $D=D_g+D_m$ i $D_\parallel=\int r(\hat v\cdot\nabla r)^2$, uz nulti doprinos na nulama. Dva dobitka u računu su

$$
D\ge(47 D_m+93D_\parallel)/36,\qquad
\|p_v+r^2/3\|_{9/4}\le P_*\|v\|_{9/2}^2.
$$

Prvi slijedi dodavanjem nultog integrala $\int(r\operatorname{tr}((\nabla v)^2)+\nabla r\cdot(v\cdot\nabla)v)$ s faktorom $5/9$. Drugi koristi simetrični tenzor bez traga $v\otimes v-r^2I/3$. Pritom je $P_*=(2/3)^{8/9}[4(1+\sqrt2)^2(2/75)^{1/4}]^{2/9}$, $S=2^{2/3}/(\sqrt3\pi^{2/3})$ i $R_*=\sqrt{47\cdot93}/(27SP_*)$. Dobiva se $|J_3(v)|\le\|v\|_3D(v)/R_*$.

**Dopuna praga.** Za $\lambda=279/500$ u istom nultom integralu umjesto prethodnog para dobivamo $D\ge(1299431D_m+2595569D_\parallel)/10^6$. Zato isti dokaz vrijedi s $R_\lambda=4\sqrt{1299431\cdot2595569}/(10^6\,3SP_*)=4.99225727745505\ldots$. U cijelom računu, uključujući $\nu-\mathcal Y/R_\lambda$, taj izbor dopušta $\mathcal Y\le4.99225\nu$. Izvorni $R_*$ ostaje točan za $5/9$. Zaokruživanje izvornog broja prema gore samo po sebi ne dokazuje prag $4.9922\nu$.

Test s $|w|w$ i integrirajući faktor daju $\sup\|w\|_3\le\mathcal Y$ i $\int D(w)\le\mathcal Y^3/[3(\nu-\mathcal Y/R_*)]$. Iz $\|v\|_9^3\le9S^2D(v)/8$ slijedi $u\in L_t^3L_x^9$ na cijelom maksimalnom intervalu. Enstrofijski račun daje nastavak. Za puni rad $J_3(u)=-\langle |u|u,\nabla p\rangle$ vrijedi

$$
\int_0^T |J_3(u)|\,dt\le \kappa\sqrt{D_T},\qquad
\nu D_T\le\|u_0\|_3^3/3+\kappa\sqrt{D_T},\qquad D_T=\int_0^T D(u)\,dt
$$

s konačnim $\kappa$ iz (10), neovisnim o $T$. To daje i traženi potpisani budžet za svaki $0\le\theta<1$.

## Izričit primjer

Za $V_0=\eta\nu(-y,x,0)\exp(-x^2-y^2-z^2/L^2)$, $L\ge1$, $\|u_0-V_0\|_3\le\varepsilon\nu$, dovoljan je test

$$
e^{(1+2C_Q)\eta/4}\left(\varepsilon+\frac{(1+C_Q)\pi^{1/3}\eta^2}{40L^{2/3}}\right)<R_*.
$$

Pri $\eta=1$, $\varepsilon=0.4$, $L\ge4\,000\,000$ svaki podatak u kugli ima $\|u_0\|_3>102.72\nu$. Povećavanjem $L$ ta donja granica ide u beskonačnost.

## Jedan tlak za sve sonde

Uz $\beta=149/25$ i $d=269/300$ za $b=\nabla p$, $a=K_{T,t}u$, $X=\|\nabla u\|_2^2$, $\mathfrak F=(\|u\|_4^4-\|a\|_4^4)/4+2(\beta-d)\nu^2X$ vrijedi (12) za svaki fiksni terminal i proizvoljnu konačnu obitelj dopuštenih testova. Pri tome je $m_i=-\int\langle b,A_i\rangle$ i $G_{ij}=\int(\mathfrak F/\nu)\langle A_i,A_j\rangle$.

$$
m^\top G^\dagger m\le\int_0^T\nu\|b\|_2^2/\mathfrak F\,dt
\le\frac{\int_0^\infty\|u\|_\infty^2dt}{2(\beta-d)\nu}<\infty.
$$

U (14) ukupna pogreška projekcije razdvaja se na okomiti ostatak u svakom vremenu i pogrešku vremenske aproksimacije koeficijenata. U (15) brzina približavanja ovisi i o trzaju i o promjeni matrice. Zasebne projekcije ne zbrajaju se kao nezavisni izvori.

## Kontrola

Na periodičkom 2D3C polju s jednim terminalom $T=1$ i $\nu=0{,}02$ početni obuhvat je 99,63 %. U vremenski ponderiranom Gramu sa 49 sondi stalni koeficijenti daju 36,51 %, polinomi do stupnja četiri daju 86,00 %, a isti polinomi pomnoženi s $\nu/\mathfrak F$ daju 90,02 %. Ovi se podaci odnose na različite prostore koeficijenata. Obuhvat na jednom polju ne dokazuje gornju ogradu za sve putanje.
