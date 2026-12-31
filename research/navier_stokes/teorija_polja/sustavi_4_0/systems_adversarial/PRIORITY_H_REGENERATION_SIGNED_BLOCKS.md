# Prioritet 1 · Obnova normaliziranog rasta H na novim rekordima

31. 12. 2026. **GLOBAL REGULARITY — OPEN.** [Zadatak za Codex](#zadatak-za-codex) · [Kanonski registar](CANONICAL_CLASS_SUBCLASS_REGISTRY.md)

**Rezultati.** [Neovisni audit, kumulativni odgovor iste sile i preostala nejednakost (G9)](H_SIGNED_BLOCK_SOURCE_AUDIT.md) · [96³, novi povratci i provjere konvergencije](h_regeneration/README.md). Univerzalna ograda (4) ostaje otvorena.

**Pitanje.** Koliko se na sve višim razinama enstrofije može obnoviti $H=Z'/(2Z^2)$ nakon ranog usporavanja? Iz pune neforsirane 3DNS treba ograničiti potpisani doprinos tih obnova prosjeku po novim razinama. Jedna duga faza rasta također može nositi mnoge rekorde. Brojanje promjena predznaka ne ograničava njihovu amplitudu ni trajanje.

## Zadatak za Codex

1. **CORE** neka neovisno provjeri (1)–(4) ispod. Provjeriti faktor $9/4$, početni član, slučajeve $Y=0$ i $H=h_0$, dodire, povratke ispod rekorda i nedovršeni završni interval. Uskladiti polunorme prije usporedbe s drugim dokumentima.
2. **GENESIS** neka napadne (4) na [zajedničkom tenzoru pune sile](MIDDLE_CORE_FULL_SOURCE_JERK_TIME_IBP.md) iz MID-TIME-IBP. Ovdje je $H$ skalar, a vektorski izvor iz tog rada označavamo s $\mathcal H=F_t-\nu\Delta F$. Držati zajedno puni tlak, deformaciju, komutator, difuziju, potpisane povrate i razliku $\Delta_J$. Usporediti izravni račun (1) s računom preko (3). Dokazati uniformnu ogradu ili točno izdvojiti preostali član i klasu na kojoj procjena zapinje. **Bez trošenja ¾D₃ i bez ponovnog pribrajanja iste energije.**
3. **NEMESIS** neka na istoj putanji usporedi integrale iz (1), obnovu na rekordima i izvan njih, povrat svakog pojasa te ostatke bilanci energije i enstrofije. Prvo reproducirati donji primjer. Zatim tražiti puni 3D primjer s povratom unutar dovršenog bloka i pokušati doseći $J=2,4$ uz prostornu i vremensku kontrolu. Otvorene blokove ostaviti otvorenima. Uz dostupna puna polja izračunati i stvarni $R_{\rm fresh}$ s izvornim maskama. Sami pojasni zbrojevi za to nisu dovoljni.
4. **Isporuka.** U registar upisati točan doseg dokaza i neriješeni ostatak. Priložiti ponovljive naredbe, tablicu po blokovima, znakove, pogreške i status svake putanje. Razdvojiti egzaktne identitete, uvjetni kriterij i numerička opažanja.

## 1. Što se mjeri na istoj putanji

Slijedimo [rani signal](EARLY_SIGNAL_GLOBAL_EVENT_CLASSES_AND_JERK_CLOCK.md) i [bilancu prvih dosega](COMMON_RECORD_FRONT_HARMONIC_ENERGY_LEDGER.md). Na glatkom prefiksu od $a$ s $Z>0$ koristimo

$$
E=\tfrac12\|u\|_2^2,\quad Z=\tfrac12\|\omega\|_2^2,\quad
E'=-2\nu Z,\quad Y=Z',\quad F_2=ZY'-2Y^2,\quad H'=\frac{F_2}{2Z^3}.
$$

Neka su $R(t)=\max_{a\le s\le t} Z(s)$, $\rho=\log(R/Z(a))$ i $t_j$ prvi doseg $2^jZ(a)$. Samo na skupu $\mathcal F=\{Z=R,\ Y>0\}$ dobivamo nove razine. Gotovo svuda vrijedi $\rho'=\mathbf 1_{\mathcal F}Y/Z$. Za fiksni $h_0>0$ pišemo $L_X=\log(\max(h_0,X)/h_0)$.

Za dovršeni blok $[t_J,t_{2J}]$, $J=1,2,4,\ldots$, stavimo $b=J\log 2$, $w_J=\min(1,\max(0,2-\rho/b))$ i $\overline L_{X,J}=b^{-1}\int_{t_J}^{t_{2J}}L_X\,d\rho$. Svaki integral s težinom $w_J$ ograničen je na $[a,t_{2J}]$. Kako je $-dw_J=d\rho/b$ unutar bloka i nula drugdje, integracija po dijelovima daje

$$
\overline L_{H,J}
=L_H(a)+\int_{[a,t_{2J}]\cap\{H>h_0\}}
 w_J\,\frac{F_2}{ZY}\,dt. \tag{1}
$$

Na aktivnom skupu $Y>0$. Na pragu vrijedi pravilo lanca gotovo svuda. Doprinosi izvan $\mathcal F$ ostaju u (1) čak i kada $\rho$ miruje. Negativne doprinose zadržati do istog kraja. Ne uvoditi novi početak pri svakom povratu.

## 2. Koja bi ograda bila dovoljna

Na $\mathcal F$ je $d\rho/H=2Z\,dt$ i $H\le h_0 e^{L_H}$. Jensenova nejednakost za $d\rho/b$ stoga daje

$$
E(t_J)-E(t_{2J})\ \ge\ \frac{\nu b}{h_0}\exp(-\overline L_{H,J}). \tag{2}
$$

Dovoljno bi bilo dokazati $\overline L_{H,J}\le \log J+\log(1+\log J)+C$ za sve dovoljno velike blokove s $J=2^m$, uz isti $C$ neovisan o $J$ i završnom rezu. Za $J=2^m$ donja bi cijena tada bila barem $c/(1+m\log 2)$ s $c>0$. Blokovi se ne preklapaju osim na rubovima, pa bi beskonačan niz proturječio konačnoj početnoj energiji. Na proizvoljnom rijetkom podnizu treba zasebno dokazati divergenciju sume. **Ta gornja ograda ostaje otvorena.**

## 3. Veza s preostalim radom srednje jezgre

Preuzimamo oznake iz [rekordnog sata](FIRST_PASSAGE_RECORD_NORMALIZED_WINDOW_CLOCK.md). Za $n=\omega/\sqrt{2Z}$, $\lambda=\|\nabla n\|_2^2$, $\alpha=Y/(2Z)$ i $\mu=\alpha+2\nu\lambda$ vrijedi $A=\mu\sqrt Z/R^{3/2}$. Na $\mathcal F$ imamo $A=H+2\nu\lambda/Z\ge H$, pa je

$$
\Delta_J=\frac1b\int_{t_J}^{t_{2J}}(L_A-L_H)\,d\rho\ge0.
$$

Predznak se ovdje koristi samo na novim razinama. Na $J_R=\{A>h_0\}$ izvorni identitet glasi $(\log A)'=R_{\rm exact}/\mu-\tfrac32\rho'$. Primjenom iste težine na $L_A$ i korištenjem $\int w_J\,d\rho=b+b/2$ slijedi

$$
\overline L_{H,J}
=L_A(a)+\int_{J_R} w_J\frac{R_{\rm exact}}{\mu}\,dt
-\frac94 b+\frac32\int_{J_R^c}w_J\,d\rho-\Delta_J. \tag{3}
$$

Spori dio zadovoljava $\int_{J_R^c} w_J\,d\rho\le h_0 E(a)/\nu$. Za primjenu na $\mathbb R^3$ uzeti fiksni $h_0\ge\mu(a)/Z(a)$ kao u izvornom računu. Primijeniti [razlaganje na stari i svježi dio](MIDDLE_CORE_CAUSAL_THERMAL_RENEWAL_LEDGER.md) samo kao gornju procjenu. Već ograničene pogreške ostaju omeđene jer je $0\le w_J\le1$ za nenegativne majorante. Za pogrešku kontroliranu samo gornjom ogradom svakog prefiksa to slijedi integracijom po dijelovima protiv $-dw_J$.

**Otvoreni dovoljni cilj za srednju jezgru** uz iste maske i konstante jest

$$
\int_{J_R} w_J\frac{R_{\rm fresh}}{\mu}\,dt
-\frac94 b-\Delta_J
\ \le\ \log J+\log(1+\log J)+C. \tag{4}
$$

U (4) koristiti [potpisani oblik](MIDDLE_CORE_HEAT_RATE_SIGNED_LEVERAGE_BRIDGE.md) $R_{\rm fresh}=B_t(f,f)+\ell_t(f)-D_0$ na istoj putanji. Integrabilnost toplinske veličine $Q$ sama ne daje potrebnu ogradu koeficijenta uz $Q$. Jednadžbe (1) i (3) računaju isti prosjek. Zbrajanje njihovih cijena ili zamjena $R_{\rm exact}$ s $R_{\rm fresh}$ unutar jednakosti narušila bi bilancu.

U [MID-TIME-IBP, jednadžbe (2)–(3)](MIDDLE_CORE_FULL_SOURCE_JERK_TIME_IBP.md) rub prethodnog izvora ima ograničenu cijenu. Ako se potvrdi ta procjena na svim prefiksima, u (4) uz prilagodbu konstante možemo koristiti $R_{\mathcal H}=B_t(h,h)+\ell_t(h)-D_0$ za stvarni $h$ iz tog izvoda. Zadržati oba vremenska redoslijeda miješanog rada $\mathcal H_N$ i $\mathcal H_\nu$, istu masku i isti početak prozora. Primijeniti $w_J$ u završnom vremenu $t$. Ne prebacivati je na vremena izvora.

## 4. Referentni periodički pokus za provjeru

Izvor je pokus `DRNAS_simulacija_obnove_pojasa.zip` od 31. 12. 2026., s prostornim prosjecima na $[0,2\pi]^3$. Početno je polje

$$
u_0=(\sin y+0.12\cos z,\ 0.12\sin z,\ \cos x+0.12\cos y).
$$

Neforsirani MAC, centrirani tok, projekcija tlaka u svakoj fazi SSPRK3 i projicirana tangenta za $Y'$. Parametri su $\nu=0.004$, $h_0=0.05$, $T=9$, $\Delta t=0.0125$ na $64^3$ i $96^3$, te $\Delta t=0.00625$ na $96^3$. Zapis svaka četiri koraka. Vrijednosti su interpolacijske procjene iz tablica. Koristiti Hermiteove krivulje za $(Z,Y)$ i $(Y,Y')$ te kubičnu interpolaciju tokova. Za $A$ na novim razinama koristiti $A=H+D/Z^2$ gdje je $D=P-Y$ enstrofijska disipacija.

| Mjera | $64^3$ | $96^3$ | $96^3$ uz pola koraka |
|---|---:|---:|---:|
| Vrijeme ranog maksimuma $H$ | 1,15617 | 1,15590 | 1,15590 |
| Vrijeme drugog udvostručenja | 3,76548 | 3,75415 | 3,75414 |
| Početak povrata u niski pojas | 3,87536 | 3,87078 | 3,87078 |
| Kraj tog povrata | 5,41973 | 5,41678 | 5,41678 |
| Pad $H$ tijekom povrata | 68,43 % | 70,09 % | 70,09 % |
| $\overline L_{H,1}$ | 1,050225 | 1,054430 | 1,054430 |
| $\Delta_1$ | 0,246759 | 0,246640 | 0,246640 |

Na finoj putanji prvi doseg $2Z(a)$ je pri $t=2.074685$. Tijekom povrata $Z/Z(a)$ raste od 4,1584 do 6,0304 dok $H$ pada od 0,076997 do 0,023032. Neto nelinearni primici kinetičke energije po običnom Fourierovu radijusu $\lvert k\rvert$ iznose +0,025408 ispod 2, −0,083369 u rasponu od 2 do ispod 4 te +0,057961 od 4 naviše. To su tri neto salda. Iz njih se ne mogu identificirati pojedinačni putovi prijenosa ni dokazati ponovna upotreba istog donora.

**Povrat počinje poslije završetka bloka $J=1$.** Vrh je oko $6.3794 Z(a)$ pri $t\approx6.184$. Nema trećeg udvostručenja do kraja zapisa. U prvom bloku donja cijena iz (2) iznosi 0,019319, a izmjereni pad energije 0,020168. Na cijelom prozoru ostatak $Z(9)-Z(0)-\int_0^9Y\,dt$ iznosi oko $-1.07\cdot10^{-4}$. Devet udvostručenja u zasebnoj kontroli 2D3C s konstantnim tlakom i drugim pragom ne povećava broj dovršenih blokova ovog 3D pokusa. Univerzalna tvrdnja na $\mathbb R^3$ ostaje otvorena.
