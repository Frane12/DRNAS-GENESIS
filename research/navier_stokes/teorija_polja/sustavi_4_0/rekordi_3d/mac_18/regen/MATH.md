# Potpisani saldo na istoj MAC putanji

Veza s [globalnom Γ i tlakom](../../../systems_adversarial/GAMMA_MATERIAL_PRESSURE_UNIFIED_TERMINAL_BRANCHES.md) i [preostalim potpisanim članom](../../../systems_adversarial/SIGNED_REMAINDER_LEDGER_GAMMA_AND_PRESSURE.md). Analitička Γ u tim dokumentima uklanja translacijski smjer. Ovdje razlikujemo dvije veličine na periodičkoj rešetki. Koristimo prostorne sredine na kocki stranice $2\pi$. Energetski pragovi s $\mathbb R^3$ ovdje se ne primjenjuju.

## Egzaktno za poludiskretni operator u egzaktnoj aritmetici

Neka je $L$ pozitivni MAC Laplacian, $\Pi$ njegova ortogonalna projekcija na solenoidalna polja, $B$ negativni bilinearni transport te

$$
N=\Pi B(u,u),\quad f=N-\nu Lu,\quad
j=\Pi[B(f,u)+B(u,f)]-\nu Lf.
$$

Ovo zadržava puni Poissonov odgovor tlaka i njegovu derivaciju. Pišemo $U=\langle u,u\rangle$, $Z=\langle u,Lu\rangle$, $A=\|Lu\|^2$, $Y=2\langle Lu,f\rangle$. Budući da je $\langle u,N\rangle=0$, imamo $U'=-2\nu Z$. Iz širenja kvadrata na istom polju slijedi

$$
D_f=\|f\|^2=\|N\|^2-\nu Y-\nu^2 A,\qquad
\Gamma_{\rm lab}=-\langle f,j\rangle/D_f+3\nu Z/U.
$$

Izvorni stupac D u history.csv sadrži $\nu A$. Stupci energy_mean i enstrophy_mean su $U/2$ i $Z/2$. Iz feedback.csv čitamo puni Y i Z. Kao dodatna provjera vrijedi $\|N\|^2-\|N-2\nu Lu\|^2=2\nu Y$. Sve su to načini promatranja iste disipacije.

Za središnje razlike $G_i$ uzmi $r=f+\sum c_iG_i u$ najmanje norme. Rješenje računamo pseudoinverzom Gramove matrice $\langle G_i u,G_j u\rangle$ u njenom numeričkom rasponu (relativni prag $10^{-12}$, rang u CSV-u). Tada $D_r=\|r\|^2\le D_f$. Gdje se projekcija glatko mijenja,

$$
\Gamma_\perp=-\frac{\langle r,j+\sum c_iG_i f\rangle}{D_r}+3\nu Z/U.
$$

Član s $c'_i$ nestaje u radu zbog ortogonalnosti. Središnja razlika nema egzaktno Leibnizovo pravilo. Zato eksplicitno računamo j i $G_i f$, bez identifikacije ove projekcije s kontinuiranom Galilejevom simetrijom. U replay.py stupac lattice_correction prikazuje razliku prema kraćoj formuli koja bi zahtijevala to pravilo. Na numeričkoj promjeni ranga ne zaključujemo diferencijabilnost. Neodređeni nulti smjer nema Γ.

Za $D=D_f$ ili $D_r$ definiramo

$$
I_D(t)=\tfrac32\log[U(0)/U(t)]+\tfrac12\log[D(0)/D(t)].
$$

Diferenciranjem dobivamo $I_D'=\Gamma_D$ na regularnim intervalima uz pozitivan D. Rubna razlika ima smisla i za diskretan niz. U diskretnom vremenu uspoređujemo je s nezavisnom trapeznom sumom trenutačnih stopa. Graf i epizode uzimaju $I_f$ na svakom prihvaćenom koraku. Zasebno vodimo sve pozitivne i negativne priraste. Nule se broje, ne okidaju obrat. Ciklus završava pojavom novog pada nakon oporavka. Zadnji otvoreni dio ostaje u saldu. Uzorkovanje može propustiti dodatne obrate.

## Raspon za projicirani saldo bez snimke brzine

Za sedam disjunktnih Fourierovih pojaseva uzmi $u_b=P_bu$, $m_b=\|u_b\|^2=2E_b$, $z_b=\langle u_b,Lu\rangle$, $F_b=\langle u_b,N\rangle$, $p_b=F_b-\nu z_b$. Prazne pojaseve izostavi. Budući da su $G_i$ antisimetrični i komutiraju s $L,P_b$, svaki $u_b$ i $Lu$ okomiti su na svaki $G_i u$. Stoga $\langle u_b,r\rangle=p_b$ i $\langle Lu,r\rangle=Y/2$. Oduzmi od $Lu$ projekciju na iste pojasevne brzine,

$$
w=Lu-\sum_b(z_b/m_b)u_b,\quad
V=\|w\|^2=A-\sum_b z_b^2/m_b,\quad
J=\langle w,r\rangle=Y/2-\sum_b z_b p_b/m_b.
$$

Besselova nejednakost za međusobno ortogonalne $u_b,w$ i zasebno Cauchy za u daju, za $A>0$,

$$
D_f\ \ge D_r\ \ge B_*=
\max\left\{\frac{\nu^2 Z^2}{U},
\sum_b\frac{p_b^2}{m_b}+\frac{J^2}{V+10^{-3}A}\right\}.
$$

Dodatak u nazivniku samo slabi ogradu za $V>0$. Kada je $V=0$, i $J=0$ pa posljednji član nestaje. Koeficijent je numerički izbor nakon uočene nestabilnosti. Korištenje obaju donjih ograda zbrajanjem bilo bi dvostruko računanje.

Piši $q=D_r/D_f$. Za nesnimljene uzorke $q\in[B_*/D_f,1]$. Na punim snimkama gdje je račun moguć uvrštavamo izmjereni q. Iz

$$
I_r(t)=I_f(t)+\tfrac12\log[q(0)/q(t)]
$$

slijede oba kraja raspona. Donji kraj koristi najmanji početni i najveći završni q. Kod $t=0$ saldo je točno nula. Negativan trenutni znak u jednom sustavu ne prenosi se automatski u drugi. Ako je početni q pozitivan, uniformna donja ograda $I_f$ bila bi dovoljna za donju ogradu $I_r$. Ovdje nije dokazana univerzalna ograda $I_f$.

**Kontratest numeričke stabilnosti.** Izravno dijeljenje za $V>10^{-5}A$ na manjim koracima 1 i 2 vraća prividnu donju ogradu veću od $D_f$ za oko 0,1002 % i 0,0048 %. [Zapis neuspjeha](bounds.json) čuva oba slučaja. Oduzimanje bliskih momenata u mješovitoj preciznosti čini tu primjenu nepouzdanom. Čitač s povećanim nazivnikom provjerava konzistentnost, dopušta samo malu pogrešku zaokruživanja i kod procjene omjera ograničava ga na jedan. To nisu intervalski certifikati.

## Kritična veličina i oznake

$C=\langle u,L^{1/2}u\rangle$, $Q=UZ$, $\kappa=UA/Z^2$, $W=C(1-C^2/Q)$. Za $h=2\pi/N$ koristimo $\ell(k)=2\sqrt{\sum_i\sin^2(k_i h/2)}/h$. Granice pojaseva po $|k|$ su 2, 4, 8, 16, 32, 64. Mod na samoj granici pripada višem pojasu. Ako $a\le\ell\le b$ u pojasu, iz $(\ell-a)(b-\ell)\ge0$ i Cauchyja slijedi

$$
(z_b+abm_b)/(a+b)\le C_b\le\sqrt{m_b z_b}.
$$

Zbroj daje raspon iz zapisa. Dostupne FFT snimke daju izravne izračune C i W. Procjena dosega $2C_0$ koristi marginu $10^{-4}$ oko faktora 2 uz najnepovoljniji početni rub. Ako rezultat nije razlučiv, ostaje neodređen. Z-rekordi su prva opažena stanja preko $2^jZ_0$ uključujući jednakost.

Maska porasta daje 4 za $Q$, 2 za $\sqrt{A/Z}$ i 1 za vrh vrtložnosti. Maska 7 s padom salda označava podudaranje rubnih promjena. Filtriranje zahtijeva nulu na oba ruba za bitovni OR izvornog quality_mask i resolution_flag. Sirovi podaci ostaju u CSV-u. Broj koraka ovisi o vremenskoj mreži pa se navodi i zbroj trajanja. Ove diskretne oznake ne dokazuju kontinuiranu pripadnost klasi, nerealizabilnost povijesti ili nastavak proizvoljne putanje.
