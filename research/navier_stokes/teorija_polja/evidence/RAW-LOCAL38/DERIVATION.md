# Lokalna bilanca enstrofije i kontrola obrata

Vrijedi na glatkim prefiksima bez vanjske sile na normiranom torusu $[0,2\pi]^3$, uz nultu sredinu i $\nu>0$. Svi integrali znače prostorne prosjeke. Koristimo $A=-\Delta$, $S_u=\operatorname{sym}\nabla u$, $\omega=\nabla\times u$, $N(u)=-\mathbb P((u\cdot\nabla)u)$, $Z=\|\omega\|_2^2/2$, $P=\int\omega^\top S_u\omega$, $J=\|Au\|_2^2$.

## 1. Što se mijenja u odnosu na RELATIONS37

Za bilo koja dva vremena unutar provjerenog prefiksa vrijedi

$$
\int_s^t(P-\nu J)\,d\tau=Z(t)-Z(s).
$$

Ovdje izvodimo ograde za $Z'$ na cijelim podintervalima. Ako je gornja ograda strogo negativna, desna strana je negativna za **svaki** par $s<t$ u tom području. Ovim se ne određuje zasebni predznak $P$.

Referenca $v$ je kontinuirana i po ćelijama kubična, $f=v_t+\nu Av-N(v)$ obuhvaća sve izlaze konvolucije i $e=u-v$. Na svakoj ćeliji koristimo

$$
a\ge\|e\|_2,\qquad b\ge\|\nabla e\|_2,\qquad
r_j\ge\|\nabla^j f\|_2,\qquad
V_j=\sum_k |k|^j v_k^*,\qquad M_j=\sum_k |k|^{2j}(v_k^*)^2,
$$

gdje $v_k^*\ge|\widehat v_k|$ vrijedi na cijeloj ćeliji. Oznaka $\nabla^j$ obuhvaća sve uređene indekse. Koristimo prethodne [ograde deformacije](../RAW-STRAIN-ADAPT36/DERIVATION.md) $\|S_v\|_{\infty,\mathrm{op}}\le g$, $\|S_v\|_{\infty,F}\le\sqrt2 g$, $\|Av\|_\infty\le H$. Za kontrolni primjer izračun $a,b$ počinje nulom i prenosi se s kraja svake ćelije. Kod H05 i H12 ponovno se traži ista kontrolna suma cijelog rezultata ADAPT36.

## 2. Gornja ograda bez kontrole druge derivacije

Iz [kubičnog identiteta](../RAW-STRAIN-POWER35/DERIVATION.md) vrijedi

$$
P(u)=P(v)-4\int\operatorname{tr}(S_v^2S_e+S_v S_e^2)+P(e).
$$

Za simetričnu matricu bez traga $S$ vrijedi $\|\operatorname{dev}(S^2)\|_F=\|S\|_F^2/\sqrt6$. Uz $\|S_e\|_2=\|\nabla e\|_2/\sqrt2$ i analogno za $v$, oba miješana člana zajedno imaju apsolutnu vrijednost najviše

$$
G=\gamma g(\sqrt{M_1}\,b+b^2),\qquad \gamma\ge2/\sqrt3 .
$$

Označimo $B=2\min(\sqrt{M_3}b,\sqrt{M_4}a)$. Tada $|2\langle Av,Ae\rangle|\le B$. Na referenci je $P(v)-\nu J(v)=Z_v'-\langle Av,f\rangle$. Za zadnji član uzimamo $F_0=\sum |k|^2v_k^*f_k^*$ koristeći koeficijente reziduala na svim preklapajućim modovima. Svi modovi reziduala ostaju u $r_j$.

Za $d=\|Ae\|_2$ vrijedi $|P(e)|\le C_s(\|\nabla e\|_2d)^{3/2}$ uz $C_s=6/7$. Maksimizacija po omjeru $d/\|\nabla e\|_2\ge1$ daje

$$
\boxed{Z'\le Z_v'+ F_0+G+\nu B+b^2\max(0,k_\nu(b)),\qquad
k_\nu(b)=\max_{x\ge1}\{C_s b x^{3/2}-\nu x^2\}.}
$$

To je dovoljna provjera pada bez dodatne ograde za $d$. Za $\nabla e=0$ samointerakcija je nula.

## 3. Donja ograda i kontrola $H^2$

Za ukupni gradijent i njegove više derivacije koristimo $C=7/2$ iz [rešetkaste provjere](../RAW-DISSIPATIVE-SEGMENT28/check28.py). Vrijedi $\|e\|_\infty\le C\|Ae\|_2$ te $\|\nabla e\|_\infty\le C\|\nabla Ae\|_2$ primjenom na svaku parcijalnu derivaciju. Za vektorsko ili tenzorsko polje $X$ integracija po dijelovima na $\int|\nabla X|^4$ daje

$$
\|\nabla X\|_4^2\le3\|X\|_\infty\|\Delta X\|_2.
$$

Jedan član sadrži $\Delta X$, druga dva Hessian čija je ukupna norma jednaka normi Laplaciana. Tako je $\|\nabla N(e)\|_2\le4C d^2$.

Primijenimo $A$ na jednadžbu pogreške i testirajmo s $Ae$. U $A(v\cdot\nabla e)$ transport se poništava. Član s $\partial_i v_j\,\partial_{ij}e$ vidi samo simetrični dio gradijenta i doprinosi do $2\sqrt2 g d^2$. Član $(Ae\cdot\nabla)v$ daje do $gd^2$. Preostali članovi sadrže $Av$, Hessian od $v$ i $\nabla Av$. Samointerakcija i viskoznost zajedno su najviše

$$
4Cd^2\|\nabla Ae\|_2-\nu\|\nabla Ae\|_2^2\le49d^4/\nu.
$$

Dijeljenje s $d$ daje

$$
d'\le (1+2\sqrt2)gd+(H+2V_2)b+V_3a+r_2+49d^3/\nu.
$$

Ako je $d\le L$ na cijeloj ćeliji, slijedi

$$
Z'\ge Z_v'-F_0-G-\nu B-C_s(bL)^{3/2}-\nu L^2.
$$

Ujedno $|P-P(v)|\le G+C_s(bL)^{3/2}$ i $-\nu B\le \nu(J-J(v))\le\nu(B+L^2)$. Gornju ogradu iz drugog dijela možemo suziti izostavljanjem negativnog kvadratnog člana i uporabom $C_s(bL)^{3/2}$ za samointerakciju.

Za strogu usporedbu na probnom radijusu $R$ zamjenjujemo $d^3$ s $R^2d$. Usporedba s konstantnim koeficijentima monotona je na ćeliji. Ulaz i gornja ograda kraja moraju biti strogo manji od $R$. Nakon prvog neuspjeha nastavljamo samo s jednostranom procjenom iz drugog dijela. U nulama normi koristi se gornja desna derivacija.

## 4. Zakrivljenost kontrolnog primjera

Neka je $r=\|\nabla^3e\|_2$. Leibnizovo pravilo na sva tri indeksa daje

$$
r'\le 4gr+13Cr^2+6V_2 L+4V_3 b+V_4a+r_3.
$$

Transport s tri derivacije na prenošenom polju nestaje. Tri člana s jednom derivacijom na $v$ i član s tri derivacije na $e$ u $(e\cdot\nabla)v$ koriste kontrakciju sa $S_v$. Ostale binomne težine daju $6,4,1$. Za samointerakciju četiri člana daju $4Cr^2$, dok tri produkta drugih derivacija daju još $9Cr^2$ po prethodnoj nejednakosti s $X=\nabla e$. Viskozni član je nepozitivan. Kao za $d$, probni radijus pretvara kvadratni član u linearni na prefiksu do mogućeg dodira. Neka je $R$ prihvaćena gornja ograda za $r$.

Za $y=u_t-v_t$ iz jednadžbe pogreške slijedi

$$
\|\nabla y\|_2\le Y=\nu R+r_1+2V_1b+V_0L+V_2a+4CL^2.
$$

Pišimo $b_t\ge\|\nabla v_t\|_2$, $g_t\ge\|S_{v_t}\|_{\infty,\mathrm{op}}$ uz Frobeniusovu ogradu $\sqrt2g_t$. Iz $P'=-4\int\operatorname{tr}(S_u^2S_{u_t})$ dobivamo

$$
|P'(u)-P'(v)|\le
\left(\gamma g\sqrt{M_1}+4gb+2bCR/\sqrt6\right)Y
+4gb b_t+\gamma g_t b^2 .
$$

Izraz s $4gb$ pokriva oba miješana produkta $S_vS_e$ i $S_eS_v$. Za član sa $S_e^2S_y$ koristimo $\|S_e\|_{\infty,F}\le CR$. Derivacija skalarnog polinoma $\langle Av,f\rangle$ stupnja najviše devet ograničena je s $162 F_0/h$ po Markovljevoj nejednakosti na intervalu duljine $h$. Dodamo to prethodnom izrazu i dobivamo $B_P$, pogrešku oko $Z_v''+\nu J_v'$. Za $J'=2\langle\nabla Au,\nabla u_t\rangle$ vrijedi

$$
|\nu J'-\nu J_v'|\le B_J=2\nu\left[(\sqrt{M_3}+R)Y+Rb_t\right].
$$

Zato je $Z''\le Z_v''+B_P+B_J$. Sve skalarne polinome ograničavamo Bernsteinovim koeficijentima. Referenca je glatka u unutrašnjosti svake ćelije. Na spojevima se ograde prenose jednostrano po kontinuitetu stvarnog rješenja. Stroga negativnost $Z''$ do vremena 0,018 i negativnost $Z'$ nakon tog vremena do 0,03 daju jedinstven obrat u ispitanom prozoru uz pozitivan početni predznak.

## 5. Doprinos tlaka u bilanci za P′

Iz materijalnih jednadžbi vrtložnosti i deformacije, uz $-\Delta p=\operatorname{tr}((\nabla u)^2)$, slijedi

$$
P'=\|S_u\omega\|_2^2-\int\omega^\top(\nabla^2p)\omega + DP(u)[-\nu Au].
$$

Viskozni doprinos u toj jednadžbi razlikuje se od $\nu J$ u jednadžbi za $Z'$. Na prethodno provjerenom dijelu vrijedi

$$
|DP(u)[-\nu Au]|
\le\gamma\nu(V_1/2+CR)(\sqrt{M_1}+b)(\sqrt{M_3}+R).
$$

Koristimo derivaciju kubičnog identiteta i Fourierovu ogradu za simetrični gradijent reference. Oduzimanjem desne strane od donje ograde za $-P'$ dobivamo donju ogradu za razliku integriranog člana Hessiana tlaka i $\|S_u\omega\|_2^2$. Ovo je bilanca ukupnog prostora u konkretnom toku. Iz nje ne slijedi isti predznak u svakoj točki niti univerzalni mehanizam za proizvoljan tok.

## 6. Što znači postotak usporavanja

U trenutku obrata $t_*$ vrijedi $P(t_*)=\nu J(t_*)$. Za $d_-\le(\nu J)'\le d_+$ na cijelom prethodnom intervalu, uz $d_->0$ i $t_-\le t_*\le t_+$, dobivamo

$$
1-\frac{t_+d_+}{Z'(0)}\le
\frac{P(0)-P(t_*)}{Z'(0)}
\le 1-\frac{t_-d_-}{Z'(0)} .
$$

Taj omjer mjeri udio pada neto stope do nule koji se pripisuje promjeni proizvodnje. Nije postotak disipirane energije.
