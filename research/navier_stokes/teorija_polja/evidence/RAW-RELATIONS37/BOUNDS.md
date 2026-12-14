# Kako iz provjere pogreške dobiti predznak ukupne proizvodnje

Radimo na normiranom periodičnom torusu s nultim prosjekom. Vrijede pretpostavke i računske ograde iz [STRAIN-POWER35](../RAW-STRAIN-POWER35/DERIVATION.md) i [STRAIN-ADAPT36](../RAW-STRAIN-ADAPT36/DERIVATION.md). U ovom tekstu $v$ je komadno kubična referenca, $u$ traženo glatko rješenje i $e=u-v$. Simbol $v$ ovdje ne označava visoki sektor iz prethodnog teksta.

## 1. Slobodna konstanta bez promjene tražene veličine

Neka su $D=\|\nabla u\|_2^2=2Z$, $J=\|Au\|_2^2$, $A=-\Delta$, $W_\lambda=Z-\lambda E$ i $\mathcal P(T)=\int_0^T P(t)\,dt$. Za svaku fiksnu $\lambda\ge0$ egzaktno vrijedi

$$
\boxed{\mathcal P(T)=W_\lambda(T)-W_\lambda(0)
+\nu\int_0^T (J-\lambda D)\,dt.}
$$

To je izravna posljedica $Z'=P-\nu J$ i $E'=-\nu D$. Za $\lambda=\rho(0)$ početna vrijednost $W_\lambda(0)$ je nula. Kombinirani izraz može imati bitno manju osjetljivost na pogrešku jer se u njemu pojavljuje $A-\lambda I$. Svaka provjera koristi jednu konstantu od početka do odabranog kraja. Na istom kraju smijemo presjeći sve dobivene intervale. Pri promjenjivoj $\lambda$ u integral bi trebalo dodati $\lambda' E$.

## 2. Završne vrijednosti

Neka su $a,b$ gornje ograde za $\|e\|_2,\|\nabla e\|_2$ u danom trenutku. Definiramo

$$
L_\lambda=\min\{a\|(A-\lambda I)v\|_2,\ b\|A^{-1/2}(A-\lambda I)v\|_2\}.
$$

Razvojem kvadratnog oblika i korištenjem Poincaréove nejednakosti dobijemo

$$
-L_\lambda-\tfrac12(\lambda-1)_+a^2
\le W_\lambda(u)-W_\lambda(v)
\le L_\lambda+\tfrac12 b^2 .
$$

Za $Z$ koristimo $\lambda=0$. Za $E$ koristimo $\tfrac12(\|v\|_2-a)_+^2\le E\le\min(E(0),\tfrac12(\|v\|_2+a)^2)$. Gdje je donja ograda energije pozitivna, za $\rho$ presijecamo izravni interval $Z/E$ s intervalima $\lambda+W_\lambda/E$. Kod negativnih rubova vodimo računa o promjeni smjera pri dijeljenju različitim granicama energije.

## 3. Vremenski integral

Na cijeloj ćeliji neka $a_i,b_i$ omeđuju iste dvije norme. Za $s=|k|^2$ neka je $V_k$ gornja ograda amplitude koeficijenta reference kroz cijelu ćeliju. Razvoj $J-\lambda D$ oko $v$ daje linearni član $2\langle A(A-\lambda I)v,e\rangle$ omeđen po apsolutnoj vrijednosti s

$$
C_i=2\min\left\{
 a_i\sqrt{\sum_k s^2(s-\lambda)^2V_k^2},\
 b_i\sqrt{\sum_k s(s-\lambda)^2V_k^2}
\right\}.
$$

Kvadratni član je $J(e)-\lambda D(e)$. Odozdo ga ograničujemo s $-N_i$ gdje je $N_i=\min\{\lambda^2 a_i^2/4,(\lambda-1)_+ b_i^2\}$. To slijedi iz $s^2-\lambda s\ge-\lambda^2/4$ i $s\ge1$. Odozgo je najviše $J(e)$.

Za donju ogradu $\mathcal P$ koristimo donji rub iz drugog dijela i integral referentnog izraza smanjen za $\nu\sum_i h_i(C_i+N_i)$. Pozitivan rezultat tako se dobiva bez dodatne gornje ograde za integral $J(e)$. Izračun integrala referentnog izraza je egzaktan jer su koeficijenti kvadratnih oblika polinomi vremena stupnja najviše šest.

## 4. Jedna uporaba viskoznosti za gornju ogradu

Uzimamo $0<\theta<1$ i u energetskoj procjeni pogreške ostavljamo $\theta\nu J(e)$ na lijevoj strani. Ostatak $(1-\theta)\nu$ apsorbira samointerakciju iz STRAIN-POWER35. Uz $k_\mu(B)=\max_{x\ge1}[(6/7)B x^{3/2}-\mu x^2]$ dobivamo

$$
\frac12\|\nabla e(T)\|_2^2+\theta\nu\int_0^T J(e)\,dt
\le\sum_i h_i
\left[
\left(\gamma g_i+k_{(1-\theta)\nu}(b_i)\right)_+ b_i^2
+\min(H_i a_i b_i,m_i a_i^2)+r_{1,i}b_i
\right]=R_\theta .
$$

Početna pogreška je nula. Ovdje $m_i$ omeđuje $\|S_{Av}\|_{\infty,\mathrm{op}}$ i razlikuje se od $m=\|u\|_2^2$. Ostale oznake preuzete su iz [izvoda 36](../RAW-STRAIN-ADAPT36/DERIVATION.md). Prethodne ograde $a_i,b_i$ već su dokazane na ovom prefiksu. One se ovdje koriste kao podaci u zasebnoj integriranoj nejednakosti.

Zajednički trošak završnog kvadratnog člana i $\nu\int J(e)$ stoga je najviše $R_\theta/\theta$. Dodatno pribrajanje $b^2/2$ na završetku bilo bi suvišno. Gornja ograda je

$$
W_\lambda(v(T))-W_\lambda(u(0))+L_\lambda(T)
+\nu\int_0^T[J(v)-\lambda D(v)]\,dt
+\nu\sum_i h_i C_i+\min_\theta R_\theta/\theta.
$$

Kod koristi $\lambda\in\{\rho(0)\}\cup\{jK^2/8:0\le j\le24\}$ i $\theta=j/8$ za $1\le j\le7$. Izbor utječe na preciznost. Nema prilagodbe početnog polja ili praga za prolaz.

## 5. Što se može očitati

Kada su $\mathcal P(T)>0$ i $Z(T)<Z(0)$, udio viskoznog gubitka enstrofije koji je nadoknađen neto proizvodnjom iznosi

$$
\frac{\mathcal P(T)}{\nu\int_0^T J(t)\,dt}
=\frac{\mathcal P(T)}{Z(0)-Z(T)+\mathcal P(T)}.
$$

Donju granicu daju donji rubovi proizvodnje i završne enstrofije. Gornju daju gornji rubovi. To je omjer integrala od početka do zadanog trenutka. Iz predznaka integrala ne slijedi isti predznak u svakom trenutku.

[bounds.py](bounds.py) prvo obnavlja cijeli prethodni izlaz i traži isti SHA-256. Zatim izračunava nove ograde s racionalnim vanjskim zaokruživanjem. [audit37.py](audit37.py) zasebno računa odabrane donje i gornje granice pomoću sedam točaka Newton–Cotesove kvadrature, izravnih spektralnih težina i 85 decimalnih znamenki. Provjera dijeli dio koda za generiranje reference i polazi od istih omotača pogreške. Ne zamjenjuje stručnu recenziju tih pretpostavki.
