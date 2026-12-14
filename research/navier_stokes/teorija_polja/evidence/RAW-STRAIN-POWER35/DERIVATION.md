# Kontrola pogreške preko simetričnog gradijenta

Radimo na normiranom periodičnom torusu $[0,2\pi]^3$ uz nulti prosjek, bez vanjske sile i s konstantnom viskoznošću $\nu>0$. U svim prostornim integralima mjera je $dx/(2\pi)^3$. Navedene konstante ovise o toj konvenciji. Ovo je dodatna dovoljna procjena uz provjeru HOLDOUT33. Potrebna je stručna revizija prije prihvata kao dokaz.

## 1. Ista referenca i pogreška kroz cijeli interval

Za $A=-\Delta$, $N(w)=-\mathbb P[(w\cdot\nabla)w]$, $f=v_t+\nu Av-N(v)$ i $e=u-v$ vrijedi

$$ e_t+\nu Ae=N(e)+DN(v)[e]-f. $$

Referenca $v$ je kontinuirana i po podintervalima kubična, s polaznim podatkom $v(0)=u(0)$. Rezidual sadrži sve izlaze konvolucije. Upotrebljavaju se isti solenoidalni koeficijenti, ista projekcija, ista vremenska particija i iste Bernsteinove ograde iz [HOLDOUT33](../RAW-HOLDOUT-SEGMENT33/check33.py). Za svaki podinterval vrijedi

$$
a=\|e\|_2,\quad b=\|\nabla e\|_2,\quad D=\|Ae\|_2,\quad
r_0\ge\|f\|_2,\quad r_1\ge\|\nabla f\|_2.
$$

Pišimo $S_w=\operatorname{sym}\nabla w$. Iz omotača $V_k\ge|\widehat v_k|$ uzimamo $g=\tfrac12\sum_k |k|V_k$ i $H=\sum_k |k|^2 V_k$ s vanjskim zaokruživanjem. Za $k\cdot\widehat v_k=0$ simetrični gradijent pojedinog moda ima operatorsku normu $|k||\widehat v_k|/2$ i Frobeniusovu normu $|k||\widehat v_k|/\sqrt 2$. Tako $g$ omeđuje najveću operatorsku normu, $\sqrt2g$ Frobeniusovu, a $H$ omeđuje $\|Av\|_\infty$ i Frobeniusovu normu Hessiana vektorskog polja.

Testiranje s $e$, poništavanje transporta i Poincaré daju $a'\le(g-\nu)a+r_0$. Preuzima se stara ograda $a\le A_i$ kroz cijelu ćeliju. Razlikujemo skalarni $A_i$ od operatora $A$.

## 2. Kubični identitet i miješani član

Za glatko solenoidalno $w$ vrijedi

$$
P(w)=\langle Aw,N(w)\rangle
=\int\omega_w^\top S_w\omega_w
=-\frac43\int\operatorname{tr}(S_w^3).
$$

Prva jednakost s integralom slijedi testiranjem jednadžbe rotora. Za drugu upotrijebimo $B=\nabla w=S_w+\Omega_w$. Budući da je $\operatorname{tr} B=0$, vrijedi $\operatorname{tr} B^3=3\det B$. Integral determinante gradijenta na torusu je nula po Piolinom identitetu. Razvijanjem traga i uvrštavanjem $\Omega_w^2=(\omega_w\omega_w^\top-|\omega_w|^2I)/4$ slijedi tvrdnja. Za kontekst vidi [E. Miller, 1710.05569](https://arxiv.org/abs/1710.05569).

Za simetričnu matricu bez traga $S$ vrijedi $|S^2-\operatorname{tr}(S^2)I/3|_F=|S|_F^2/\sqrt6$, što slijedi iz triju svojstvenih vrijednosti čiji je zbroj nula. Cauchy daje $|\operatorname{tr}S^3|\le |S|_F^3/\sqrt6$.

U razvoju $P(v+\tau e)$ usporedimo koeficijent uz $\tau^2$.

$$
\langle Ae,DN(v)[e]\rangle
=-4\int\operatorname{tr}(S_vS_e^2)-\langle Av,N(e)\rangle .
$$

Vrijedi $\int |S_e|_F^2=b^2/2$. Od $S_e^2$ oduzmemo izotropni dio koji ne doprinosi tragu. Drugi član omeđujemo s $Hab$ iz fizičkog oblika konvekcije. Zajedno dobivamo

$$
|\langle Ae,DN(v)[e]\rangle|\le(2/\sqrt3)g b^2+Hab.
$$

Varijanta **self** zadržava staru ogradu $2gb^2+Hab$ iz gradijentne jednadžbe. Varijanta **joint** koristi upravo izvedenu ogradu. U obje varijante je promijenjena sljedeća procjena samointerakcije pogreške.

## 3. Beskonačna rešetka i samointerakcija

Za $t>0$ vrijedi $\sum_{k\in\mathbb Z^3\setminus\{0\}}e^{-t|k|^2}\le (\pi/t)^{3/2}$. Za $t\ge\pi$ svaki član nakon množenja s $(t/\pi)^{3/2}$ pada, a u $\pi$ je zbroj bez nule najviše $(1+2/19)^3-1<1$ jer je $e^\pi>20$. Za $0<t<\pi$ primijenimo Poissonovu sumaciju na Gaussovu funkciju uključujući nulu i zatim upotrijebimo dokazanu procjenu pri $\pi^2/t$. Oduzimanje nule daje tvrdnju. Integracija uz težinu $t^2e^{-\lambda^2t}/2$ daje

$$
\sum_{k\ne0}(\lambda^2+|k|^2)^{-3}\le\frac{\pi^2}{4\lambda^3}.
$$

Inverzna Hausdorff–Youngova nejednakost za Frobeniusovu normu slijedi interpolacijom trokutne nejednakosti i Parsevala. Zatim težinska Hölderova nejednakost daje

$$
\int |S_e|_F^3 \le \left(\sum_{k\ne0}|\widehat S_e(k)|_F^{3/2}\right)^2
\le \left(\frac{\lambda^2 b^2+D^2}{2}\right)^{3/2}\frac{\pi}{2\lambda^{3/2}}.
$$

Stavimo $\lambda=D/b$ za $b>0$. Prethodni kubični identitet daje

$$
|P(e)|\le \frac{2\pi}{3\sqrt6}\,(bD)^{3/2}\le \frac67(bD)^{3/2}.
$$

Posljednja racionalna ograda slijedi iz $\pi<22/7$. Za $b=0$ lijeva je strana nula. Ne pretpostavlja se konačan frekvencijski nosač nepoznate pogreške.

## 4. Stroga usporedba na svakoj ćeliji

Za $b>0$ vrijedi $x=D/b\ge1$. Na prefiksu na kojem $b<R$ testiranje s $Ae$ daje

$$
b'\le [\gamma g+k(R)]b+H A_i+r_1,\qquad
k(R)=\max_{x\ge1}\{(6/7)R x^{3/2}-\nu x^2\}.
$$

Ovdje je $\gamma=2$ ili gornja racionalna aproksimacija $2/\sqrt3$. Za $z=6R/7$ maksimum je $z-\nu$ ako $3z\le4\nu$, inače $27z^4/(256\nu^3)$. Maksimum se provjerava zamjenom $y=\sqrt x$. U nulama $b$ koristi se desna gornja derivacija norme ograničena s $r_1$ kada je $e=0$. Procjena na glatkim prefiksima nastavlja se ćeliju po ćeliju standardnim kriterijem nastavka u $H^1$.

Za $\theta=(\gamma g+k(R))\Delta t$ i ulaz $B$ vrijedi gornja ograda kraja $B e^\theta+\Delta t(HA_i+r_1)(1+e^\theta)/2$ zbog konveksnosti eksponencijale. Rješenje skalarne usporedbe na ćeliji je monotono. Veća vrijednost između ulaza i tako ograđenog kraja mora biti **strogo** manja od $R$. Tada kontinuirani argument isključuje prvi dodir. Odabir probnog $R$ je heuristika. Neuspjeh znači samo da dostupni kandidati nisu dokazali traženu ogradu. Ulaz sljedeće ćelije uvijek je prethodna izlazna ograda.

Dva testa potpisanog rada preuzeta su iz [SEGMENT31](../RAW-DYNAMIC-SPLIT31/check31.py) na istim početnim nazivnicima i strogoj granici $29/250$. Niži prag nije uveden. Uvjet prolaza je potpuna kontrola u 128 od 128 ćelija i oba testa ispod iste granice. Ova konstrukcija ovisi o ranijoj definiciji rada i ispravnosti prethodnih omotača. Ne tvrdi se univerzalna regularnost.
