# Od pune jednadžbe do provjere radijusa

Polazište je [izvod STRAIN-POWER35](../RAW-STRAIN-POWER35/DERIVATION.md) na normiranom torusu $[0,2\pi]^3$, bez sile i s nultom sredinom. Za $A=-\Delta$, $N(w)=-\mathbb P(w\cdot\nabla w)$, referencu $v$ i pogrešku $e=u-v$ vrijedi

$$
f=v_t+\nu Av-N(v),\qquad e_t+\nu Ae=N(e)+DN(v)[e]-f.
$$

Konačan broj modova ograničuje samo referencu. Račun obuhvaća sve izlaze konvolucije reziduala. Nepoznata pogreška može imati beskonačan spektar. U nastavku su $a=\|e\|_2$, $b=\|\nabla e\|_2$, $D=\|Ae\|_2$, $S_w=\operatorname{sym}\nabla w$. Oznake $r_0,r_1$ su gornje ograde za $\|f\|_2,\|\nabla f\|_2$ na cijelom podintervalu. Komadno kubična referenca je kontinuirana. Nema poništavanja pogreške na granicama podintervala.

## 1. Zajednički smjerovi deformacije

Za konjugirani par $k,-k$ pišemo $v_k=p+iq$ uz $p,q\perp k$. Realni doprinos brzini je $2(p\cos\phi-q\sin\phi)$. Ako je $\sigma=\|[p\ q]\|_{\rm op}$, doprinosi ogradi operatorske norme $S_v$ i euklidske norme $Av$ iznose $|k|\sigma$ i $2|k|^2\sigma$. Frobeniusova norma pripadnog simetričnog gradijenta je najviše $\sqrt2 |k|\sigma$.

Za kubik $v_k(s)=\sum_{d=0}^3 c_d s^d$ na $0\le s\le1$ koristimo četiri Bernsteinove kontrole

$$
v_{k,j}=\sum_{d=0}^j \frac{\binom jd}{\binom 3d}c_d.
$$

Svi modovi imaju iste nenegativne Bernsteinove težine sa zbrojem jedan. Za svaku od četiri kontrole procjenjujemo cijelo polje pa uzimamo najveću vrijednost. To vrijedi po konveksnosti norme.

Za fiksnu kontrolu neka su stupci $C_k$ vektorizirane matrice $kp^\top+pk^\top$ i $kq^\top+qk^\top$. Tada je $\operatorname{vec}(S_v)=\sum C_k z_k$ uz $\|z_k\|=1$ i odgovarajuće faze. Za $Av$ stupci su $2|k|^2p,2|k|^2q$. Za $S_{Av}$ oba stupca prvog izraza množimo s $|k|^2$. Nulte matrice preskačemo. Za jedinični testni smjer $y$ i pozitivne težine $w_k$ vrijedi

$$
\left|y^\top\sum C_k z_k\right|^2
\le \left(\sum w_k\right)
y^\top\left(\sum C_k C_k^\top/w_k\right)y.
$$

Ova nejednakost slijedi iz Cauchyjeve nejednakosti. Dopušta sve faze svakog para. Za sve smjerove dovoljna je najveća svojstvena vrijednost jedne simetrične matrice. Nema uzorkovanja prostora u izračunu ograde.

### Cjelobrojna provedba

U [gram.py](gram.py) svi stupci imaju zajednički nazivnik $3Q$ koji se vraća na kraju. Za cjelobrojne stupce $x,y$ težina je cjelobrojna gornja ograda za

$$
\sqrt{\frac{|x|^2+|y|^2+\sqrt{(|x|^2-|y|^2)^2+4(x\cdot y)^2}}{2}}.
$$

Svaki element pojedinog kvocijenta zaokružuje se prema dolje. Ako je $M$ tako zbrojena simetrična matrica dimenzije $d$ i ima $n$ parova, pogreška svakog elementa je najviše $n$, pa je operatorska pogreška najviše $dn$. Zato se dodaje $dn$ na $\operatorname{tr}(M^{16})^{1/16}$. Korijeni se zaokružuju prema gore. Za matricu deformacije bez traga vrijedi $\|S\|_{\rm op}\le\sqrt{2/3}\|S\|_F$. Izabiremo minimum valjanih ograda uz očuvane tri relacije

$$
\|S_v\|_{\infty,\rm op}\le g,\qquad
\|S_v\|_{\infty,F}\le\sqrt 2 g,\qquad
\|Av\|_\infty\le H.
$$

Dodatno je $\|S_{Av}\|_{\infty,\rm op}\le m$. Uža ograda za $H$ ovdje se koristi samo za $Av$. Iz nje ne zaključujemo istu ocjenu za cijeli Hessian.

## 2. Druga ograda miješanog člana

I dalje koristimo $a'\le(g-\nu)a+r_0$. Neka $A_i$ označava gornju ogradu za $a$ tijekom cijelog podintervala. Kubični identitet daje

$$
\langle Ae,DN(v)[e]\rangle
=-4\int\operatorname{tr}(S_vS_e^2)-\langle Av,N(e)\rangle .
$$

Po periodičnosti i $\nabla\cdot e=0$, integracijom po dijelovima dobijemo

$$
\langle Av,N(e)\rangle
=-\int Av\cdot(e\cdot\nabla)e
=\int e^\top S_{Av}e .
$$

Dvije ograde istog izraza daju $|\langle Av,N(e)\rangle|\le\min(Hab,ma^2)$. Prvi član kubičnog identiteta omeđen je s $(2/\sqrt3)g b^2$. Procjena samointerakcije iz prethodnog izvoda glasi $|\langle Ae,N(e)\rangle|\le(6/7)(bD)^{3/2}$. Označimo $C_s=6/7$, $\gamma$ racionalnom gornjom aproksimacijom $2/\sqrt3$ i

$$
L(R)=\gamma g+\max_{x\ge1}\left(C_s R x^{3/2}-\nu x^2\right).
$$

Na dijelu intervala gdje je $b<R$ primjenjuju se istodobno

$$
b'\le L(R)b+H A_i+r_1,\qquad
(b^2)'\le 2L(R)b^2+2(m A_i^2+r_1 R).
$$

Svaka usporedba zasebno koristi cijelu viskoznost. Za ulaz $B$ i duljinu $h$ usporedbe počinju u $B$ i $B^2$. Za konstantni izvor $F$ koristimo gornji kraj $y_0 e^\theta+h F(1+e^\theta)/2$ po konveksnosti eksponencijale. Ovdje je $\theta=hL$ ili $2hL$. Rješenje svake skalarne usporedbe monotono je u tom podintervalu. Zato je dovoljno da manja od dviju završnih ograda, nakon korjenovanja druge, te sam ulaz budu strogo manji od istog $R$. Kontinuitet tada isključuje prvi dodir. Sljedeći korak preuzima dobivenu gornju ogradu. Odabir probnog radijusa može biti nepotpun.

## 3. Kad nijedan stalni radijus ne može proći

Za $3 C_s B\ge 4\nu$ i svaki $R>B$ vrijedi $hL(R)=\alpha+cR^4$ uz

$$
\alpha=h\gamma g,\qquad c=\frac{27h C_s^4}{256\nu^3}.
$$

Obje usporedbe, čak i uz izostavljanje nenegativnih izvora, traže $B e^{\alpha+c R^4}<R$. Maksimum izraza $R^4 e^{-4cR^4}$ na pozitivnoj poluosi je $1/(4ce)$. Nužan uvjet ove provjere je stoga

$$
\boxed{4c B^4 e^{1+4\alpha}<1.}
$$

Za H12 na 320 modova pri ulazu u 15. podinterval dobivamo $B\approx0{,}05257232$. Donja ograda lijeve strane je **2,4783635177**. Račun koristi prvih 19 nenegativnih članova Taylorova razvoja i zaokruživanje prema dolje. Time je isključena svaka vrijednost stalnog $R$ za tu usporedbu s tim ulazom i korakom. Zaključak se odnosi isključivo na odabranu dovoljnu provjeru. Stvarna pogreška može biti mnogo manja od $B$.

## 4. Koji dio povijesti ulazi u završno odstupanje

Usporedba za brzinu u kodu glasi $a_{i+1}=E_i a_i+s_i+\epsilon_i$, pri čemu je $E_i$ gornja aproksimacija $e^{h(g_i-\nu)}$, $s_i=h r_{0,i}(1+E_i)/2$, a $\epsilon_i$ ostatak zaokruživanja izlaza. Iz $a_0=0$ slijedi egzaktni rastav

$$
a_N=\sum_{i=0}^{N-1}(s_i+\epsilon_i)\prod_{j=i+1}^{N-1} E_j.
$$

[diagnose.py](diagnose.py) provjerava jednakost racionalno pa tek nakon toga prikazuje udjele u decimalnom zapisu. Ovo su udjeli u završnom broju skalarne usporedbe. Ne predstavljaju udjele u energiji fluida. Putanja te usporedbe može se izračunati i nakon prestanka kontrole gradijenta. Taj nastavak ima samo dijagnostičku vrijednost.
