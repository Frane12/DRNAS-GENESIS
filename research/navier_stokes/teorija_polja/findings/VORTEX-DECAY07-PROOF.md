# VORTEX-DECAY07 · Konstrukcija konačnog niza rekorda

[Glavni nalaz, pokusi i energetska ograda](VORTEX-DECAY07.md) · 14. prosinca 2026.

**Status.** Analitički izvod za stručnu provjeru. Koristi se standardna lokalna teorija glatkih rješenja. Nema pretpostavke globalne regularnosti. Konstrukcija ne daje beskonačan niz na jednoj putanji.

## Tvrdnja

Neka su zadani viskoznost $\nu_0>0$, energija $E_0>0$, prirodan broj $m\ge1$, faktor $R>1$, dubina pada $0<d<1$, dopušten relativni gubitak $\delta>0$ i vrijeme $T_0>0$. Postoje bezdivergentni početni podaci iz $C_c^\infty(\mathbb R^3)$ s energijom $E_0$ za koje glatko rješenje nestlačivih Navier–Stokesovih jednadžbi bez sile s viskoznošću $\nu_0$ postoji barem do $b_m$ te postoje vremena

$$
0=b_0<a_1<b_1<\cdots<a_m<b_m<T_0
$$

takva da za $j=1,\ldots,m$ vrijedi

$$
Y(a_j)>R\max_{0\le t\le b_{j-1}}Y(t),\qquad
Y(b_j)<dY(a_j),\qquad
E(0)-E(b_m)<\delta E_0.
$$

Ovdje je $Y=\int|\nabla u|^2=\int|\operatorname{curl}u|^2$ i $E=\frac12\int|u|^2$. Vremena $a_j$ su svjedoci rasta. Maksimum na svakom $[b_{j-1},b_j]$ postiže se u unutrašnjosti i ruši prethodni rekord. Može biti i drugih ekstrema. Za $n$ povrataka nakon prvog rekorda dovoljno je uzeti $m=n+1$.

## 1. Periodički prototip

Radimo na torusu perioda $2\pi$ s prostornim sredinama i pomoćnom viskoznošću $\mu>0$. U klasi [Bardosa, Titija i Wiedemanna](https://arxiv.org/abs/1208.2352) uzmimo

$$
U(x,y,z,t)=(e^{-\mu t}\sin y,0,W(x,y,t)),\qquad
W=\sum_{j=1}^m A_j\,\operatorname{Im}\{e^{ik_jx}w_{k_j}(y,t)\}.
$$

Za različite pozitivne cijele $k_j$ i realne $A_j$ to je egzaktno rješenje s konstantnim tlakom ako

$$
\partial_t w_k=\mu(\partial_y^2-k^2)w_k-ik e^{-\mu t}\sin y\,w_k,\qquad w_k(y,0)=1.
$$

Doista, advekcija djeluje samo na $W$ i jednaka je $e^{-\mu t}\sin y\,\partial_xW$. Jednadžbe za različite $k$ ne razmjenjuju energiju. Skalarni produkt s $w_k$ i realni dio daju $\partial_t\|w_k\|_2^2=-2\mu(k^2\|w_k\|_2^2+\|\partial_yw_k\|_2^2)$. Uz normu iz sredine u $y$ ortogonalnost daje

$$
\begin{aligned}
\bar E(t)&=\tfrac14e^{-2\mu t}+\tfrac14\sum_j A_j^2\|w_{k_j}\|_2^2,\\
\bar Y(t)&=\tfrac12e^{-2\mu t}+\tfrac12\sum_j A_j^2(k_j^2\|w_{k_j}\|_2^2+\|\partial_yw_{k_j}\|_2^2).
\end{aligned}
$$

## 2. Kako iz smicanja nastaje vremenski profil

Stavimo $\epsilon=\mu^{1/3}$, $\tau=\epsilon t$, $a(\tau)=(1-e^{-\epsilon^2\tau})/\epsilon^2$ i

$$
w_k=e^{-ika(\tau)\sin y/\epsilon}v,\qquad B=\epsilon\partial_y-ika(\tau)\cos y.
$$

Budući da $a'=e^{-\epsilon^2\tau}$, advekcija se poništi i

$$
\partial_\tau v=(B^2-\epsilon^2k^2)v,\qquad v(0)=1.
$$

Za fiksan $k$ i $0\le\tau\le H<\infty$ vrijedi $a=\tau+O_H(\epsilon^2)$. Kandidat za limes je $v_0=\exp(-k^2\tau^3\cos^2 y/3)$. Za $c=-ika\cos y$ vrijedi $B^2=\epsilon^2\partial_y^2+2\epsilon c\partial_y+\epsilon c_y+c^2$. Zato je ostatak $F=(B^2-\epsilon^2k^2)v_0-\partial_\tau v_0$ uniformno $O_{k,H}(\epsilon)$ u $H^1$.

Neka je $e=v-v_0$. Operator $B$ je koso adjungiran na periodičkim funkcijama. Za jednadžbu pogreške s nulom u početku dobivamo

$$
\tfrac12\partial_\tau\|e\|_2^2+\|Be\|_2^2+\epsilon^2 k^2\|e\|_2^2
=\operatorname{Re}\langle F,e\rangle.
$$

Slijedi $\sup\|e\|_2=O(\epsilon)$ i $\int_0^H\|Be\|_2^2\,d\tau=O(\epsilon^2)$. Deriviranjem jednadžbe u $y$ nastaje komutator $[\partial_y,B^2]e=2q Be+\epsilon q_y e$, gdje je $q=ika\sin y$. Njegova norma u $L^1_\tau L^2_y$ je $O(\epsilon)$ po Cauchy–Schwarzu, kao i norma $F_y$. Ista energetska procjena sada daje $\sup\|e_y\|_2=O(\epsilon)$. Time $Bv\to-ik\tau\cos y\,v_0$ u $L^2_y$ uniformno u $\tau$, a $\epsilon\partial_y w_k=e^{-ika\sin y/\epsilon}Bv$.

Za konačan izbor $k_j,A_j$ tako dobivamo uniformno na svakom kompaktnom intervalu

$$
\epsilon^2\bar Y(\tau/\epsilon)\longrightarrow
F_*(\tau)=\tfrac12\sum_j A_j^2k_j^{2/3}\Psi(k_j^{2/3}\tau),\qquad
\Psi(s)=s^2\left\langle \cos^2y\,e^{-2s^3\cos^2y/3}\right\rangle_y.
$$

Funkcija $\Psi$ je neprekidna, pozitivna za $s>0$ i nula u ishodištu. Iz $xe^{-x}\le1/e$ za $x\ge0$ slijedi $\Psi(s)\le3/(2es)$ za $s>0$. Postoji maksimum $M=\Psi(s_*)>0$ u konačnom $s_*>0$.

## 3. Razdvajanje vrhova i kontrola gubitka

Uzmimo $L=4(R+1)$, cijeli $K>1$, $Q=K^{2/3}$ te

$$
k_j=K^{m-j},\qquad A_j=a_0 L^{(j-1)/2} k_j^{-1/3},\qquad
\tau_j=s_*/k_j^{2/3},\qquad \sigma_j=\sqrt Q\,\tau_j,\qquad \sigma_0=0.
$$

Vrijedi $\tau_j<\sigma_j<\tau_{j+1}$ za $j<m$. U trenutku $\tau_j$ profil je barem $a_0^2 M L^{j-1}/2$. Do vremena $\sigma_{j-1}$ sve komponente s indeksom $\ell\ge j$ imaju argument najviše $s_*/\sqrt Q$ pa zajedno daju $o_K(1)a_0^2$ za fiksne $m,L$. Starije komponente daju najviše

$$
\tfrac12 a_0^2 M\sum_{\ell<j} L^{\ell-1}
<\tfrac12a_0^2 M L^{j-1}/(L-1).
$$

U trenutku $\sigma_j$ argumenti za $\ell\le j$ iznose barem $s_*\sqrt Q$, a oni za $\ell>j$ najviše $s_*/\sqrt Q$. Stoga je $F_*(\sigma_j)/a_0^2\to0$. Odaberemo jedan dovoljno velik $K$ za sve stroge nejednakosti s rezervom. Zatim izaberemo $a_0>0$ tako da je $\sum A_j^2<\delta/6$. Za te fiksne parametre uzmemo $\epsilon$ dovoljno malen da se nejednakosti očuvaju na $[0,\sigma_m]$ pri zamjeni profila s $\epsilon^2\bar Y(\tau/\epsilon)$ i da je $1-e^{-2\epsilon^2\sigma_m}<\delta/6$. Na intervalu do $S=\sigma_m/\epsilon$ vrijedi

$$
\frac{\bar E(0)-\bar E(S)}{\bar E(0)}
\le 1-e^{-2\epsilon^2\sigma_m}+\sum_j A_j^2 <\delta/3.
$$

Taj se prototip sada fiksira. Konstante u nastavku smiju ovisiti o svim njegovim parametrima, uključujući $S$ i $\mu$.

## 4. Prijelaz na cijeli prostor i stvarno rješenje

Množenje periodičke brzine odsječnom funkcijom samo po sebi kvari bezdivergentnost i ostavlja nelinearnu pogrešku u prijelaznom sloju. Zato se lokalizira obitelj egzaktnih rješenja.

Za svaki $\alpha\in[0,1]$ neka $U^{(\alpha)}$ bude periodičko rješenje s podacima $\alpha U(0)$. U točki 1 smicanje se množi s $\alpha$, kao i početni $W$, a koeficijent advekcije također dobiva faktor $\alpha$. Sva ta polja imaju nultu sredinu, konstantan tlak i glatko ovise o $\alpha$ na $[0,S]$. To slijedi i izravno iz jednadžbe za svaki od konačno mnogo modova. Svaka derivacija po parametru zadovoljava istu linearnu parabolnu jednadžbu s glatkim izvorom iz prethodne derivacije. Na kompaktnom intervalu sve potrebne norme omeđene su uniformno po parametru. Za $\alpha=0$ polje je nula.

Uzmimo glatku $\theta(X)$, $0\le\theta\le1$, jednaku jedan na kocki volumena jedan, a nula izvan neznatno veće kocke. Neka je $\xi$ periodička prostorna varijabla. Definiramo

$$
\mathcal A(X,\xi,t)=\operatorname{curl}_\xi(-\Delta_\xi)^{-1}U^{(\theta(X))}(\xi,t),\qquad
V_h(x,t)=\operatorname{curl}_x\big[\mathcal A(hx,x,t)\big].
$$

Inverz se uzima na poljima sredine nula. Kako je $\operatorname{curl}_\xi\mathcal A=U^{(\theta(X))}$, vrijedi

$$
V_h=U^{(\theta(hx))}(x,t)+h(\operatorname{curl}_X\mathcal A)(hx,x,t).
$$

Polje je glatko, kompaktno podržano i bez divergencije. U ostatku $R_h=\partial_t V_h+V_h\cdot\nabla V_h-\mu\Delta V_h$ član reda nula točno iščezava za svaki fiksni $X$. Svaka prostorna derivacija daje $\nabla_\xi+h\nabla_X$. Preostaje konačan zbroj $h^p F_p(hx,x,t)$ s $p\ge1$ i glatkim profilima kompaktnima u $X$ te periodičkima u $\xi$.

### Procjena stabilnosti bez faktora volumena

Za $0<h\le1$ koristimo normu

$$
\|f\|_{B_h}=\|\widehat f\|_{L^1(\mathbb R^3)}+h^{3/2}\|f\|_{H^1(\mathbb R^3)}.
$$

Konstante u ovoj procjeni ne ovise o $h$. Norma je algebarska do stalnog faktora po konvoluciji, $\|f\|_\infty\lesssim\|\widehat f\|_1$ i pravilu deriviranja umnoška. Svaki profil $F(hx,x,t)$ ima uniformno omeđenu normu. Za Fourierov dio razvijemo $F=\sum_\ell F_\ell(X,t)e^{i\ell\cdot\xi}$. Transformacija pojedinog člana je $h^{-3}\widehat F_\ell((\,\cdot-\ell)/h,t)$, pa je norma zbroja najviše $\sum_\ell\|\widehat F_\ell\|_1$. Taj je zbroj konačan uniformno po $t$ zbog glatkoće, fiksne kompaktne potpore u $X$ i brzog pada koeficijenata sa svim potrebnim $X$ derivacijama. Za $H^1$ koristimo volumen potpore $O(h^{-3})$ i omeđene prve derivacije. Stoga za fiksnu $\theta$ vrijedi

$$
\sup_{[0,S]}\|V_h\|_{B_h}\le M_1,\qquad
\sup_{[0,S]}\|R_h\|_{B_h}\le C_1h .
$$

Neka je $u_h$ lokalno glatko rješenje na $\mathbb R^3$ iz podatka $V_h(0)$ s viskoznošću $\mu$. Lerayev projektor $\mathbb P$ ima omeđen simbol, a $e^{\mu t\Delta}\mathbb P\operatorname{div}$ ima operatorsku normu na $B_h$ najviše $C/\sqrt{\mu t}$. Duhamelova formula za razliku s početnom vrijednošću nula i projekcijom ostatka daje za $z(t)=\|u_h(t)-V_h(t)\|_{B_h}$ na intervalu postojanja do $S$

$$
z(t)\le C_2hS+C_\mu\int_0^t\frac{(2M_1+z(r))z(r)}{\sqrt{t-r}}\,dr.
$$

Dok je $z\le1$, koeficijent ispred $z(r)$ je omeđen. Uvrštavanje te ograde još jednom koristi $\int_s^t[(t-r)(r-s)]^{-1/2}\,dr=\pi$. Slijedi $z(t)\le C_Sh+C'_S\int_0^t z(r)\,dr$, odnosno $z\le C''_Sh$ po Gronwallu. Za dovoljno malen $h$ desna je strana manja od $1/2$. Kontinuitet zatvara procjenu. Naime, unutar glatkog intervala norma je kontinuirana jer Fourierovu $L^1$ normu kontrolira $H^2$. Za svaki fiksni $h$ dobivena ograda daje konačan supremum $H^1$ norme. Prema lokalnoj teoriji i kriteriju nastavka u $H^1$ rješenje stoga postoji do $S$.

### Očuvanje strogih nejednakosti

Razlika $h^{3/2}\|u_h-V_h\|_{H^1}=O(h)$ daje $O(h)$ pogrešku za energiju i enstrofiju pomnožene s $h^3$. Vodeći član gradijenta $V_h$ jest $\nabla_\xi U^{(\theta(X))}$. Zamjenom $X=hx$ i usrednjavanjem brzo oscilirajuće varijable dobivamo uniformno u $t\in[0,S]$

$$
h^3(E[u_h](t),Y[u_h](t))\longrightarrow
\int_{\mathbb R^3}
(\bar E[U^{(\theta(X))}](t),\bar Y[U^{(\theta(X))}](t))\,dX .
$$

Za usrednjavanje se svaki nenulti Fourierov član u $\xi$ integrira po dijelovima u $X$ u smjeru njegove frekvencije. Glatkoća i kompaktna potpora daju sumabilnu uniformnu pogrešku. Jedinična kocka daje točno periodičke sredine prototipa. Vanjski sloj doprinosi najviše svojim volumenom puta supremum sredina za $\alpha\in[0,1]$ i $t\in[0,S]$. Prvo izaberemo dovoljno tanak sloj za stroge nejednakosti, zatim dovoljno malen $h$ za tu fiksnu funkciju $\theta$. Uniformna blizina kontrolira i maksimume na cijelim prethodnim intervalima. Relativni gubitak ostaje ispod $\delta$.

## 5. Zadana viskoznost, energija i trajanje

Pišimo $E_h=E[u_h](0)$. Za

$$
D=\frac{\nu_0^2E_h}{\mu^2 E_0},\qquad A=\frac{\nu_0D}{\mu},\qquad
u(x,t)=A u_h(Dx,ADt),\qquad p(x,t)=A^2p_h(Dx,ADt)
$$

izravna zamjena daje viskoznost $\mu A/D=\nu_0$. Energija se množi s $A^2/D^3$, enstrofija s $A^2/D$, pa je početna energija $E_0$ i svi omjeri ostaju isti. Uzimamo $a_j=\tau_j/(\epsilon AD)$ i $b_j=\sigma_j/(\epsilon AD)$. Kako je $E_h\sim c h^{-3}$ uz $c>0$, vrijeme $S/(AD)$ može biti manje od bilo kojeg $T_0>0$. Početna glatkoća, bezdivergentnost i kompaktna potpora očuvane su. Time je izvedena tvrdnja.

**Granica zaključka.** U posljednjem koraku početni $Y$ raste kao pozitivna konstanta puta $h^{-6}$. Nema uniformne kontrole početne enstrofije. Ni granica $m\to\infty$ ni ponavljanje konstrukcije uz ponovno zadavanje podataka ne daju jedno rješenje s beskonačnim nizom rekorda. Za dodatnu kontrolu pri fiksnom početnom $Y$ vrijedi donja ograda u [glavnom nalazu](VORTEX-DECAY07.md).

**Literatura.** C. Bardos, E. S. Titi i E. Wiedemann, [Vanishing viscosity as a selection principle for the Euler equations. The case of 3D shear flow](https://arxiv.org/abs/1208.2352), za klasu smičnih tokova. T. Tao, [Localisation and compactness properties of the Navier–Stokes global regularity problem](https://arxiv.org/abs/1108.1165), za okvir lokalne teorije. Profil, izbor niza i lokalizacija gore izvedeni su kao argument ove bilješke, bez tvrdnje o prvenstvu ili neovisnoj recenziji.
