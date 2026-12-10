# Koliko rada treba za novo rušenje rekorda enstrofije?

Razmatramo glatko bezdivergentno rješenje 3D Navier–Stokesovih jednadžbi do mogućeg konačnog vremena prekida $T$. Domenu biramo kao $\mathbb R^3$ uz uobičajenu integrabilnost ili periodičnu kocku. Pišemo $E=\|u\|_2^2/2$, $Z=\|\omega\|_2^2/2=\|S\|_2^2$, $Q=\|\nabla\omega\|_2^2$, $W=\int\omega^T S\omega$ i pretpostavljamo $Z_0>0$. Bez vanjske sile vrijedi $E'=-2\nu Z$, $Z'=W-\nu Q$. U brojčanim izračunima kapaciteta koristimo iste norme po jedinici volumena. Omjeri stopa ostaju isti kad se svi prostorni integrali skaliraju jednako.

## Oduzimanje pada ispod prethodnog rekorda

Neka je $H(t)=\max_{s\le t}Z(s)$. Promatramo blok $I=[a,b]$ uz poznato stanje u $a$. Nije potrebno da $a$ bude lokalni minimum. Gubitak koji najprije treba nadoknaditi iznosi $d_I=\log(H(a)/Z(a))$. Za neforsirano netrivijalno rješenje koristimo blokove sa $Z>0$. Nulto stanje ostaje nulto. Verzija s pomakom opisana je niže. Tada vrijedi

$$
\Delta_I\log H=\left[\sup_{a\le t\le b}\int_a^t\frac{W-\nu Q}{Z}\,ds-d_I\right]_+ .
$$

Ovo slijedi uzimanjem maksimuma od $\log Z(t)-\log Z(a)$ u bloku, uključujući $a$. Deficit se troši samo jednom. Može postojati dugo razdoblje pozitivnog rada koje još ne postavlja rekord.

## Doprinos dovoljno niskih frekvencija ima konačnu ukupnu cijenu

Biramo $K(t)$ kao najveću dijadsku frekvenciju koja ne prelazi $K_0 (Z/Z_0)^{1/3}$, uz fiksni $K_0>0$. Oznake $\ell,h$ predstavljaju ortogonalne radijalne Fourierove projekcije na $|k|\le K$ i $|k|>K$. Definiramo $W_h=\int\omega^T S_h\omega$, s **punom vrtložnošću na oba mjesta**. Tako $W_\ell+W_h=W$. Ovaj visoki rad obuhvaća i interakcije s niskofrekvencijskom vrtložnošću. U prijašnjem je pokusu s determinantama oznaka $W_{hhh}$ podrazumijevala tri visoka faktora.

Fourierov Cauchy–Schwarz daje $\|S_\ell\|_\infty\le C K^{3/2}\sqrt Z$. Na torusu konstanta uključuje normalizaciju kutije, a deformacija nema nulti mod. Stoga

$$
\frac{|W_\ell|}{Z}\le 2\|S_\ell\|_\infty\le C_* Z,\qquad C_*=2C K_0^{3/2}/\sqrt{Z_0}.
$$

Zbroj apsolutnih pogrešaka zamjene rada na **disjunktnim** blokovima ograničen je ukupnom energijom. Za

$$
U_I=\sup_{a\le t\le b}\int_a^t\frac{W_h-\nu Q}{Z}\,ds,\qquad R_I=[U_I-d_I]_+
$$

iz 1-Lipschitzovosti supremuma i pozitivnog dijela dobivamo $|\Delta_I\log H-R_I|\le C_*\int_I Z$. Slijedi, za svaku podjelu $0=t_0<\cdots<t_m=t<T$,

$$
\boxed{\left|\log\frac{H(t)}{H(0)}-\sum_{i=1}^{m}R_{[t_{i-1},t_i]}\right|
\le C_*\int_0^t Z\,ds\le C_* E(0)/(2\nu).}
$$

Za bilo koju fiksnu rastuću podjelu koja iscrpljuje $[0,T)$, konačnost serije $\sum R_I$ ekvivalentna je omeđenosti enstrofije do $T$. Omeđenost $E$ i $Z$ tada omogućuje standardni $H^1$ nastavak. Formula vrijedi i za posljednji nepotpuni blok. Konačnost serije za svakog glatkog početnog podatka ostaje otvorena. Deficit je poznat na početku bloka. Supremum se mjeri tijekom bloka pa sam po sebi ne predviđa sljedeći vrh.

Ako enstrofija stalno postavlja rekorde, svaki početni deficit može biti nula. U tom slučaju račun stvarno zahtijeva ogradu ukupnog pozitivnog viška na sve manjim skalama. Samo dijeljenje na epizode taj slučaj ne rješava.

## Geometrijska gornja ograda koju je moguće računati iz prostornog polja

Neka je $A=\omega\otimes\omega$. Za smjer nenulte frekvencije $n=k/|k|$ pišemo $v=(I-nn^T)\widehat A n$. Ortogonalna projekcija simetričnog tenzora na deformacije nestlačivog polja u toj frekvenciji ima oblik $n\otimes v+v\otimes n$. Označimo tu projekciju s $\Pi_S$. Ona uklanja i skalarni dio tenzora. Definiramo

$$
D_h=\|\,|\nabla|^{-1}P_{>K}\Pi_S(\omega\otimes\omega)\|_2,\qquad
Q_h=\|\nabla\omega_h\|_2^2,\quad Q_\ell=Q-Q_h.
$$

Budući da je $\||\nabla|S_h\|_2^2=Q_h/2$, Cauchy–Schwarz daje $|W_h|\le D_h\sqrt{Q_h/2}$. Stoga

$$
W_h-\nu Q\le \frac{D_h^2}{8\nu}-\nu Q_\ell .
$$

Zamjena $W_h-\nu Q$ ovom gornjom ogradom u definiciji $R_I$ daje dovoljan uvjet nastavka. Za izmjerenu usklađenost $c=W_h/(D_h\sqrt{Q_h/2})$, uz $c=0$ ako je nazivnik nula, vrijedi i uža ograda $c_+^2D_h^2/(8\nu)-\nu Q_\ell$. Prva gornja ograda ne koristi smjer visokofrekvencijske deformacije. Druga zahtijeva neovisnu kontrolu usklađenosti. Moguće je kvantificirati koliko se izgubi svakom procjenom.

Ovo daje i izravno mjerljiv prag. Ako je $M_h=D_h\sqrt{Q_h/2}>0$, definiramo $c_\nu=\nu Q/M_h$. Tada je **točno** $W_h-\nu Q=M_h(c-c_\nu)$. Za $M_h=0$ višak je $-\nu Q$. U obnovi zapisa sudjeluju istodobno raspoloživa amplituda $M_h$, kutna usklađenost $c$, trajanje i prethodni manjak. Za gornju procjenu bez kuta može se ostaviti $M_h-\nu Q$ s izmjerenim $Q_h$ umjesto optimizacije po $Q_h$. Dokaz još treba procjenu iz PDE koja ograničava akumulirani doprinos iznad praga za sve blokove.

Jednostavna univerzalna pretpostavka $W_h\le\nu Q$ ima eksplicitan protuprimjer. Za $v=(-1{,}2\sin z,-4\sin x,-4\sin y-4\sin(x+y))$ na jediničnoj periodičnoj skali vrijede $Z/V=409/25$, $Q/V=1218/25$, $W/V=16$ po izravnoj trigonometrijskoj integraciji. Za $u_0(x)=v(3x)$, $K_0=2$ i $\nu=0{,}02$, sav početni rad dolazi iznad reza, $W_h/V=432>\nu Q/V=78{,}9264$. Ovdje je $V=(2\pi)^3$. Kontinuirano rješenje zadržava strogu nejednakost neki početni vremenski interval. Dodatnu provjeru mnogo koncentriranijeg polja daje programski test.

Na $\mathbb R^3$ ta se prepreka može zadržati čak i pri **fiksnoj početnoj energiji**. Uzmimo glatko, kompaktno poduprto bezdivergentno $w$ s $W(w)>0$, primjerice [lokalizacijom eksplicitnog periodičnog polja](../core_record_phase01/KRITERIJ.md). Skaliranje $u_\lambda(x)=\lambda^{3/2}w(\lambda x)$ čuva energiju, a $Z,Q,W$ množi redom s $\lambda^2,\lambda^4,\lambda^{9/2}$. U početnom trenutku $K\le K_0$ pa Bernsteinova procjena daje $|W_\ell|\le C K_0^{3/2}Z^{3/2}=O(\lambda^3)$. Zato

$$
\frac{W_h(0)-\nu Q(0)}{Z(0)}
=\lambda^{5/2}\frac{W(w)}{Z(w)}
-\nu\lambda^2\frac{Q(w)}{Z(w)}+O(\lambda)
\longrightarrow +\infty.
$$

Fiksirani su $E(0)$, $\nu$ i $K_0$, dok su početna polja različita. Ovo isključuje uniformnu trenutnu ogradu tog neto rada samo iz navedenih triju brojeva. Razvoj jednoga početnog polja i zbroj kroz cijelo njegovo vrijeme ostaju druga tvrdnja.

Ista prepreka ima vremensku verziju na $\mathbb R^3$. Pomnožimo navedeno polje $w$ dovoljno velikom konstantom $A$ da vrijedi $A^3 W(w)>\nu A^2 Q(w)$. Lokalno glatko rješenje tada neko vrijeme povećava $Z$. Možemo izabrati $b>0$ i $r=Z(b)/Z(0)>1$ na tom prvom rastu. Točna simetrija jednadžbe $u_\lambda(x,t)=\lambda u(\lambda x,\lambda^2t)$ čuva viskoznost i daje

$$
\frac{Z_\lambda(b/\lambda^2)}{Z_\lambda(0)}=r,\qquad
E_\lambda(0)-E_\lambda(b/\lambda^2)=
\frac{E(0)-E(b)}{\lambda}.
$$

Dakle za taj fiksni relativni porast $r$ ne postoji strogo pozitivna apsolutna cijena u disipiranoj kinetičkoj energiji koja bi vrijedila neovisno o početnom polju i skali. Ova obitelj ima i različite početne energije. Dokaz za jedan zadani početni tok morao bi povezati uzastopne poraste kroz njegovu vlastitu dinamiku.

## Ako postoji vanjska pobuda

Za dovoljno glatku vanjsku silu $f$ pišemo $J_f=\langle\omega,\nabla\times f\rangle$. U svim logaritmima zamijenimo $Z$ sa $Z+\zeta$ i $H$ sa $H+\zeta$, za fiksno $\zeta>0$. U integrandima nazivnik postaje $Z+\zeta$. Tada $|J_f|/(Z+\zeta)\le\|\nabla\times f\|_2/\sqrt{2\zeta}$, a $|W_\ell|/(Z+\zeta)\le C_*Z$. Za $Z=0$ nulti rad definiramo izravno. Konačan pozitivni rad sile daje

$$
2\nu\int_0^t Z\,ds\le E(0)+\int_0^t[\langle u,f\rangle]_+\,ds .
$$

Stoga dokaz za seriju i dalje vrijedi s dodatnim konačnim članom ako je i $\nabla\times f\in L^1(0,T;L^2)$. Ovo su dovoljni uvjeti za odvajanje vanjskog doprinosa. I dalje treba ograditi unutarnju seriju za tu istu forsiranu putanju. Numerička usporedba ovdje koristi neforsirane putanje.

## Veza s dosadašnjim rezultatima

U [BOUND14](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7592228086) izvor deformacije izvan rekordnih razdoblja prenosi se kroz blokove. Ovdje se zadržava cijeli potpisani prefiks izravnog rada u svakom bloku. Deficit vanjskog rekorda određuje se na njegovu početku. Riječ je o drugom funkcionalu i drukčijoj seriji. Prethodna upozorenja o izgubljenoj memoriji ostaju relevantna. Fourierova procjena koristi standardnu Bernsteinovu nejednakost, a zaključak na konačnom vremenu koristi uobičajeni nastavak pri ograničenoj enstrofiji. [Cheskidov i sur., određivanje modova za 3D NS](https://www.sciencedirect.com/science/article/pii/S0167278915300993) · [Miller, postojanje u prostoru deformacije](https://arxiv.org/abs/1710.05569)
