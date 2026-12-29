# GENESIS • potpisani zbroj promjena do jednog reza

[Polazište (20)](INCREMENTS.md) · [Krutost i korelacija](REPETITION.md) · [Provjere](REPEAT_CHECKS.md)

Uz iste oznake kao u (24), promjene na brzim rekordima mogu se mjeriti **konačnim brojem prostornih i vremenskih integrala pozitivnog dijela** iz (20). Koristimo mjere u fizičkom vremenu i $ds=\nu k^2dt$. Nema dijeljenja sa $Z'$. Skup testova ovisi o K, a odabir je egzistencijalan. U ovoj bilješci X₀ je fizički centar koji se ne pomiče pri deriviranju. Svi integrali po centrima su na $\mathbb R^3$.

## 1. Kako odabrati test bez poznavanja budućeg rekorda

Odaberimo otvorenu kutiju iz §1 [dokaza (27)](REPETITION.md), unutar $\mathcal D$, na kojoj je $\nabla H_r(z)=c(r,z)z$, $c$ stalnog nenultog predznaka. Umjesto f na toj kutiji ekvivalentno testiramo
$$
 p=\frac{2f}{|c|}=[-\operatorname{sgn}(c)\,z\cdot\delta_z V\,|\delta_z V|^2]_+,
 \quad M_\varphi=\int\varphi(r,y,z)p(r,y,z)\,dr\,dy\,dz .
$$
Za glatke testove kompaktnog nosača u kutiji imamo neposredno
$$
 (M_\varphi)'=M_{\mathcal T_\alpha\varphi},\quad
 \mathcal T_a=(1+2ar)\partial_r+a(y\cdot\nabla_y+z\cdot\nabla_z+6).    \tag{28}
$$
Crtica je derivacija po s. Iz (24) za $c=0$ u oznaci brzine translacije slijedi $\partial_s p=-(1+2\alpha r)\partial_r p-\alpha(y\cdot\nabla_y+z\cdot\nabla_z+2)p$. Faktor 2 je $3-1$ zbog linearnog faktora z u p. Prijenos derivacija na test daje $2+3+3-2=6$. Pozitivni dio zadovoljava istu transportnu jednadžbu gotovo svuda. Može se također izvesti konačnom zamjenom varijabli u integralu, bez deriviranja nultog skupa. U (28) se za kandidata a računa trenutna stopa, a ne derivacija samog a.

Za svaku graničnu povijest centriranu po §1 odaberimo manju kutiju pozitivnosti i glatku $\psi$ pozitivnu u njezinoj unutrašnjosti, nula izvan. Promotrimo promjenu mjere $\psi p/M_\psi$ za moguću brzinu $a\in[\delta,2D_H]$. Moguće derivacije tvore zatvoreni segment potpisanih mjera. Taj segment ne sadrži nulu jer bi tada na otvorenoj kutiji vrijedilo (25) s $\gamma=M_{\mathcal T_a\psi}/M_\psi$. Tu se koristi **puna jednadžba** preko leme iz §2.

Postoji glatki test $0\le\varphi\le\psi$ takav da je kandidatska derivacija omjera $M_\varphi/M_\psi$ strogo pozitivna za sve te brzine. Zaista, u linearnom rasponu dvaju krajeva segmenta glatke funkcije razdvajaju mjere, pa se može strogo odvojiti segment od nule. Obje mjere imaju masu nula, stoga se funkcija koja ih testira može pomaknuti i skalirati u $[0,1]$, zatim pomnožiti s $\psi$. Za praktičan test dovoljno je provjeriti dva kraja segmenta.

Proširimo omjer do $0\le L_i\le1$ tako da se glatko ugasi ispod male pozitivne vrijednosti nazivnika. Na području uporabe ostaje točno $L_i=M_{\varphi_i}/M_{\psi_i}$. Tamo je
$$
 R_i(a)=\frac{M_{\mathcal T_a\varphi_i}M_{\psi_i}
                  -M_{\varphi_i}M_{\mathcal T_a\psi_i}}{M_{\psi_i}^2}.
$$
Odaberimo glatku funkciju $\chi_i\in[0,1]$ momenata koja je 1 na manjoj okolini promatrane povijesti i podržana gdje
$$
 M_{\psi_i}>b_i,\qquad
 R_i(\delta)>b_i,\qquad R_i(2D_H)>b_i
$$
za neko $b_i>0$. Ispod praga nazivnika definirati je s nulom. Svojstvo je otvoreno u lokalnoj topologiji. Kompaktnost iz §1 daje **konačan** pokrivač takvim manjim okolinama. Može se koristiti zatvarač svih centriranih povijesti s uniformnim ogradama i pozitivnom zakrpom iz dokaza, na dovoljno kasnim rekordima. Nije potrebna informacija o budućem maksimumu. Testovi imaju jedinstvene Lipschitzove ograde po s i po centru u jedinicama k, po (28) i glatkoći funkcija momenata.

Na svakom kasnom $S_j$ stoga neki $\chi_i$ iznosi barem $1/2$ na kugli centara polumjera $c_K/k$ kroz fiksno kratko vrijeme nakon tog kontakta. U bilo kojem vremenu
$$
 \sum_i k^3\big|\{X_0:M_{\psi_i}>b_i\}\big|\le C_K.                \tag{29}
$$
Doista, zamjena $Y=k X_0+y$ u integralu po centrima daje za svaki pomak z jednu globalnu $L^3$ normu razlike na kub. Ona je uniformno omeđena s $\|\delta_z V\|_\infty\|\delta_z V\|_2^2$. Nisu potrebne konačna mjera prostora ni pretpostavka o gibanju centara.

## 2. Jedna aktivacija s punim obračunom isključivanja

Krenimo na dovoljno kasnom fiksnom dosegu $s_0$ da su dostupne sve starosti. Ranije etape čine ograničen početak. Neka je
$$
 e(s)=1_{\{s\ge s_0,\ \alpha(s)\ge2\delta\}},\qquad
 b(s)=\frac1h\int_{s-h}^s e(q)\,dq,\qquad
 g_i=b\chi_i .
$$
Vrijeme h ovdje je u jedinicama s. Biramo ga dovoljno kratko za prethodnu kuglu centara i za $\alpha\ge\delta$ na desnom intervalu duljine h iza svakog kontakta s $\alpha\ge2\delta$, po §3 dokaza (27). Zato $b>0$ djeluje samo na rastućim rekordima s $\alpha\ge\delta$. Primjenjuje se isti izbor na svim skalama. Vrijedi $b'=(e(s)-e(s-h))/h$ gotovo svuda. Nema pretpostavke o konačnom broju uključivanja.

Za $S=s(T)$ definirajmo
$$
 A(S)=\int_{s_0}^S k^3\sum_i\int g_i L_i'\,dX_0\,ds.
$$
Sva sparivanja u A su nenegativna. Na nosaču $g_i$ je $L_i'=R_i(\alpha)\ge b_i$. Za donju ogradu zamijenimo b njegovim integralom i promijenimo redoslijed. Za svaki $q\le S-h$ s $e(q)=1$ preko cijelog $[q,q+h]$ vrijedi $\sum_i k^3\int\chi_i L_i'\,dX_0\ge c_K$ po kugli centara. Posljednji odsječeni komad gubi najviše h u mjeri q. Na dovršenoj brzoj etapi iz (2) je $\int e(s)ds\ge\log(2)/(4D_H)$ nakon početnog dijela. Odatle i iz (29)
$$
 c_K N_K(T)-C_K\le A(S)\le C_K\int_{s_0}^S e(s)\,ds
 \le C_K\ell(T).                                                  \tag{30}
$$
Ovo je jedan zbroj iz iste prošlosti, bez ponovnog pokretanja po etapama. Uključuje i brze dijelove sporih etapa.

## 3. Preostala kontrakcija i pogreška točno logaritamskog reda

Neka su
$$
 E(s)=k^3\sum_i\int g_i L_i\,dX_0,\quad
 D(s)=-k^3\sum_i\int L_i\big[b'\chi_i+b\chi_i'+3\alpha b\chi_i\big]\,dX_0 .
$$
D u ovoj bilješci je stopa, različita od varijacijskog broja u (22). Po (28) za $\chi_i'$ su dovoljni isti linearni momenti do drugog reda u derivacijama glatkih testova. Vrijedi
$$
 0\le E\le C_K,\qquad A(S)=E(S)-E(s_0)+\int_{s_0}^S D(s)\,ds.     \tag{31}
$$
$E(s_0)=0$ s našim početkom. Član $-3\alpha b\chi_i$ u stopi dolazi od mjere centara. Njegov znak pogoduje gornjoj ogradi. $b'\chi_i$ vraća obje vremenske fronte, a $b\chi_i'$ uključuje promjenu svih prostornih i vremenskih testova. Za Fubinija i deriviranje pod integralom može se najprije raditi na ograničenim skupovima centara, zatim proći limesom po (29) i uniformnim ogradama derivacija. Između rekorda $b=0$ gotovo svuda i nema rada za ovaj test broja. Ranija polja iz tih vremena ostaju u V. Ovdje nema tvrdnje da izvanrekordni doprinos u (17) iščezava.

Uz $D_-=\max(0,-D)$ stavimo
$$
 \mathcal C_K(T)=\int_{s_0}^{s(T)}
 \left[1_{\{D>1/(1+\ell)\}}D-D_-\right]ds .
$$
Rez se provodi tek nakon zbrajanja svih centara i testova s predznakom. Član izostavljen iz (31) je nenegativan i iznosi najviše $\delta^{-1}\log(1+\ell(T))$ jer se nalazi na $\alpha\ge\delta$. Slijedi
$$
 \boxed{c_K N_K(t_J)\le C_K+\delta^{-1}\log(1+J\log 2)
                   +\mathcal C_K(t_J).}                           \tag{32}
$$
Nema termina koji koristi budućnost iza $t_J$. Nepotpuna aktivacija ostaje u $E(S)$, a u (30) joj je priznat samo dokazani dio. Formula (32) traži gornju ocjenu jednog potpisanog integrala promjene testova. Konstrukcija L koristi lokalni omjer, pa samo ponovno množenje gustoće istim pozitivnim brojem u kutiji ne može proizvesti promjenu L.

**Gdje račun staje.** Iz $|b'|\le 1/h$, (28), (29) i $\alpha\ge\delta$ na nosaču slijedi samo $\mathcal C_K(t_J)\le C_K J$. Na razini reda veličine isto slijedi iz (30)–(31). Za traženi zaključak dovoljno bi bilo $\mathcal C_K(t_J)=O_K(\log(1+J))$ kao jednostrana gornja ocjena. Dovoljnost je bitna jer e može označiti i dio spore etape. Gubitak nastaje kada se za svaku deaktivaciju plaća uniformna konstanta bez ograničenja koliko se često isti omjer ponovno vrati od visoke vrijednosti na nisku. Lokalni smjer iz (28) vrijedi na aktivnoj zakrpi. Izvan nje moguć je povrat. Ni stroga lokalna dekorelacija (27) ni konačan broj testova sami ne isključuju takav slijed.

## 4. Izravna usporedba s potpisanim (20)

Za $\mathcal Y$ iz [izvornog računa](INCREMENTS.md) na rezu $T=t_J$ uzmimo isti početni doseg $s_0$ u oba zbroja. Na uniji $S_j$ imamo $a_K/2\le Y_j(t)\le C_K$ i $2\delta\le\alpha\le2D_H$. Zato je
$$
 \frac{\mathcal Y(t_J)}{C_K}
 \le\int_{s_0}^{s(t_J)}e(s)\,ds\le C_K\mathcal Y(t_J).
$$
Donji dokaz u (30) zapravo daje $A(S)\ge c_K(\int e\,ds-h)$, čak i kad nijedna cijela etapa nije brza. Iz (31) zato slijedi
$$
 \boxed{c_K\mathcal Y(t_J)-C_K\le\int_{s_0}^{s(t_J)}D(s)\,ds
              \le C_K\mathcal Y(t_J)+C_K .}                       \tag{33}
$$
Na logaritamskoj skali tražiti jednostranu gornju ogradu za $\mathcal C_K$ stoga je ekvivalentno traženju te ograde za cijeli potpisani unos $\mathcal Y$. Za $N_K$ je to dovoljan uvjet. U (33) presudno je da se za usporedbu vraća stvarni $Y_j$ s oba predznaka integranda. Sama njegova pozitivna gustoća služila je za prepoznavanje promjene oblika.
