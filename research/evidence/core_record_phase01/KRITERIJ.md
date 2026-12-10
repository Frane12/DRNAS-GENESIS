# Kriterij po rekordima i visokim frekvencijama

Razmatramo glatko rješenje nestlačivih 3D Navier–Stokesovih jednadžbi bez vanjske sile, do mogućeg konačnog vremena prekida $T$. Na $\mathbb R^3$ pretpostavljamo glatke početne podatke konačne energije i enstrofije te opravdanost uobičajenih bilanci do $T$. Na torusu koristimo periodične podatke. Za $Z_0>0$ definiramo

$$
E=\tfrac12\|u\|_2^2,\quad Z=\tfrac12\|\omega\|_2^2=\|S\|_2^2,\quad Q=\|\nabla\omega\|_2^2,\quad
W=\int\omega^T S\omega=-4\int\det S .
$$

Vrijedi $E'=-2\nu Z$ i $Z'=W-\nu Q$. U slučaju $Z_0=0$ nema početne vrtložnosti. Jednakost dvaju izraza za $W$ odnosi se na prostorne integrale. [Identitet i kriterij preko srednje svojstvene vrijednosti, E. Miller](https://doi.org/10.1007/s00205-019-01419-z)

## Koliki dio stvarnog rasta mora doći s visokih frekvencija?

Neka je $H(t)=\max_{0\le s\le t}Z(s)$, $A=\{s:Z(s)=H(s),\ Z'(s)>0\}$ i $L=1+\log_+(Z/Z_0)$, uz vrijednost 1 kad je $Z=0$. Za $\Phi(H)=\log(1+\log(H/Z_0))$ vrijedi gotovo svuda

$$
\frac{d}{dt}\Phi(H)=\mathbf1_A\frac{Z'}{ZL}.
$$

Doista, maksimum glatke funkcije do vremena $t$ lokalno je apsolutno kontinuiran. Raste samo na skupu dodira s funkcijom, a tamo mu se gotovo svuda derivacija podudara s pozitivnom derivacijom funkcije. Izvan $A$ integrande u nastavku uzimamo kao nulu.

Na svakom vremenskom presjeku uzmimo radijalni Fourierov rez

$$
K=K_0 (Z/Z_0)^{1/3}L^{2/3},\qquad S_\ell=P_{|k|\le K}S,\qquad S_h=S-S_\ell.
$$

Fiksiramo $K_0>0$ (u periodičnim pokusima $K_0=2$). Za simetričnu matricu traga nula vrijedi $\operatorname{tr}(S^3)=3\det S$. Cikličnost traga daje točnu razdiobu

$$
W= -4\int\det S_\ell -4\int\operatorname{tr}(S_\ell^2 S_h)
-4\int\operatorname{tr}(S_\ell S_h^2)-4\int\det S_h .
$$

Označimo posljednji član s $W_{hhh}$, a zbroj prva tri s $M$. Apsolutne vrijednosti prva tri člana zajedno ograničene su s $C\|S_\ell\|_\infty Z$, jer obje ortogonalne projekcije imaju $L^2$ normu najviše $\sqrt Z$. Cauchy–Schwarz u Fourierovu prostoru daje $\|S_\ell\|_\infty\le C K^{3/2}\sqrt Z$. Na torusu procjena slijedi prebrojavanjem nenultih modova u kugli, uz konstantu domene. Na rekordima stoga vrijedi

$$
|M|\le C_0 Z^2 L,\qquad C_0=C K_0^{3/2}/\sqrt{Z_0}.
$$

Pokretni rez ovdje se koristi samo u prostornom identitetu u jednom trenutku. Stavimo $r=W_{hhh}-\nu Q$. Na $A$ vrijedi $Z'=[Z']_+=[r+M]_+$. Funkcija pozitivnog dijela je 1-Lipschitzova, pa je $|Z'-[r]_+|\le |M|$. Integriranjem uz energetsku bilancu slijedi

$$
\boxed{\left|\Phi(H(t))-\int_{A\cap[0,t]}\frac{[W_{hhh}-\nu Q]_+}{ZL}\,ds\right|
\le C_0\int_0^t Z\,ds\le \frac{C_0 E(0)}{2\nu}.}
$$

Desna strana ne ovisi o $t<T$. Time je omeđenost maksimalne enstrofije do konačnog $T$ ekvivalentna konačnosti integrala na lijevoj strani pri $t\uparrow T$. Standardni lokalni nastavak u $H^1$ tada produžuje glatko rješenje preko $T$. Otvoreno je dokazati konačnost tog integrala za svaki dopušteni početni podatak. Samo poklapanje dviju veličina na numeričkom intervalu ne daje takvu ogradu.

## Prostorni uvjet dovoljan za konačnost

Na skupu $B_h=\{x:-\det S_h(x)>0\}$ definiramo $z_h=\int_{B_h}|S_h|^2$, $f_h=z_h/Z$ i $V_h=z_h^2/\int_{B_h}|S_h|^4$. Za $z_h=0$ pripadni rad i pokazatelj postavljamo na nulu. Uvijek vrijedi $0\le f_h\le1$. Za svaku simetričnu matricu traga nula vrijedi $4|\det S|\le c_d |S|^3$, gdje je $c_d=4/(3\sqrt6)$ za Frobeniusovu normu. Pri fiksnoj normi ekstremu odgovaraju dvije jednake svojstvene vrijednosti i treća dvostruke suprotne vrijednosti. Cauchy–Schwarz zatim daje

$$
W_{hhh}\le c_d\,z_h^{3/2}/\sqrt{V_h}-4\int(\det S_h)_+.
$$

Definiramo $D_h=f_h^3/(V_h ZL^2)$. Iz prethodnih procjena slijedi $[W_{hhh}-\nu Q]_+/(ZL)\le c_d Z\sqrt{D_h}$. Dovoljno je dokazati $\int_{A\cap[0,T)} Z\sqrt{D_h}\,ds<\infty$. Osobito je dovoljna uniformna ograda za $D_h$ na rekordima jer je $\int_0^T Z\,ds\le E(0)/(2\nu)$. Za primjenu na opće rješenje potrebno je iz dinamike povezati trajanje koncentracije, udio $f_h$ i efektivni volumen $V_h$. Račun s determinantama dopušta dodatno smanjenje zbog suprotnog predznaka deformacije i viskoznosti.

## Što već pokriva prostorna bilanca cijelog polja?

Neka je $d=-4\det S/|S|^2$, s $d=0$ ako $S=0$. Za $b=a ZL$, $a>0$, postavimo $T_b=\int(d-b)_+|S|^2$, $D_-=\int d_-|S|^2$ i $Z_-=\int_{d\le0}|S|^2$. Dio $\int\min(d_+,b)|S|^2$ manji je ili jednak $b(Z-Z_-)$. Zato

$$
Z'\le b Z+[T_b-D_- -bZ_- -\nu Q]_+ .
$$

Ovdje $bZ_-$ mjeri dio dopuštenog rada u područjima koja nemaju pozitivan doprinos rastezanju po determinantnom identitetu. Može se iskoristiti jednom. Referentni pokus uzima $a=1/(2\sqrt{V Z_0})$. Egzaktan fazni par iz [rezultata](README.md) pokazuje da ostatak može biti strogo pozitivan i za glatke podatke. Stoga je za dokaz presudan preostali kumulativni rad na rekordima ili nezavisna ograda koja ga pokriva.

## Granica procjene koja koristi samo početnu energiju

Na $\mathbb R^3$ ne postoji konačan koeficijent $a(E_0,\nu)$ za koji bi $Z'(0)\le a(E_0,\nu)Z_0^2$ vrijedilo za sve glatke podatke zadane pozitivne energije. Uzmimo glatko bezdivergentno kompaktno poduprto polje $w$ s pozitivnim radom $W(w)$. Za konstrukciju krenemo od ovog periodičnog primjera pozitivnog rada i njegova glatkog periodičnog vektorskog potencijala $A$. Biramo glatku nenegativnu kompaktnu odreznu funkciju $\chi$ pozitivnu na nekoj kugli. Polje $\operatorname{curl}(\chi(x/R)A(x))$ daje takav $w$ za dovoljno velik $R$. Nakon dijeljenja s $R^3$ glavni član njegova kubnog rada teži periodičnom prosjeku $W$ po jedinici volumena pomnoženom s $\int\chi^3$, dok svi članovi s derivacijom odrezne funkcije teže nuli.

Stavimo $u_\lambda(x)=\lambda^{3/2}w(\lambda x)$. Kinetička energija ostaje ista, a $Z_0$, $Q_0$ i $W_0$ množe se redom s $\lambda^2$, $\lambda^4$ i $\lambda^{9/2}$. Zato
$$
\frac{Z'(0)}{Z_0^2}=\sqrt\lambda\,\frac{W(w)}{Z(w)^2}-\nu\,\frac{Q(w)}{Z(w)^2}\longrightarrow+\infty .
$$
Ovo je prepreka uniformnoj trenutnoj procjeni te vrste. Energetska bilanca i dalje može ograničiti trajanje takvih događaja. Upravo trajanje ulazi u prethodni integral po rekordima.
