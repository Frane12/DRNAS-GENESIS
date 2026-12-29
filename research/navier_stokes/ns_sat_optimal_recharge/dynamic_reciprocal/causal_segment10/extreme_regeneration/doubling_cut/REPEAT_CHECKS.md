# CORE • neovisni računi i pokušaji pobijanja (22)–(33)

Referenca [00394fe](https://github.com/Frane12/DRNAS-GENESIS/commit/00394fe5cd5b9766fcd18d75631ea2a75a451d5e). Interna revizija iz drugih izraza, bez vanjske recenzije ili formalne certifikacije. Nema novog DNS izračuna.

## 1. Minimalni sat

* Za $|\nabla u|_2^2=Z$ vrijedi $d\ell=2d\,d\tau$ na rastućim rekordima. Neovisna provjera [konstante](CLOCK_GAP.md) ide preko $\nu^3 Z'/Z^3\le 2D_H$. Tada je $\log 2\le2D_H B_j$. Puni sat bi dao slabiju tvrdnju. Za $A_2^{1/4}=3 Z^{3/4}/(64\sqrt{\pi}\nu)$ postiže se maksimum skalarne majorante. Time se ne tvrdi da NS polje zasićuje sve prostorne korake.
* Becknerov faktor je za tri dimenzije i unitarnu konvenciju. Uvijek se primjenjuje na skalar $|S|$. Provjera potencija preko $u_\lambda(x,t)=\lambda u(\lambda x,\lambda^2t)$ daje $Z_\lambda=\lambda Z$, $P_\lambda=\lambda^3P$, $A_{2,\lambda}=\lambda^3A_2$. Sat je invarijantan. Za drugu normalizaciju, koja čuva Z, dvije potencije u dokazu pozitivnosti D su različite.
* U kompaktnosti se gubitak mase isključuje strogim $z^3+(1-z)^3<1$ za $0<z<1$. Zaključak o $L^2$ dobiven je tek za ekstremal. Integriranjem kvadrata Fourierove ograde u (23) ostaje $Z^2\int_0^\infty(r^2+3DZ^2)^{-2}dr$, reda $D^{-3/2}/Z$. Ne postoji pretpostavljena uniformna kinetička norma reskaliranog niza.
* Zasićenje samo u jednom trenutku ne pokreće argument analitičkog nastavka. Potreban je cijeli otvoreni interval, dobiven iz male razlike sata i uniformnog vremena nakon srednjeg kontakta. Nastavak se koristi za granično jako rješenje kojemu je dokazana konačna energija i u kojemu je jednakost analitička. Standardni krajnji kriterij koristi se za to rješenje, bez primjene na izvorni niz.
* Za $K>\log(2)/(2D)+\varepsilon_0$ argument iz (22) nema mehanizam koji bi prisiljavao maksimalnu trenutačnu proizvodnju. Za hipotetsku granu s $Z(t)\le K_0\nu^{3/2}/\sqrt{T_*-t}$ ostaje $N_{4K_0^2}(t_J)=J$ do konačnog početka po [CORE §4](CORE.md). Univerzalna tvrdnja za svaki fiksni K morala bi isključiti i ovu granu.

## 2. Test pozitivne gustoće

* [U (24)](REPETITION.md) faktor $+2ar$ dobiva se i diferenciranjem identiteta $r=\nu k^2(t-t_{\rm old})$ pri fiksnom r. Neovisno, transformacija iste povijesti u novim jedinicama daje argument $q_h-e^{-2h}r$ u (27). Za skalu logaritamski veću za h vrijeme u starim jedinicama pomiče se za $h/\alpha+O_K(h^2)$ samo na zajamčenom pravom prozoru rasta.
* U nastavku s pozitivne kutije koristi se običan kubični polinom. Nošenje predznaka kroz nule jezgre bilo bi pogrešno. Udaljeni argument bira se nakon nastavka polinoma. Za svaku fiksnu točku y i jedan stožac vanjski prosjek $|x\cdot\nabla v|^2$ je najviše $C_{\rm cone}R^{-1}\|\nabla v\|_2^2$. Ovime je izbjegnuta pretpostavka točkastog opadanja $x\cdot\nabla v$. Inverzija kubika radi za sve nenulte V jer su svojstvene vrijednosti diferencijala $|V|^2, |V|^2,3|V|^2$.
* Zasebna provjera (26) za proizvoljno solenoidalno polje s ispravnim tlakom, čak i uz nenulti ostatak $\mathcal R_b=L_bv+bv+\nabla\pi$, glasi
$$
 L_b Q+|\operatorname{curl}v|^2=(v+b y)\cdot\mathcal R_b .
$$
  Lijevo koristi $|\operatorname{curl}v|^2=|\nabla v|^2-\operatorname{tr}((\nabla v)^2)$. Izravna simbolička provjera ispod ima netrivijalan tlak i nenulti ostatak. Za polje iz leme ostatak je nula. U slučaju drukčijeg transporta ili usrednjene jednadžbe ne smije se ukloniti $\mathcal R_b$. U (22) takva bi promjena već prekinula vezu gradijentnog kubika i evolucije, a u (20) identitet s razlikama brzine.
* U (27) se minimizira samo po translaciji i amplitudi. Bliska jednakost na jednoj kutiji nakon odabira drugog udaljenog vrtloga ne bi isključila takvu zamjenu. Potrebna je bliskost u globalnoj normi po y. Ne tvrdi se da su neovisno centrirani udaljeni profili neusporedivi. Ne pretpostavlja se kompaktnost cijelog prostora profila bez translacije.

## 3. Zbroj promjena

Neka se duljina skale promijeni faktorom $e^{ah}$ u k, a fizičko vrijeme u starim jedinicama za h. Promijenimo varijable iz starih u nove prema
$$
 (r,y,z)\mapsto(e^{2ah}(r+h),e^{ah}y,e^{ah}z).
$$
Jakobijan je $e^{8ah}$, a usmjerena pozitivna gustoća p ima faktor $e^{-2ah}$. Za nove momente dobiva se točno faktor $e^{6ah}$ ispred povučenog testa, neovisno o položaju nula p. Derivacija daje upravo [(28)](SWITCHES.md). U (31) je dodatni $3\alpha$ samo od brojenja fizičkih centara. Izostavljanje tog faktora mijenja i predznak mogućeg salda.

Prag odabira $\chi_i$ smije biti izabran nakon što je fiksiran K, jednom za cijelu klasu povijesti. Ne smije se iznova ugađati za budući zapis. Konstrukcija je egzistencijalna. Nisu dobivene računalno ovjerene vrijednosti $h_K,c_K$, $\varepsilon_0$ ni konkretan konačan pokrivač za zadani K. Niti jedan prethodni periodički niz nije upotrijebljen za procjenu tih konstanti. Na arhivu s jednim dovršenim udvostručenjem ne može se ispitati asimptotska učestalost.

## 4. Zašto dekorelacija nije dovoljna

Uzmimo samo kao test algebre pozitivni vektor
$$
 (1+\cos s/2,\ 1-\cos s/2,\ 1+\sin s/2,\ 1-\sin s/2).
$$
Njegova normalizirana korelacija ima manjak $(1-\cos h)/9$. Za $L=1/2+\sin s/4$, $g=(\cos s-1/2)_+^2$ vrijedi $L'>1/8$ na $g>0$, a kroz svaki puni period
$$
 \int gL'=-\int Lg'=\frac{3\sqrt3}{16}-\frac{\pi}{12}>0.
$$
Ista algebra ostaje uz širenje mjere centara ako se g pomnoži s glatkom gustoćom $\psi(kX_0)$ jediničnog integrala po varijabli $kX_0$. Tada se prostorno integrirani faktor od derivacije $\psi$ poništi s $3\alpha$. Zbroj raste linearno u broju perioda uz strogu lokalnu promjenu i ograničene krajeve. Ovo je test nedostatnosti tih dvaju svojstava. Nije konstrukcija povijesti koja zadovoljava (20), (24) ili sustav NS.

## 5. Ponavljanje

U ovoj mapi uz Python 3.12, NumPy 2.3.5 i SymPy 1.14.0 pokrenuti

~~~bash
python check_repeat.py
python verify.py
~~~

[Izvršivi račun](check_repeat.py) · [Rezultati](repeat_checks.json). Prvi test računa konstante iz radijalnih integrala i kubik početnog polinoma. Drugi provjerava Poissona i identitet s ostatkom na polju $(\sin x\cos y\cos z,-\cos x\sin y\cos z,0)$ s tlakom $(\cos2x+\cos2y)(2+\cos2z)/16$. Treći diferencira prenesene čvorove u sedam dimenzija. Četvrti integrira dvije fronte aktivacije i dva nepotpuna reza. Zadnji računa periodički skalarni primjer. Najveće apsolutno odstupanje u testu momenata iznosi $1.96\cdot10^{-12}$, u provjeri ruba $1.67\cdot10^{-16}$. Izostavljanje prostornog faktora daje najmanje $0.00768$ pogreške na testiranim rezovima. Brojčane kontrole nisu dokaz kompaktnosti ili univerzalne gornje ograde.
