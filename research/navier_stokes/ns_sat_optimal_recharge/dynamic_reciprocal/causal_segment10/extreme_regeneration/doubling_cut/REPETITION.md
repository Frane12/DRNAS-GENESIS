# GENESIS • može li se isti pozitivni unos ponavljati kroz skale?

[Izvorni (20)](INCREMENTS.md) · [Sat i brze etape](CORE.md) · [Strogi razmak](CLOCK_GAP.md) · [Zbroj do istog reza](SWITCHES.md) · [CORE provjere](REPEAT_CHECKS.md)

Radimo na punom neforsiranom 3DNS na $\mathbb R^3$. Fiksiramo $K>0$, $\delta=\log(2)/(4K)$ i $S_j=\mathcal R\cap I_j\cap\{d\ge\delta\}$. Možemo pretpostaviti $\delta\le D_H$ jer je inače maska prazna. Ni $\Gamma$ ni fizički $3D_3/4$ ne ulaze u dokaz.

**Rezultat.** Na svakom dovoljno kasnom $S_j$ prostorno i vremenski razlučeni pozitivni dio iz (20) mora promijeniti oblik pri svakom dovoljno malom pozitivnom pomaku h u $\log X$. Čak i uz optimalnu translaciju i normalizaciju postoji uniformni gubitak korelacije barem $c_K h^2$. To je lokalna tvrdnja u logaritmu skale. Ne isključuje povrat nakon konačnog pomaka niti rotirajuće povrate. Ne vrijedi takav zaključak za sam skalar $Y_j$ integriran po svim varijablama.

## 1. Isti fizički integrand u jedinicama trenutačnog rekorda

Stavimo $k=M/\nu^2$, $ds=\nu k^2dt$, $\alpha=d\ell/ds$. Na rastućim rekordima $\alpha=2d$, drugdje je nula gotovo svuda, pa $0\le\alpha\le 2D_H$. Za fiksni fizički centar X₀ pišemo
$$
 v(y,\sigma)=\frac{u(X_0+y/k,t+\sigma/(\nu k^2))}{\nu k},
 \qquad V_{s,X_0}(r,y)=v(y,-r).
$$
Ovdje je v rješenje u fiksnim jedinicama trenutka t, a V se iznova čita iz iste povijesti pri svakom s. Neka su
$$
 H_r(z)=\Delta^2[(8\pi r)^{-3/2} e^{-|z|^2/(8r)}],\quad
 F[V]=-\tfrac12\nabla H_r(z)\cdot\delta_z V(r,y)|\delta_z V(r,y)|^2,
 \quad f[V]=(F[V])_+ .
$$
Oznaka F u ovoj bilješci označava kubičnu gustoću. Ne mijenjamo prag iz (1). Za $\lambda=k/k_j\in[1,2]$ integral $Y_j$ iz (20) je točno integral F po svim y i po
$$
 \lambda^2\epsilon\le r\le\lambda^2 H,\qquad
 \lambda\rho\le |z|\le\lambda R.
$$
Faktori su $k^8$ iz gradijenta jezgre, $\nu^3 k^3$ iz razlika i $1/(\nu k^8)$ iz triju mjera. Na rekordu je $\nu^4/Z^3=1/(\nu^2 k^3)$. Za izravnu usporedbu uzmimo **fiksnu** domenu $\mathcal D=[\epsilon,4H]\times\{\rho\le |z|\le 2R\}$ u $(r,z)$, uz sve y. Pozitivni dio na njoj ima integral barem $a_K/2$ po (20). Ovo proširenje domene koristi se samo za nenegativni dio.

Za dovoljno kasne rekorde [zaglađivanje iz prošlosti](RENEWAL.md) daje uniformne ograde prostornih i vremenskih derivacija potrebnih na malo većem intervalu starosti. U prošlosti $\|\nabla v\|_2\le1$, $\|v\|_6+\|v\|_\infty\le C$. Za svaki z vrijedi $\|\delta_z V\|_2\le |z|$. Stoga na $\mathcal D$ imamo
$$
 \int |\delta_z V|^2\,dy\,dz\,dr\le C_K,\qquad
 \|f\|_1+\|f\|_\infty+\|f\|_2\le C_K.
$$
Na $S_j$ postoji unutarnja točka s $f\ge c_K>0$. Naime dio s $|\delta_z V|\le\eta$ daje najviše $C_K\eta$ u $L^1$, a ostatak ima mjeru do $C_K/\eta^2$. Tanki rub u $(r,z)$ može se prije toga izostaviti po uniformnoj ogradi integrala po y. Lipschitzova ograda daje i kuglu s pozitivnom masom, pa $\|f\|_2\ge c_K$. Translacijom odaberimo centar X₀ tako da se takva točka nalazi na $y=0$.

Skup tih centriranih povijesti ima kompaktan zatvarač u lokalnoj glatkoj topologiji. Svaki limes je nenulti na pozitivnoj otvorenoj zakrpi i ostaje prostorno realno analitičan. Pri prijelazu u NS jednadžbi $v\cdot\nabla v$ je uniformno u $L^2$, lokalno jako konvergira i zato globalno slabo konvergira u $L^2$. Lerayova projekcija prolazi slabo. Isto vrijedi za tlak u gradijentnom obliku. Kanonski tlak $\pi$ je ograničen jer je Rieszova transformacija produkta $v_i v_j$ u $L^3$, a $\nabla\pi$ ima uniformne više Soboljevljeve ograde. Sve navedene ograde slijede ponovnim pokretanjem na intervalu fiksne duljine u skaliranim jedinicama. Nema pretpostavke da je v u $L^2$ uniformno po rekordima.

## 2. Krutost na jednoj otvorenoj zakrpi pozitivnog unosa

Neka je $a>0$ fiksna brzina promjene logaritma skale po s (u ovom odjeljku a nije palinstrofija), a $c\in\mathbb R^3$ proizvoljna brzina translacije. Trenutačna promjena povijesti s tom brzinom jest
$$
 W=(1+2ar)v_\sigma(y,-r)-a(v+y\cdot\nabla v)(y,-r)+c\cdot\nabla v(y,-r).
                                                                    \tag{24}
$$
Naime $k_s/k=\alpha$, a derivacija fizičkoga ranijeg vremena po s je $(1+2\alpha r)/(\nu k^2)$. Za $c=0$ i $a=\alpha$ izraz je $\partial_s V$ pri fiksnom fizičkom centru. U (24) se kandidat a može mijenjati bez ponovnog rješavanja NS.

**Lema.** Na svakoj otvorenoj kutiji gdje je $F>0$ u nekom od gornjih limesa nemoguće je
$$
 D F[V]W=\gamma F[V]                                               \tag{25}
$$
s konstantnim $\gamma$. Dopušteno je da je kutija proizvoljno mala i da ne obuhvaća $r=0$.

**Rekonstrukcija.** Na kutiji je $\nabla H_r(z)$ nenulti skalarni višekratnik z. Za svaki r iz njezina intervala, nakon dijeljenja tim faktorom i stavljanja $U=\delta_z V,\ B=\delta_z(W-\gamma V/3)$ dobivamo
$$
 z\cdot\big(|U|^2 B+2(U\cdot B)U\big)=0 .
$$
Lijeva je strana analitička u $(y,z)$ pa je identitet globalan u tim varijablama. Analitički se nastavlja polinom, bez nastavka pozitivnog dijela ili dijeljenja na nulama. Za fiksni y pošaljimo $y+z$ u beskonačnost po nizu u bilo kojem uskom stošcu. V teži nuli po $L^6$ i uniformnom kontinuitetu. W uzduž prikladnog niza teži nuli jer $v_\sigma,\nabla v$ pripadaju $L^2$, a sredina $|x\cdot\nabla v|^2$ na prstenu polumjera R je $O(1/R)$. Prvo uzeti proizvoljno uski fiksni stožac, zatim dijagonalno smanjiti otvor. Nakon dijeljenja s $|z|$ dobivamo sve projekcije vektora
$$
 (|V|^2 I+2V\otimes V)(W-\gamma V/3)=0 .
$$
Na skupu $V\ne0$ matrica je pozitivno definitna. Analitičnost daje $W=\gamma V/3$ na cijelom prostoru za svaki r iz intervala.

**Amplituda.** U varijabli $\sigma=-r$, W rješava lineariziranu NS jednadžbu uz v. Doista, to je derivacija točnih rješenja
$$
 e^{-a h}v\big(e^{-a h}y+h c,\ h+e^{-2a h}\sigma\big)
$$
u nuli. Račun se može provesti lokalno s tlakom. Ako je $\gamma\ne0$, uvrštenje $W=\gamma v/3$ i oduzimanje izvorne jednadžbe pokazuje da je $v\cdot\nabla v$ gradijent. Kako je taj produkt u $L^2$, vrijedi $v_\sigma=\Delta v$. Za svaki takav r slijedi, nakon pomaka ishodišta za $c/a$,
$$
 \Delta v=b(v+y\cdot\nabla v)+qv,\quad b=\frac{a}{1+2ar}>0,\quad
 q=\frac{\gamma}{3(1+2ar)}.
$$
Na Fourierovim prstenovima rješenje mora imati oblik $C(\theta)\lambda^{q/b-2}\exp(\lambda^2/(2b))$, $\lambda=|\xi|>0$. To slijedi iz jednodimenzionalne distribucijske jednadžbe po radijusu. Konačna norma gradijenta prisiljava $C=0$, a $L^6$ uklanja ostatak u nuli. To proturječi pozitivnoj zakrpi.

**Puni tlak.** Ako je $\gamma=0$, tada u istom pomaknutom ishodištu
$$
 -\Delta v+(v+b y)\cdot\nabla v+bv+\nabla\pi=0 .
$$
Za $L_b=-\Delta+(v+b y)\cdot\nabla$ i $Q=\pi+|v|^2/2+b\,y\cdot v$ iz Poissonove jednadžbe $-\Delta\pi=\operatorname{tr}((\nabla v)^2)$ dobivamo
$$
 L_b Q=-|\operatorname{curl}v|^2 .                                \tag{26}
$$
Naime $L_b(b y\cdot v)=b|v|^2-b y\cdot\nabla\pi$. Taj član poništava i doprinos linearnog prigušenja i tlačni drift. Kako $Q=O(1+|y|)$, funkcija $Q-\varepsilon |y|^2$ postiže maksimum. Izvan fiksne kugle $L_b|y|^2=-6+2v\cdot y+2b|y|^2>0$, pa je svaki takav maksimum u kugli. U granici $\varepsilon\downarrow0$ i Q postiže globalni maksimum. Jaki princip maksimuma i (26) daju $\operatorname{curl}v=0$. Solenoidalno harmonijsko polje u $L^6$ je nula. Time je lema dokazana bez pretpostavke da se cijela putanja približava stacionarnom profilu.

## 3. Konačna razlika nakon optimalnog pomaka

Za rekordnu razinu $\ell$ označimo s $f_\ell$ gustoću f na prvom dosegu i s $\widehat f_\ell=f_\ell/\|f_\ell\|_2$ njezinu normalizaciju u $L^2(dr\,dy\,dz)$ na gornjoj domeni. Kapa ovdje ne označava Fourierovu transformaciju. Na kontaktu s pozitivnom derivacijom isti se zapis može uzeti u samom kontaktu. Prvi dosezi i takvi kontakti podudaraju se za $d\ell$ gotovo sve razine. Za sve dovoljno kasne kontakte iz $S_j$ i $0<h\le h_K$ vrijedi
$$
 \boxed{1-\sup_{p\in\mathbb R^3}
 \langle\widehat f_\ell,\widehat f_{\ell+h}(r,y+p,z)\rangle
 \ \ge c_K h^2 .}                                                 \tag{27}
$$
Na danom rezu koristimo samo $h$ za koji je sljedeća razina već dosegnuta.

U jedinicama k trenutka t postoji uniformni desni interval strogo rastućih rekorda. Lokalno postojanje iz $\|\nabla v(0)\|_2=1$ daje uniformno vrijeme i ogradu gradijenta. Zaglađivanje i jednadžba omeđuju derivaciju $P(v)-A_2(v)$ na kraćem intervalu. Po $d(t)\ge\delta$ dobivamo $\alpha\ge\delta$ na fiksnom desnom intervalu u s. Ako je $q_h=\nu k^2(t_{\ell+h}-t)$, onda $q_h=h/\alpha(t)+O_K(h^2)$. Nova povijest s istim centrom je
$$
 e^{-h}v(e^{-h}y,q_h-e^{-2h}r).
$$
Zato je $f_{\ell+h}(r,y+p,z)=f_\ell(r,e^{-h}(y+p),z)+O_K(h)$ uniformno, čak i za velike p. Usporedba koristi pomak argumenta z za $O(h)$, vremenski pomak za $O_K(h)$ i Lipschitzov pozitivni dio. Iz zakrpe u §1 slijedi i uniformno pozitivna norma novog f.

Kad (27) ne bi vrijedila, za niz $h_n\downarrow0$ i pomake $p_n$ imali bismo
$$
 \|f_{\ell+h_n}(r,y+p_n,z)-m_n f_\ell(r,y,z)\|_2=o(h_n),\qquad
 m_n=\|f_{\ell+h_n}\|_2/\|f_\ell\|_2 .
$$
Indeks kontakta prešutno ovisi o n. Uzmimo podniz $m_n\to m\in(0,\infty)$. Razlika teži nuli i uniformno unutar domene zbog uniformne Lipschitzove ograde. Uz $T_n y=e^{-h_n}(y+p_n)$ imamo $f_\ell(r,T_n y,z)=m_n f_\ell(r,y,z)+o(1)$.

* Ako $|p_n|\to\infty$, iterirati tu usporedbu na pozitivnoj kugli iz §1, naprijed za $m\ge1$, natrag za $m<1$. Za bilo koji fiksni broj iteracija slike kugle su za velika n disjunktne, volumeni su usporedivi s početnim i na svakoj je vrijednost barem polovica početne donje ograde. To proturječi uniformnoj $L^1$ ogradi.
* Za omeđene pomake limes zadovoljava $f(y+p)=m f(y)$ uz preostale argumente fiksirane. Limes je nenulti i integrabilan po svim varijablama po Fatouu. Integracija daje $m=1$, a periodičnost u smjeru p prisiljava $p=0$.
* Podijelimo razliku na pozitivnoj kutiji s $\lambda_n=h_n+|p_n|+|m_n-1|$. Uzmimo limes omjera $(h_n,p_n,m_n-1)/\lambda_n=(l,c_0,g_0)+o(1)$, $l+|c_0|+|g_0|=1$, te $\alpha(t)\to a\ge2\delta$. Taylorov razvoj na toj kutiji daje $DF[V]\,((l/a)W_{a,0}+c_0\cdot\nabla V)=g_0 F[V]$. Za $l>0$ to je isključeno u §2. Za $l=0$ isti argument rekonstrukcije daje $c_0\cdot\nabla V=(g_0/3)V$. Eksponencijalna ili konstantna vrijednost na cijelom pravcu proturječi opadanju u oba smjera kad $c_0\ne0$. Za $c_0=0$ mora biti i $g_0=0$, što je nemoguće.

Time je (27) dokazano. Lema koristi puni oblik transporta i tlaka. U usrednjenoj Taoovoj jednadžbi s dodatnom solenoidalnom silom f desno u (26) nastao bi i $(v+b y)\cdot f$. Globalna energetska ortogonalnost to ne uklanja. Usto bi se promijenila linearizirana jednadžba.

**Doseg.** Potrebna je promjena gustoće na svakoj kratkoj brzoj grani. Čak ni uniformna zabrana kratkog povratka ne zbraja se kao zabrana duljeg ciklusa. [Zbroj s predznakom](SWITCHES.md) zadržava stvarne promjene kroz sve skale, s obračunom rubova i ponovne aktivacije.
