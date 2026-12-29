# CORE + GENESIS — prag 12/5 i potpisani višak

Polazište [a5350eb](https://github.com/Frane12/DRNAS-GENESIS/commit/a5350eb7a52cab2751250dc68ba34ecd273b1129) i [bilanca pomičnog praga](COMBINED_THRESHOLD_SIGNED_FALL_RISE_ANCHOR.md).
Za puni neforsirani 3DNS na $\mathbb R^3$, $\nu>0$, koristimo jednu netrivijalnu glatku putanju na svim kompaktnim prefiksima do konačnog T, uz regularnost i integrabilnost kao u [teoremu o rekordima](record_price/README.md).
Rezultat je uvjetna redukcija i gornja ocjena reda $o(\nu^2 X)$ na hipotetskoj grani. Tražena ograda reda $\nu^2\log(1+\log X)$ ostaje otvorena. Rezerva $3D_3/4$ ostaje cijela.

## 1. CORE — kinetički ostatak na proizvoljnom presjeku

Pišemo $U=\|u\|_2^2$, $Z=\|\nabla u\|_2^2$, $A_2=\|\Delta u\|_2^2$, $M=\max_{s\le t} Z(s)$,
$X=M/Z_0$, $Y=1+X$, $z=1+Z/Z_0$, $\ell=\log X$, $w=(1+\ell)^{-1}$.
Na grani neograničenih rekorda $U,Z>0$ do T jer bi postizanje nule dalo trivijalan nastavak. Neka $U_*=\lim_{s\uparrow T}U(s)$.
Iz $Z'\le C_0\nu^{-3} Z^3$ slijedi $(1/Z)'\ge -C_0\nu^{-3}Z$. Za svaki fiksni t i svaki kasniji rekord $t_j$ stoga
$$
 \frac1{Z(t)}\le\frac1{Z(t_j)}+\frac{C_0}{2\nu^4}[U(t)-U(t_j)]
 \longrightarrow \frac{C_0}{2\nu^4}[U(t)-U_*],
$$
jer $U'=-2\nu Z$. Nema uvjeta na smjer kretanja između krajeva. I pri $U_*=0$ vrijedi
$r=U_0/U\le D(z-1)$, $D=C_0U_0 Z_0/(2\nu^4)$ bez dimenzije.

Neka $F=c_1X^{2/5}z+c_2z^{5/4}r^{1/4}$, $B=\bar F=F|_{z\mapsto Y}$ s istim r, a $b,c_1,c_2>0$ imaju dimenziju akceleracije. Uz $a=c_1X^{2/5}Y$, $q=c_2Y^{5/4}r^{1/4}$ imamo $2aq\le a^2+q^2$ i analogno za oba umnoška s b. Stoga
$$
 \frac{(B+b)^2}{F+b}
 \le 3\left[c_1 X^{2/5}Y^2/z+
 \frac{c_2^2\sqrt D}{c_1}\frac{Y^{5/2}}{X^{2/5}\sqrt z}+b\right]
 \le C_{\rm data}\left(\frac{Y^{12/5}}z+\frac{Y^{21/10}}{\sqrt z}\right).
$$
Ovdje $Y\le2X$, $z\le Y$ pa je dovoljan $C_{\rm data}=3(c_1+b+2^{2/5}c_2^2\sqrt D/c_1)$, akceleracija neovisna o završetku. Čak i bez miješanja nazivnika Cauchy daje alternativu $b+c_1X^{2/5}Y^2/z+c_2Y^{5/2}r^{1/4}/z^{5/4}$.

Za $g=|G|>B$ pišemo $L=\log((g+b)/(B+b))$, $d=\log((B+b)/(F+b))$ i $e=G/g$. Tada
$$
 L\ge d/3\iff g+b\ge (B+b)^{4/3}(F+b)^{-1/3},
 \qquad L\ge d\iff g+b\ge (B+b)^2/(F+b).
$$
U prvom slučaju $d-3L\le0$, u drugom $(d-3L)/4\le-L/2$. Na kontaktu $d=0$ oba vrijede odmah. Dakle **12/5 je uniformni gornji eksponent za prag akceleracije** $(B+b)^2/(F+b)-b$ iznad kojega ostaje barem $\nu g L|\nabla e|^2/2$ kočenja. To ne određuje predznak materijalnog izvora. Nema tvrdnje o optimalnosti među NS putanjama.

## 2. GENESIS — razine i oba pomična ruba

Uz $A_{ij}=\partial_j u_i$, $G=Au$, $\mathbb PG=G+\nabla p$ i divergenciju po drugom indeksu,
$$
 (D_t-\nu\Delta)G=-\operatorname{div}T_G,\qquad
 T_G=\nabla p\otimes u+u\otimes\mathbb PG+2\nu AA^\top ,
$$
$$
 \sigma=-e\cdot(\nabla^2p)u-e\cdot A\nabla p-e\cdot AG
 -2\nu e\cdot\sum_k(\partial_k A)\partial_k u .
$$
Doista, $\operatorname{div}\mathbb PG=0$ i $\partial_j A_{jk}=0$ uz sumaciju. Radijalna jednadžba glasi $(D_t-\nu\Delta)g=\sigma-\nu g|\nabla e|^2$ na $g>0$.

Za $S(t,\lambda)=\int(g-\lambda)_+$, $N=\nu g|\nabla e|^2$ i gotovo svaku pozitivnu razinu vrijedi
$$
 C_\lambda=\nu\int_{g=\lambda}|\nabla g|\,d\mathcal H^2,\qquad
 S_t=\int_{g>\lambda}(\sigma-N)-C_\lambda .
$$
Ovo slijedi glatkom konveksnom aproksimacijom i integracijom transporta bez stlačivosti. Koristimo distribucijski oblik kroz kritične razine. Koarea daje točno
$$
 D_{r,F}-D_{r,B}=\int_F^B\frac{C_\lambda}{b+\lambda}\,d\lambda
 =\int \psi(\sigma-N)-(\Delta E)' +v_B-v_F ,
$$
gdje su za prag f
$$
 l_f=[\log((g+b)/(f+b))]_+,\quad
 E_f=\int_f^\infty S(t,\lambda)\frac{d\lambda}{b+\lambda},\quad
 v_f=f'S(t,f)/(b+f),\quad \psi=l_F-l_B,\quad \Delta E=E_F-E_B.
$$
Naime $(\Delta E)'=\int_F^B S_t/(b+\lambda)\,d\lambda+v_B-v_F$. Oba ruba su bitna.
Za sastavnice $f_1,f_2$ od F imamo
$$
 F'=f_1(2\ell'/5+z'/z)+f_2(5z'/(4z)+\nu Z/(2U)).
$$
Za B zamijeniti z s Y i $z'$ s $X'$, pa $B'\ge0$.

Pišimo $D_{r,f}=\nu\int_{g>f}|\nabla g|^2/(b+g)$, $D_{a,f}=\int N l_f$, $D_f=D_{r,f}+D_{a,f}/4$.
Gustoća K je nula do F, u sloju je $\nu|\nabla g|^2/(b+g)+N l_F/4$, a iznad B je
$$
 L\sigma-B'h+(d-3L)N/4,\qquad h=(g-B)/(B+b).
$$
Pri $L\ge d$ ostaje točno
$$
 L(\sigma-N/2)-B'h-(L-d)N/4 .
$$
Čak i tu za nepozitivnost treba $\sigma\le (3-d/L)N/4+B'h/L$. Tlačni Hessian i miješana viskoznost nemaju takvu poznatu usporedbu s promjenom smjera i brzinom praga.

Sada $\psi=d$ iznad B. Zbrajanjem koaree, kutnog dijela sloja i visokog dijela K poništava se $v_B$ i dobiva
$$
 \int K=\int l_F(\sigma-3N/4)-v_F-(\Delta E)'
 = E_B'+D_F.
$$
Druga jednakost koristi $E_f'+D_{r,f}+D_{a,f}=\int l_f\sigma-v_f$, dobivenu istom integracijom do beskonačnosti. Time se vidi gdje pokušaj svođenja na krajeve zapinje. Nakon izdvajanja pohrane ostaje pozitivan $D_F$, a povratak na izvor vraća upravo potpisani rad i $-v_F$. Zamjena $S_t$ nulom ni pri jednakim završnim pragovima nema opravdanje.

## 3. Jedan višak i prijenos na izvorni test

Neka $\langle f\rangle_t=\int_0^t w(s)\int_{\mathbb R^3} f(x,s)\,dx\,ds$,
$V_*=\nu\sqrt{Z_0/U_0}$, $H_*=V_*g^{3/2}/\sqrt Z$, $m=\min(K_+,H_*)$, $R=K-m$. Točno $R=(K-H_*)_+-K_-$, gdje $K_-=\max(-K,0)$. Dakle negativni dio ostaje cijeli. Soboljev i Hölder daju $\|G\|_{3/2}\le\|u\|_6\|\nabla u\|_2\le CZ$, pa
$$
 0\le P_m=\langle m\rangle_t\le C V_*\int_0^t Z\,ds
 \le C V_* U_0/(2\nu).
$$
$V_*$ je brzina, $H_*$ ima dimenziju akceleracije po vremenu, a $P_m$ dimenziju $\nu^2$.

Definirajmo
$$
 \mathcal P_f=w(t)E_f(t)-\int_0^t E_f\,dw+\int_0^t wD_f\,ds .
$$
Kako je $dw=-w^2\,d\ell$ podržan na $Z=M$ gdje $\Delta E=0$, a $\Delta E(0)=0$,
$$
 \boxed{\mathcal P_F=E_F(0)+\langle R\rangle_t+P_m+w(t)\Delta E(t).}
$$
Na nepotpunom povratku posljednji član ostaje. Nikakvo ponovno pokretanje bilance nije potrebno.

Za izvorne maske [SIGNED](record_price/SIGNED.md) neka $B_F=\nabla(e l_F)$,
$T_e=T_G-T_l-M_b$ i
$$
 J_F=\int_0^t w\left(\int T_e:B_F-3D_{a,F}/4-v_F\right)ds .
$$
Tada $J_F=\mathcal P_F-E_F(0)-\langle(T_l+M_b):B_F\rangle_t$. Uz
$A_w=\int_0^t w\|T_l\|_2^2/(\nu b)\,ds$ i $C_w=\langle|M_b:B_F|\rangle_t$ vrijedi
$$
 \boxed{|J_F-\langle R\rangle_t-P_m-w(t)\Delta E(t)|
 \le 2\sqrt{A_w\mathcal P_F}+C_w .}
$$
Doista, $B_F=W_F\nabla G$ s radijalnom svojstvenom vrijednosti $1_{g>F}/(g+b)$ i poprečnom $l_F/g$ (nula pri $g=0$). Stoga $0\le W_F\le I/b$ i Cauchy daje pod korijenom $A_w\int w(D_{r,F}+D_{a,F})\le4A_w\mathcal P_F$. Izvorne pojedinačne ocjene srednjih članova vrijede jer $|B_F|\le|B_0|$ za gradijent testa pri nultom pragu. Obje cijene su ograničene prema [prijenosu](page235/TRANSFER.md). Nema drugog trošenja disipacije.

Neka $\Lambda=\log(1+\ell)$. Na rekordnim završecima $\Delta E=0$, pa gornja ocjena $\langle R\rangle_t/\nu^2\le c\Lambda+O(1)$ daje $J_F/\nu^2\le c\Lambda+O(\sqrt{1+\Lambda})$ za fiksne podatke, T i konačan $c\ge0$. Uz prvotnu donju ogradu s koeficijentom $c_0$ treba $c<c_0$.

**Provjera jače nužnosti.** U [dokazu o rekordima](record_price/README.md) na rastućim rekordima $H=bX^{3/2}(1+\ell)\sqrt r$ zadovoljava $F/H\lesssim (X^{-1/10}r^{-1/2}+X^{-1/4}r^{-1/4})/(1+\ell)$. Dakle cijena pri F dominira onom pri H na kasnim rekordima. Ključna dihotomija za $a=\nu^4A_2/Z^3$ koristi samo prošlost. Pri $a\ge\delta$ skaliranje s $k=Z/\nu^2$ daje jediničnu ogradu gradijenta na prethodnom jediničnom intervalu. Analitička kompaktnost i nenulti profil iz $\|G_{\rm scaled}\|_2^2\ge\delta$ uz omeđen $L^{3/2}$ daju kutnu cijenu iz (2) tog dokaza. Zaista, nestajanje te cijene prisililo bi fiksni pravac akceleracije najprije na kugli pa analitički svuda. Transverzalna brzina bila bi konstantna duž potpunih stacionarnih krivulja, stoga nula zbog opadanja Lipschitzova $L^6$ profila u beskonačnosti. Tada nestaje i akceleracija po nestlačivosti. Logaritamski faktor na toj visokoj razini daje cijenu barem $c_\delta\nu^2\ell\,\ell'$.

Ako je neponderirana cijena $O(\nu^2\ell(t))$ duž niza, na zadnjoj polovini rekordnih razina dio $a\ge\delta$ zato nosi samo $O_\delta(1)$ mjere $d\ell$. Dio $a<\delta$ po (1) istog dokaza nosi najviše $o(\ell(t))+C\delta^{1/4}O(\ell(t))$ jer se pogreška $O((1+\ell)Z)$ integrira razdvajanjem konačnog početka i repa s proizvoljno malim $\int Z$. Izbor malog fiksnog $\delta$ proturječi masi $\ell(t)/2$. Faktor $1/4$ ne mijenja divergenciju. Za $Q=\int_0^t D_F$ slijedi $Q/(\nu^2\ell)\to\infty$. Integriranjem $w\,dQ$ po dijelovima i usporedbom $Q\ge N_0\nu^2\ell$ na repu za proizvoljan $N_0$ dobiva se $\int w\,dQ\ge N_0\nu^2\Lambda-O_{N_0}(1)$. Pozitivnost pohrane i gornja pogreška potvrđuju [SIGNED](record_price/SIGNED.md). Na neograničenim rekordima i $\langle R\rangle_t/(\nu^2\Lambda)\to+\infty$ uvjetno na postojanje takve grane. Zato bi bilo koji konačan vodeći koeficijent na podnizu isključio granu.

## 4. Potpisana gornja procjena bez varijacije F

Uzmimo pomoćni donji prag $f=c_1X^{2/5}+c_2 r^{1/4}\le F$ koji je monoton. On ne mijenja definiciju R. Iz $\mathcal P_f\ge\mathcal P_F$ slijedi preciznija formula
$$
 \langle R\rangle_t=E_f(0)-E_F(0)
 +\langle l_f(\sigma-3N/4)\rangle_t-\int_0^t wv_f\,ds
 -(\mathcal P_f-\mathcal P_F)-P_m-w(t)\Delta E(t).
$$
Svi oduzeti članovi nakon kontrakcije su nenegativni. Ovo je druga formulacija iste prepreke koja izbjegava grubu ocjenu negativne varijacije Z. Za kvantitativnu ogradu dovoljno je ocijeniti kontrakciju odozgo.

Na svim kasnim presjecima, uključujući padove, $g_\infty=\|G\|_\infty\le C\nu^2(M/\nu^2)^3$. Naime u dokazu [uniformnog analitičkog radijusa](record_price/README.md) uzmemo $k=M(t)/\nu^2$ umjesto $Z(t)/\nu^2$. Na prethodnom skaliranom intervalu duljine h i dalje je $\|\nabla v\|_2\le1$. Za zaglađivanje nije potrebna jednakost na završetku. Eksponencijalna Fourierova ograda daje $\|v\|_\infty+\|\nabla v\|_\infty\le C$ po Cauchyju. Na početku vrijedi lokalna glatka ograda iz podataka (za $t<h/(\nu k^2)$ vrijedi i $t<h\nu^3/Z_0^2$, uz dovoljno mali univerzalni h iz lokalne procjene). Zato $w l_f\le C_{\rm data}$ bez ovisnosti o budućem rekordu.

Za $-\Delta p=\operatorname{tr}(A^2)$ Calderón–Zygmund daje
$\|\nabla^2p\|_{6/5}\le C\|A\|_{12/5}^2\le CZ^{3/4}A_2^{1/4}$, a $\|\nabla p\|_2\le\|G\|_2\le C Z^{3/4}A_2^{1/4}$. Množenjem s $\|u\|_6$ odnosno $\|A\|_2$, i Cauchyjem za miješani član, slijedi
$$
 \int|\sigma|\le C(Z^{5/4}A_2^{1/4}+\nu\sqrt{ZA_2})
 = C\nu^{-1}Z^2(a^{1/4}+\sqrt a).
$$
Dakle za $I=\nu^{-3}\int_0^t Z^2\,ds$, $I_a=\nu\int_0^t A_2/Z\,ds$ (ovdje oznaka za palinstrofiju),
$$
 \langle R\rangle_t/\nu^2\le C_{\rm data}(1+I^{3/4}I_a^{1/4}+\sqrt{I I_a}).
$$
Iz $Z'+\nu A_2\le C\nu^{-3} Z^3$ dijeljenjem sa Z slijedi $I_a\le CI-\log(Z(t)/Z_0)$. Na rekordima je zadnji član nepozitivan, a i kroz kasne padove $Z\to\infty$ po prvom odjeljku. Stoga
$$
 \boxed{\langle R\rangle_t/\nu^2\le C_{\rm data}(1+I),\qquad
 I=o(X(t)).}
$$
Za drugi zaključak $Z(s)^2/X(t)\,1_{s\le t}\le Z_0 Z(s)$ i vrijedi dominirana konvergencija. Na rekordima ista gornja ocjena vrijedi za $J_F/\nu^2$ uz dodatnu pogrešku $O_{\rm data,T}(\sqrt{1+I})$.

Prvi gubitak predznaka u ovoj ocjeni je odbacivanje povoljnih razlika i kočenja te zamjena $l_f\sigma$ apsolutnom vrijednošću. Već na rekordima $\ell'\le C\nu^{-3} Z^2$ zahtijeva $I\ge\ell/C$, pa ta pozitivna majoranta ne može dati traženi red $\Lambda$. Kinetička bilanca plaća $\int Z$, bez kontrole potrebne korelacije. Točan otvoreni integral na rekordnom podnizu je
$$
 \int_0^{t_j}w\left[
 \int_{F<g\le B}\left(\frac{\nu|\nabla g|^2}{g+b}+\frac{N l_F}4\right)
 +\int_{g>B}\left(L\sigma-B'h+\frac{d-3L}{4}N\right)
 -\int m\right]ds .
$$
Sve unutarnje integracije su po prostoru. Ostaje dokazati gornju ogradu $C_{\rm data,T}\nu^2(1+\Lambda(t_j))$ uz $X(t_j)\to\infty$. Ni koarea ni procjena preko I to ne zatvaraju.

## 5. Uži rezultat na aktualnom mainu i izbor završetaka

Tijekom provjere dodan je [izvod 778635c, (7)–(9)](combined_audit/ANALYSIS.md). Njegova $\mathcal P$ upravo je $\mathcal P_F$ iz §3. Stoga za naš višak na svakom rekordu vrijedi i uža potpisana ocjena
$$
 \langle R\rangle_t\le C_{\rm data,T}\nu^2+
 \int_{[0,t]\cap\mathcal O}\mathcal K\,ds-E_F(0)-P_m .
$$
Ovdje su $\mathcal O,\mathcal K$ točno iz (8)–(9) povezane bilješke, s njezinim $L=1+\ell$ i $d\sigma=Z^2\,ds/\nu^3$. To je usporedba kumulativnih bilanci. Ograničiti samu gustoću R na $\mathcal O$ ne bi slijedilo iz te usporedbe. Za nepotpun povratak u toj formuli treba još dodati $\nu^2\mathcal S(t)$ i oduzeti $w(t)\Delta E(t)$ prema (7)–(8). Prijelaz na pozitivni integral $\int_{\mathcal O}\min(\theta,\chi)\,d\sigma$ iz (9) ponovno gubi potpisanu kompenzaciju.

Može se dati i kontinuirana ocjena za izbor podniza, izravno iz §3–4. Za prvi doseg $\tau(x)$ razine $X=x$ stavimo
$B_*(x)=(|\langle R\rangle_{\tau(x)}|+|J_F(\tau(x))|)/\nu^2$.
Tada
$$
 \int_1^\infty B_*(x)\frac{dx}{x^2}<\infty .
$$
Doista, donju ogradu za $\langle R\rangle$ daje $\mathcal P_F\ge0$, a za apsolutnu vrijednost oba člana dovoljna je majoranta $C(1+I(\tau(x)))$. Tonelli za dio s I daje
$$
 \int_1^\infty I(\tau(x))\frac{dx}{x^2}
 =\nu^{-3}\int_0^T\frac{Z(s)^2}{X(s)}\,ds
 \le Z_0 U_0/(2\nu^4).
$$
Ista majoranta je monotona u x pa $\sum 2^{-n}B_*(2^n)<\infty$. Za **svaki** unaprijed odabran niz $b_n>0$ s $\sum 1/b_n=\infty$ postoji podniz na kojem $B_*(2^n)=o(2^n/b_n)$, inače bi suma divergirala. Primjer je $b_n=n\log n\log\log n$ za $n\ge3$. Podniz može ovisiti o nizu. Za željeni red $\log(1+n\log 2)$ odgovarajući recipročni red konvergira, pa ova selekcija nije dovoljna.
