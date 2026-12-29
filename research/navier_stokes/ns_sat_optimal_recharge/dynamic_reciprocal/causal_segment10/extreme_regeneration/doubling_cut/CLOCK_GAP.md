# CORE • koliko brzo može proći cijelo udvostručenje

[Polazište](CORE.md) · [Ponavljanje (20)](REPETITION.md) · [Provjere](REPEAT_CHECKS.md)

Puni neforsirani 3DNS na $\mathbb R^3$, iste norme kao u (2). Ovdje je $P=\langle\Delta u,(u\cdot\nabla)u\rangle$, $Z=\|\nabla u\|_2^2$, $A_2=\|\Delta u\|_2^2$. Nema pretpostavke o $\Gamma$, nema korištenja $3D_3/4$. Neka
$$
 D=\sup_{\operatorname{div}v=0,\ Z(v)=1}\big(P(v)-A_2(v)\big)
 \quad\text{u }\dot H^1\cap\dot H^2,\quad v\in L^6 .
$$
D je optimalni **trenutačni** broj u jedinicama s viskoznošću jedan. Pri proizvoljnom $\nu$ zamjena $u=\nu k v(kx)$ s $k=Z/\nu^2$ daje $d=p_*-a=P(v)-A_2(v)\le D$. Tvrdnja za **cijelu etapu** je stroža. Postoji univerzalni $\varepsilon_0>0$ takav da
$$
 \boxed{ B_j\ \ge\ \frac{\log2}{2D}+\varepsilon_0,\qquad
 0<D\le D_H=\frac{27}{2^{24}\pi^2}.}                              \tag{22}
$$
Kvantitativno zato $N_K(t_J)=0$ za svaki $K\le K_H=2^{23}\pi^2\log(2)/27\simeq 2\,125\,452.20$. Dodatni razmak $\varepsilon_0$ nije numerički izračunat. Brojevi vrijede za Lebesgueove integrale na cijelom prostoru. Ne primjenjuju se na prostorne sredine periodičkih polja.

## 1. Eksplicitna konstanta

Pišimo $S=(\nabla u+\nabla u^\top)/2$. Integracija po dijelovima daje $P=\int\omega^\top S\omega$, $\omega=\operatorname{curl}u$. Iz $\int\operatorname{tr}(\nabla u)^3=0$ (tri puta integral determinante jer je trag nula) i kvadrata antisimetričnog dijela slijedi Betchovljev identitet
$$
 P=-\tfrac43\int\operatorname{tr}(S^3),\quad
 |P|\le\tfrac4{3\sqrt6}\|S\|_3^3,\quad
 \|S\|_2^2=Z/2,\quad\|\nabla S\|_2^2=A_2/2.
$$
Ekstrem apsolutnog traga uz normu jedan i trag nula postižu dvije jednake svojstvene vrijednosti. Dovoljno je računati na glatkim poljima i proći gustoćom.

Za skalarni f upotrijebimo [Becknerovu oštru Hausdorff–Youngovu nejednakost](https://doi.org/10.2307/1970980) za $3/2\to3$. Uz unitarnu Fourierovu transformaciju s fazom $e^{-ix\cdot\xi}$ faktor je $\sqrt3/(2\sqrt{2\pi})$. Za $b>0$
$$
 \|f\|_3\le\frac{\sqrt3}{2\sqrt{2\pi}}\|\hat f\|_{3/2}
 \le \frac{\sqrt3}{2\sqrt{2\pi}}
 \big(b^2\|f\|_2^2+\|\nabla f\|_2^2\big)^{1/2}
 \left(\frac{\pi^2}{4 b^3}\right)^{1/6}.
$$
Posljednja zagrada potječe od $\int(b^2+|\xi|^2)^{-3}d\xi$. Biramo $b=\|\nabla f\|_2/\|f\|_2$. Primjenom na $f=|S|$, uz $|\nabla |S||\le|\nabla S|$, dobivamo
$$
 \|S\|_3^3\le\frac{3\sqrt3}{16\sqrt\pi}(\|S\|_2\|\nabla S\|_2)^{3/2},
 \qquad |P|\le\frac{(ZA_2)^{3/4}}{16\sqrt\pi}.
$$
Maksimum $x^{3/4}/(16\sqrt\pi)-x$ je $D_H$. To je eksplicitna gornja ocjena D, bez tvrdnje o optimalnosti te konstante.

Da je $D>0$ može se vidjeti iz periodičkog polinoma $(0,\cos x,\cos y+\sin(x+y))$ sa sredinom P jednakom $1/4$. Za prijenos predznaka uzeti rotor njegova ograničenog periodičkog vektorskog potencijala pomnoženog **prije** rotora s nenegativnom glatkom odsječnom funkcijom $\chi(x/R)$ kompaktnog nosača. Dijeljenjem s $R^3$ kubični integral gradijenata konvergira prema $\int\chi^3/4$, jer svi članovi s derivacijom odsijecanja imaju faktor $O(1/R)$. Normalizirati jedno takvo polje na $Z=1$. Zatim $v\mapsto r^{-1/2}v(x/r)$ čuva Z, množi P s $r^{-3/2}$ i $A_2$ s $r^{-2}$. Velik r daje pozitivan rezultat.

## 2. Maksimizirajući niz je kompaktan do translacije

Za svako polje w, skaliranjem $w(x)\mapsto \lambda w(\lambda x)$ slijedi
$$
 P(w)-A_2(w)\le D Z(w)^3 .
$$
Neka je $Z(v_n)=1$, $P(v_n)-A_2(v_n)\to D$. Prethodna kubična ograda omeđuje $A_2(v_n)$, a $\|\nabla v_n\|_3$ ne pada prema nuli. Na jediničnim kockama Q interpolacija i lokalni Soboljev daju
$$
 \|g\|_{10/3}^{10/3}\le C\big(\sup_Q\|g\|_{2,Q}\big)^{4/3}\|g\|_{H^1}^2.
$$
Primijeniti na $g=\nabla v_n$, uz interpolaciju između 2 i $10/3$. Translacijom dobivamo nenulti slabi limes v s lokalno jakom konvergencijom gradijenata u $L^2,L^3$. Za $w_n=v_n-v$ kvadratne norme razdvajaju se po slaboj konvergenciji. Također $P(v_n)=P(v)+P(w_n)+o(1)$ jer je P kubičan u gradijentima, miješani članovi na kugli nestaju, a izvan nje koriste mali $L^3$ rep fiksnog $\nabla v$. Sa $z=Z(v)>0$ slijedi
$$
 D\le D[z^3+(1-z)^3],\qquad 0<z\le1 .
$$
Zato je $z=1$, $P(w_n)\to0$ i iz ekstremalnosti $A_2(w_n)\to0$. Dobivena je jaka konvergencija u obje homogene norme. Nije pretpostavljena uniformna kinetička norma.

## 3. Ekstremalna polja imaju uniformnu kritičnu normu

Ako je $P(v)-A_2(v)=D Z(v)^3$, prva varijacija razlike u proizvoljnom solenoidalnom smjeru h daje
$$
 \int F:\nabla h=2\int\Delta v\cdot\Delta h+6D Z(v)^2\int\nabla v:\nabla h,
 \qquad |F|\le C|\nabla v|^2 .
$$
Lijevo je varijacija Betchovljeva kubika. Nakon Lerayove projekcije, za $\xi\ne0$
$$
 |\widehat v(\xi)|\le \frac{C Z(v)}{|\xi|(|\xi|^2+3D Z(v)^2)} .
$$
Procjena je integrabilna na kvadrat i na niskim frekvencijama. Dio podržan u nuli isključen je uvjetom $v\in L^6$ i dobivenim $L^2$ inverzom. Radijalnim integralom i interpolacijom
$$
 \|v\|_2^2\le C D^{-3/2}/Z(v),\qquad
 \|v\|_3^4\le C\|v\|_2^2 Z(v)\le C D^{-3/2}.                    \tag{23}
$$
Ovo je posljedica ekstremalnosti u jednom trenutku. Opće polje sa $d>0$ ne mora zadovoljavati (23).

## 4. Puna evolucija isključuje interval zasićenja

Pretpostavimo da postoji niz dovršenih etapa, čak i iz različitih glatkih rješenja, s $B_j\to\log(2)/(2D)$. Tada
$$
 \int_{\mathcal R\cap I_j}(D-d)\,d\tau=D B_j-\log(2)/2\longrightarrow0 .
$$
Na srednjoj polovici rekordnih razina ima barem $\log(2)/(4D)$ jedinica toga sata. Izaberimo kontakt t u toj polovici s $d(t)\to D$. Normalizirajmo s $k=Z(t)/\nu^2$, $\sigma=\nu k^2(s-t)$ i translacijama iz §2. Do kraja etape je $Z(v(\sigma))\le2$. Ima mjesta za fiksan desni interval jer je brzina $\ell$ u tim jedinicama najviše $8D$. I u prošlosti do početka etape ima fiksno vrijeme iz istog razloga.

Na tom dijelu vrijedi uniformno zaglađivanje iz [dokaza (7)](RENEWAL.md). Stoga je na dovoljno kratkom fiksnom desnom intervalu $P(v_n)-A_2(v_n)\ge D/2$ i on je sav u rastućim rekordima. Lokalna neprekidna ovisnost u $\dot H^1$ daje na eventualno kraćem intervalu jako konvergentne gradijente, a na unutrašnjosti i druge derivacije. Naime bilinearna procjena u blagoj jednadžbi je $C h^{1/4}\sup\|\nabla v\|_2\sup\|\nabla w\|_2$ na intervalu duljine h, po $\dot H^{-1/2}$ ocjeni produkta. Za druge derivacije dovoljna je interpolacija s uniformnim višim ogradama. Limes je stvarno NS rješenje iz ekstremala iz §2. Budući da $d\tau=Z(v_n)^2d\sigma$, nestanak integrala manjka daje $Z'=2D Z^3$ u limesu na otvorenom intervalu.

Ovo rješenje ima početne podatke u $H^1$ po (23). Funkcija $Z'-2D Z^3$ je realno analitička na otvorenom maksimalnom intervalu glatkoće. Za provjeru, ponovno pokretanje blage jednadžbe u kompleksnom sektoru $|\arg z|<\pi/4$ daje isti bilinearni faktor $C|z|^{1/4}$ na radijalnoj dužini, jer je $\Re z\ge |z|/\sqrt2$. Iteracije su holomorfne u $\dot H^1$ i konvergiraju lokalno uniformno. Na realnoj osi uzeti bilinearni kvadrat gradijenta. Zato se jednakost produžuje kroz cijeli maksimalni interval **tog graničnog rješenja**.

Slijedi $Z(\sigma)=(1-4D\sigma)^{-1/2}$. Prije pola nema prekida zbog lokalne teorije u $H^1$. Svako vrijeme je ekstremalno i (23) daje uniformnu $L^3$ ogradu sve do pola. To proturječi [teoremu Escauriaze, Seregina i Šveráka o nastavku uz $L^\infty_tL^3_x$](https://doi.org/10.1070/RM2003v058n02ABEH000609) za konačnoenergetsko rješenje. Može se uzeti Leray–Hopfovo produljenje koje se slaže s jakim rješenjem prije pola. Time je dokazan (22). Nije upotrijebljena nikakva pretpostavka regularnosti proizvoljne singularne grane.

Ovaj argument isključuje dinamiku proizvoljno blizu najbržeg mogućeg trenutačnog rasta kroz čitavu etapu. Za veći zadani K moguće je ostati daleko od ekstremala. Tada se (23) ne može uvesti u račun, a [test ponavljanja](REPETITION.md) postaje bitan.
