# GENESIS • potpisani unos preko razlika brzine

[Oznake i satovi](CORE.md) · [Toplinski test](RENEWAL.md) · [Ukupni rad](BALANCE.md)

Ovdje je test za **broj** izveden iz iste jednadžbe, bez procjene $\Gamma$. Uz $d=p_*-a$ i $d\ell=2d\,1_{\mathcal R}d\tau$ zadržimo $N=-\mathbb P G$, $H_s=e^{\nu s\Delta}$ i $L=-\Delta$ kao u (6). Za $s<t$ neka
$$
 \begin{split}
 K_{t-s}(y)&=\Delta^2\left[(8\pi\nu(t-s))^{-3/2}
                      e^{-|y|^2/(8\nu(t-s))}\right],\\
 \delta_y u(s,x)&=u(s,x+y)-u(s,x),\\
 Q(s,t)&=\langle N(s),L^2H_{2(t-s)}u(s)\rangle\\
 &=-\frac14\iint \nabla K_{t-s}(y)\cdot\delta_y u(s,x)
                          |\delta_y u(s,x)|^2\,dx\,dy .
 \end{split}                                                       \tag{18}
$$
K ovdje s indeksom vremena označava jezgru. Ovaj test točno uklanja doprinos jednolike brzine u kubičnom prijenosu.

**Provjera predznaka.** Solenoidalan test uklanja samo gradijent tlaka u ovom sparivanju. Ako je $u'=u(x+y)$, integracija transporta po dijelovima daje $Q=-\iint (\nabla K\cdot u)(u\cdot u')$. U razvoju kubičnog izraza članovi s jednim kvadratom $|u|^2$ ili $|u'|^2$ nestaju po divergenciji i nultom integralu gradijenta jezgre. Preostala dva člana jednaka su nakon zamjene $x\mapsto x+y,\ y\mapsto-y$ jer je gradijent neparan. Tako nastaje faktor $-1/4$. Drugu provjeru na realnom trodimenzijskom Fourierovu polinomu daje [verify.py](verify.py). Nema prijenosa eliminacije tlaka na $T_G$ iz (1).

## 1. Sva udvostručenja na jednom rezu

Deriviranjem $\|L H_{t-s}u(s)\|_2^2$ po s toplinski članovi se ponište i ostaje $2Q(s,t)$. Zato je
$$
 a(t)=a_{\rm in}(t)+\frac{2\nu^4}{Z(t)^3}\int_0^t Q(s,t)\,ds,
 \qquad a_{\rm in}=\frac{\nu^4}{Z^3}\|L H_t u_0\|_2^2.
$$
Izravna provjera dolazi iz kvadrata Duhamelove formule. U miješanom sparivanju starog i novog dijela pojavljuje se faktor dva. Novi kvadrat integrira se na dva jednaka trokuta, pa je u unutarnjem testu upravo $u(s)$ s oba ranija dijela. Nema dodatnog kvadrata za pribrajanje.

Definirajmo potpisani rad na svim rekordima do T, uključujući nedovršenu etapu,
$$
 \mathcal W(T)=2\nu^6\int_{[0,T]\cap\mathcal R}
    \frac{1}{Z(t)^3}\int_0^t Q(s,t)\,ds\,d\ell(t).
$$
Ovdje $\mathcal W$ nije zbroj unutarnjih testova $\mathcal W_j$ iz (7). Na svakom glatkom prefiksu može se najprije integrirati po t od s do T i zatim jednom po s. Blizu dijagonale koristi se glatki oblik skalarnog produkta u (18). Ovo je jedan agregirani test ranijeg unosa sa svim težinama, bez pretpostavke neovisnosti projekcija na razna završna vremena. Početna cijena zadovoljava $\int a_{\rm in}d\ell\le\nu^4 A_2(0)/(3 Z_0^3)=C_{\rm in}$ ako je $A_2(0)<\infty$. Za početak samo s konačnim Z može se preskočiti prva etapa u $\mathcal W$, računati od $t_1$ s $u(t_1)$ kao početkom, a u $C_{\rm in}$ dodati $C_S^4\log 2$ za izostavljeni prirast. Tada je $\nu^4 A_2(t_1)/Z(t_1)^3\le C_S^4$ po prvom dosegu. Do tog dosega dovoljan je isti konstantni dodatak.

Iz $d\le C_S a^{3/4}$ na rekordima i Jensena po rekordnom satu slijedi
$$
 \int_{I_j}a\,d\ell\ge 2 C_S^{-4/3}\int_{I_j\cap\mathcal R}d^{7/3}\,d\tau
 \ge 2 C_S^{-4/3}(\log(2)/2)^{7/3}B_j^{-4/3}.
$$
Stoga za $J=J(T)$ i navedenu konstantu $c$ vrijedi
$$
 \boxed{c K^{-4/3} N_K(T)
 \le c\sum_{j<J}B_j^{-4/3}
 \le \mathcal W(T)/\nu^2+C_{\rm in}
 \le C_S^4\log X(T)+C_{\rm in}.}                                \tag{19}
$$
Ovo je nužna cijena koja obuhvaća i spora udvostručenja. Na $t_J$ dobivena gornja strana još je reda J. Test ne koristi $\int Z^2\,dt$ preko cijele putanje kao gornju ogradu.

## 2. Koji dio povijesti fizički mora obnoviti veliki d

Za fiksan K na $\mathcal R\cap I_j\cap\{d\ge\delta\}=S_j$ imamo $a\ge a_K>0$ iz (2). Upotrijebimo $k_j=Z_j/\nu^2$ i skaliranu starost $r=\nu k_j^2(t-s)$. Može se izabrati **jedan** interval $0<\epsilon<H<\infty$ i jedan raspon $0<\rho<R<\infty$, ovisne samo o K i uniformnim konstantama, tako da na svim dovoljno kasnim $S_j$ vrijedi
$$
 Y_j(t):=-\frac{\nu^4}{2Z(t)^3}
 \int_{\epsilon\le r\le H}\iint_{\rho\le k_j|y|\le R}
   \nabla K_{t-s}(y)\cdot\delta_y u\,|\delta_y u|^2\,dx\,dy\,ds
 \ \ge\ a_K/2 .                                                   \tag{20}
$$
Unutarnji s obuhvaća sve fizičke trenutke u označenoj prošlosti, uključujući padove. Dokaz ne pretpostavlja da su ti trenuci rekordi.

* Za $s_0=t-H/(\nu k_j^2)$ raniji rad **zajedno s početnim poljem** iznosi $\nu^4 Z(t)^{-3}\|L H_{t-s_0}u(s_0)\|_2^2$. Maksimiziranjem $x e^{-2\nu(t-s_0)x}$ i korištenjem $Z(s_0)\le Z(t)$ dobivamo gornju ogradu $1/(2eH)$. Odaberemo H da je to najviše $a_K/8$. U kasnim etapama $s_0>0$.
* U skaliranju iz (7) integrand $Q$ postaje $\nu^3 k_j^5\langle N_v,(-\Delta)^2 e^{2r\Delta}v\rangle$. Norme obaju faktora su uniformno omeđene zaglađivanjem iz prošlosti. Nakon faktora $2\nu^4/Z^3$ i $ds=|dr|/(\nu k_j^2)$ pogreška od $r<\epsilon$ je najviše $C\epsilon$. Uzimamo je ispod $a_K/8$.
* Na preostalom kompaktnom intervalu starosti, u skaliranim jedinicama vrijedi $\|\delta_z v\|_3^3\le C|z|^{3/2}\|\nabla v\|_2^3$ interpolacijom $L^2,L^6$. Gradijenti skaliranih jezgara su uniformno brzo opadajući. Odaberemo $\rho,R$ tako da je apsolutni integral dvaju repova zajedno manji od $a_K/4$. Time je dokazana (20).

Po (8) postoji fiksan m s $(4^m-1)/(4D_*)>H$. Tada se koristi samo povijest nakon $t_{j-m}$. Jedan raniji trenutak iz etape $i$ ulazi u najviše $m+1$ takvih etapa, s ukupnom masom vanjske mjere po etapi do $\log 2$. Jedna nenulta udaljenost ulazi u najviše $1+\lceil\log_2(R/\rho)\rceil$ raspona. To je ograničenje ponavljanja istih parova vremena i razmaka. Novo stvaranje sličnih razlika brzine na manjoj skali ostaje dopušteno.

Konkretna dovoljna meta za broj je ograničiti
$$
 \mathcal Y(T)=\sum_{J_0\le j<J(T)}\int_{S_j} Y_j(t)\,d\ell(t).
$$
Naime $(a_K\log 2/4)(N_K(T)-J_0)\le\mathcal Y(T)$ po (2), (20). Procjena preko apsolutnih trećih momenata daje samo $Y_j\le C_K$, odnosno $\mathcal Y(t_J)\le C_K J$. Na istoj maski iz (3) i $d\ell\le2D_*d\tau$ slijedi i $\nu^2\mathcal Y(T)\le C_K\int_0^T w d_F\,dt$. Ta veza prenosi cijenu u (1) i nije neovisna gornja ograda. Ne zbrajamo (4), (9), (19) i (20) kao četiri raspoloživa budžeta.

[Nastavak od (22)](CLOCK_GAP.md) · [Gubitak korelacije](REPETITION.md) · [Zbroj do istog reza](SWITCHES.md)

**Otvoreno.** Nedostaje dinamička zabrana učestalog ponavljanja pozitivnog predznaka (20) pri različitim razmacima i starostima. U usrednjenoj Taoovoj jednadžbi pojavila bi se dodatna kontrakcija promjene nelinearnosti s $L^2H_{2(t-s)}u(s)$, za koju energetska ortogonalnost ne daje (18). Upravo (18) koristi oblik fizičkog transporta. Čak i tražena ograda za broj ostavlja rad iz [(17)](BALANCE.md) do istog reza.
